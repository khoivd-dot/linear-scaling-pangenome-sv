#!/usr/bin/env python3
"""Gene benchmark B06: score sealed predictions against the independent reference, with paired uncertainty.

    score.py BUNDLE.json REPORT.json LEDGER.jsonl

BUNDLE holds the sealed inputs (docs/frontier/FRONTIER_GENE_SCORING.md lists every field):
  protocol    plan {endpoint: [arms]}, contrast, partition, replicate, seed, bootstrap, alpha, limits
  cohort      specimen_key, donor_key, family_cluster, partition for every person, panel included
  windows     window_key, copy_key, contig, start, strand, sequence, blocks
  masks       specimen_key, endpoint, callable_mask_id, intervals [[contig, start, end]]
  reference, prediction, execution   schema.py rows
  cannot_report   optional {endpoint: {arm: [specimens whose reference value the tool's dictionary lacks]}}
REPORT has aggregate counts only. LEDGER has one schema.py "match" row per reference unit and leftover claim;
it names specimens, so it stays in the private workspace.
A malformed or incomplete input raises; nothing is dropped quietly. No estimate without support: a rate with an
empty denominator and an interval with too few families are None with the reason beside them.
"""
import collections
import hashlib
import json
import math
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from gene_benchmark import match, schema  # noqa: E402
from gene_benchmark.match import must  # noqa: E402

LIMITS = ("minimum_families", "minimum_informative_families", "benefit_margin", "wrong_copy_limit",
          "false_calls_limit", "lost_coverage_limit")
CORRECT = ("correct_copy",)
LENIENT = ("correct_copy", "over_placed")   # shown beside the strict rule, never used for a decision
SILENT = ("missed.failed", "missed.unsupported", "missed.no_call", "missed.no_record")
HARMS = ("wrong_copy", "false_calls", "lost_coverage")
BOUND = {"effect": 1, "effect_lenient": 1, "wrong_copy": 1, "false_calls": None, "lost_coverage": 1}   # largest |difference|
DEFINITE = ("correct_copy", "wrong_copy", "over_placed", "placement_unverified")
# what a positive claim turned out to be
CLAIM = {"correct_copy": "correct", "over_placed": "correct", "wrong_copy": "wrong_copy", "unassigned": "unassigned",
         "false_call": "contradicted", "conflict_call": "contradicted", "placement_unverified": "unresolved",
         "detected": "unresolved", "unverified_call": "unresolved"}


# ---- statistics ----

def rate(num, den):
    return {"num": num, "den": den, "value": num / den if den else None}


def binom_cdf(k, n, p):
    return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k + 1))


def exact_bounds(k, n, alpha=0.05):
    """Clopper-Pearson two-sided bounds; alpha / 2 in each tail."""
    must(0 <= k <= n and n > 0, "exact_bounds needs 0 <= k <= n, n > 0")

    def solve(below):
        lo, hi = 0.0, 1.0
        for _ in range(60):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if below(mid) else (lo, mid)
        return (lo + hi) / 2
    return (0.0 if k == 0 else solve(lambda p: 1 - binom_cdf(k - 1, n, p) < alpha / 2),
            1.0 if k == n else solve(lambda p: binom_cdf(k, n, p) > alpha / 2))


def discordance(wins, losses, n, alpha=0.05):
    """Exact paired test for one yes/no outcome per independent family, and a conservative interval for the
    difference (wins - losses) / n: Clopper-Pearson on each discordant share at alpha / 2, by Bonferroni."""
    m = wins + losses
    (a, b), (c, d) = exact_bounds(wins, n, alpha / 2), exact_bounds(losses, n, alpha / 2)
    return {"wins": wins, "losses": losses, "n": n, "difference": (wins - losses) / n, "low": a - d, "high": b - c,
            "p_exact": min(1.0, 2 * binom_cdf(min(wins, losses), m, 0.5)) if m else 1.0}


def cluster_mean(values, family, seed, reps, alpha, least, bound=None):
    """Mean of one paired difference per donor, with a percentile interval from resampling whole families.

    least  families needed before an interval is given
    bound  largest possible |difference|, used when every donor has the same value: resampling would then give an
           interval of width zero, so the interval allows for families of a kind not seen yet."""
    groups = collections.defaultdict(list)
    for d in sorted(values):
        groups[family[d]].append(values[d])
    out = {"donors": len(values), "families": len(groups), "estimate": None, "low": None, "high": None, "note": None,
           "wins": sum(v > 0 for v in values.values()), "losses": sum(v < 0 for v in values.values()),
           "ties": sum(v == 0 for v in values.values()),
           "informative_families": sum(any(v != 0 for v in g) for g in groups.values())}
    if not values:
        return dict(out, note="no eligible donor")
    out["estimate"] = mean = math.fsum(values.values()) / len(values)
    if least is None or len(groups) < least:
        return dict(out, note="minimum number of families not set" if least is None else "too few families")
    if len(set(values.values())) == 1:
        if bound is None:
            return dict(out, note="every donor has the same value and the measure has no upper limit")
        unseen = 1 - (alpha / 2) ** (1 / len(groups))
        return dict(out, low=mean - unseen * (bound + mean), high=mean + unseen * (bound - mean),
                    note="every donor has the same value; interval allows for unseen families")
    fams, rng = [(math.fsum(g), len(g)) for _, g in sorted(groups.items())], random.Random(seed)
    boot = []
    for _ in range(reps):
        pick = rng.choices(fams, k=len(fams))
        boot.append(math.fsum(s for s, _ in pick) / sum(n for _, n in pick))
    boot.sort()
    return dict(out, low=boot[math.floor(alpha / 2 * reps)], high=boot[math.ceil((1 - alpha / 2) * reps) - 1])


# ---- input checks ----

def check(b):
    """Stop on anything that would make a count wrong. Returns the scored specimens and one execution status per cell."""
    p = b["protocol"]
    for t in ("reference", "prediction", "execution"):
        schema.validate_table(t, b[t])
    must(set(p["limits"]) == set(LIMITS), f"limits must name exactly {LIMITS}; use null for one not set yet")
    for e, arms in p["plan"].items():
        must(e in schema.ENDPOINTS and set(arms) <= set(schema.ARMS) and len(set(arms)) == len(arms), f"bad plan for {e}")
    must(p["partition"] in ("development", "calibration", "final"), "only an evaluation partition can be scored")
    where, spec = {}, {}
    for c in b["cohort"]:
        must(c["specimen_key"] not in spec, f"specimen {c['specimen_key']} listed twice")
        must(c["partition"] in schema.PARTITION and c["family_cluster"], f"{c['specimen_key']}: partition or family missing")
        must(where.setdefault(c["family_cluster"], c["partition"]) == c["partition"],
             f"family {c['family_cluster']} crosses partitions")
        spec[c["specimen_key"]] = c
    scored = {k: c for k, c in spec.items() if c["partition"] == p["partition"]}
    must(len({c["donor_key"] for c in scored.values()}) == len(scored), "one donor has two scored specimens")
    status = {}
    for r in b["execution"]:
        if r["replicate"] == p["replicate"]:
            status[(r["specimen_key"], r["endpoint"], r["arm"])] = r["status"]
    planned = {(s, e, a) for s in scored for e, arms in p["plan"].items() for a in arms}
    must(set(status) == planned, f"execution matrix: {len(planned - set(status))} cells missing, "
                                 f"{len(set(status) - planned)} not planned")
    for t in ("reference", "prediction", "masks"):
        for r in b[t]:
            must(r["specimen_key"] in scored and r["endpoint"] in p["plan"], f"{t} row outside the scored cohort or plan")
    for r in b["prediction"]:
        must(r["arm"] in p["plan"][r["endpoint"]], f"prediction from unplanned arm {r['arm']}")
    must(len({(m["specimen_key"], m["endpoint"], m["callable_mask_id"]) for m in b["masks"]}) == len(b["masks"]),
         "duplicate mask")
    return scored, status


def merged(ivs):
    out = []
    for c, a, z in sorted(ivs):
        must(0 <= a < z, "bad mask interval")
        if out and out[-1][0] == c and a <= out[-1][2]:
            out[-1][2] = max(out[-1][2], z)
        else:
            out.append([c, a, z])
    return out


# ---- events ----

def load_windows(rows):
    wins = collections.defaultdict(dict)
    for r in rows:
        must(r["copy_key"] not in wins[r["window_key"]], f"window {r['window_key']} repeats copy {r['copy_key']}")
        wins[r["window_key"]][r["copy_key"]] = match.Window(r)
    flat = sorted((w.contig, w.start, w.end) for ws in wins.values() for w in ws.values())
    must(all(a[0] != b[0] or a[2] <= b[1] for a, b in zip(flat, flat[1:])), "windows overlap")
    return wins


def match_events(b, scored, status, wins, rule=None):
    """The ledger: match rows for every scored specimen, event endpoint and arm. Also calls outside every window."""
    p, ledger, outside = b["protocol"], [], collections.Counter()
    by = collections.defaultdict(list)
    for t, rows in (("ref", b["reference"]), ("pred", b["prediction"])):
        for r in rows:
            if schema.ENDPOINTS[r["endpoint"]][1] != "event" or t == "pred" and r["replicate"] != p["replicate"]:
                continue
            if t == "pred" and r["status"] == status[(r["specimen_key"], r["endpoint"], r["arm"])] != "called":
                continue   # repeats what the execution row says about the whole cell
            must(r["variant"], f"{r['specimen_key']}: an event row needs the variant it is about")
            k = next((k for k, w in wins.items() if match.locate(r["variant"], w)), None)
            if k is None:
                must(t == "pred", f"reference unit {r.get('unit_key')} lies outside every window")
                outside[(r["endpoint"], r["arm"])] += r["value"] == "present"
                continue
            by[(t, r["specimen_key"], r["endpoint"], r.get("arm"), k)].append(r)
    for (s, e, a), st in sorted(status.items()):
        if schema.ENDPOINTS[e][1] != "event":
            continue
        ivs = merged(i for m in b["masks"] if (m["specimen_key"], m["endpoint"]) == (s, e) for i in m["intervals"])
        for k, w in sorted(wins.items()):
            for row in match.match_window(w, by[("ref", s, e, None, k)], by[("pred", s, e, a, k)], ivs, st,
                                          e.endswith(".sv"), rule if e.endswith(".sv") else None):
                ledger.append({"schema_version": schema.SCHEMA_VERSION, "run_id": p["run_id"], "specimen_key": s,
                               "locus": schema.ENDPOINTS[e][0], "endpoint": e, "arm": a, "replicate": p["replicate"], **row})
    return schema.validate_table("match", ledger), outside


def event_table(rows, refs, donors, returned, bp):
    """Counts and rates of one arm. rows: its ledger rows; refs: unit key -> reference row."""
    n = collections.Counter(r["class"] for r in rows)
    pos = [r for r in rows if r["truth_keys"] and refs[r["truth_keys"][0]]["value"] == "present"]
    own = collections.Counter(r["class"].split(".")[0] for r in pos if refs[r["truth_keys"][0]]["copy_key"])
    copy = sum(own.values())
    found = sum(r["class"] in match.FOUND for r in pos)
    claims = collections.Counter(CLAIM[r["class"]] for r in rows if r["class"] in CLAIM)
    sure = claims["correct"] + claims["wrong_copy"] + claims["unassigned"] + claims["contradicted"]
    every = sure + claims["unresolved"]
    dosed = [r["dosage_supported"] for r in pos if r["class"] == "correct_copy" and refs[r["truth_keys"][0]]["dose"]]
    return {
        "classes": dict(sorted(n.items())),
        "detection": rate(found, len(pos)),
        "copy_correct": rate(own["correct_copy"], copy),
        "copy_correct_lenient": rate(sum(own[c] for c in LENIENT), copy),
        "wrong_copy": rate(own["wrong_copy"], copy),
        "wrong_or_over_placed": rate(own["wrong_copy"] + own["over_placed"], copy),
        "wrong_of_definite": rate(own["wrong_copy"], sum(own[c] for c in DEFINITE)),
        "dose_exact": rate(sum(d is True for d in dosed), len(dosed)),
        "dose_unreported": sum(d is None for d in dosed),
        "precision": dict(rate(claims["correct"], sure), unresolved=claims["unresolved"],
                          low=claims["correct"] / every if every else None,
                          high=(claims["correct"] + claims["unresolved"]) / every if every else None),
        "false_calls": {"calls": n["false_call"], "conflicting": n["conflict_call"], "donors_returned": returned,
                        "per_donor_returned": rate(n["false_call"], returned)["value"],
                        "callable_mb": bp / 1e6, "per_callable_mb": rate(n["false_call"], bp / 1e6)["value"]},
        "executions": {"attempted": donors, "returned": returned}}


def claim_keys(b, ledger, wins):
    """Per arm, specimen and endpoint: the claims made, as (copy, change) -> what each turned out to be. A change is named by its
    place on the claimed copy, so the key does not depend on what else the arm got right. Joined false calls are listed singly."""
    # shortcut: a wrong call spelled in other pieces than the other arm's counts as another claim; spell clusters when B12 needs it
    refs = {(r["specimen_key"], r["endpoint"], r["unit_key"]): r for r in b["reference"]}
    preds = {(r["specimen_key"], r["endpoint"], r["arm"], r["prediction_key"]): r for r in b["prediction"]
             if r["replicate"] == b["protocol"]["replicate"]}

    def place(row, key, copy):
        w, at = next((w, at) for w in wins.values() for at in [match.locate(row["variant"], w)] if at)
        image = match.item(row, key, at, w, row["endpoint"].endswith(".sv"))["image"]
        return (copy, image[copy]) if copy in image else min(image.items())
    out = collections.defaultdict(dict)
    for r in ledger:
        if r["class"] not in CLAIM:
            continue
        cell = (r["specimen_key"], r["endpoint"], r["arm"])
        ps = [preds[(*cell, k)] for k in r["prediction_keys"]]
        for x in ps[:1] if r["truth_keys"] else ps:
            what = (refs[(*cell[:2], r["truth_keys"][0])], "unit_key") if r["truth_keys"] else (x, "prediction_key")
            out[cell][(x["copy_key"], place(*what, x["copy_key"]))] = CLAIM[r["class"]]
    return out


def additional(claims, cells, x, y):
    """Claims arm x makes and arm y does not, by what the reference says. unreviewed is filled by B12."""
    n = collections.Counter(state for s, e in cells for k, state in claims[(s, e, x)].items() if k not in claims[(s, e, y)])
    total = sum(n.values())
    return {"n": total, **{k: n[k] for k in ("correct", "wrong_copy", "unassigned", "contradicted", "unresolved")},
            "unreviewed": 0, "correct_low": n["correct"] / total if total else None,
            "correct_high": (n["correct"] + n["unresolved"]) / total if total else None}


def verdict(value, limit, want):
    """An interval against a limit: want 'above' (benefit) or 'below' (harm)."""
    if limit is None:
        return "limit_not_set"
    if value["low"] is None:
        return "not_estimable"
    if want == "above":
        return "pass" if value["low"] > limit else "fail" if value["high"] <= limit else "inconclusive"
    return "pass" if value["high"] <= limit else "fail" if value["low"] > limit else "inconclusive"


def donor_differences(ledger, refs, scored, x, y):
    """({measure: {donor: arm x minus arm y}}, {donor: [{arm: class} of each present unit with a known copy]})."""
    units, false = collections.defaultdict(dict), collections.Counter()
    for r in ledger:
        for t in r["truth_keys"]:
            if refs[(r["specimen_key"], t)]["value"] == "present" and refs[(r["specimen_key"], t)]["copy_key"]:
                units[(r["specimen_key"], t)][r["arm"]] = r["class"]
        false[(r["specimen_key"], r["arm"])] += r["class"] == "false_call"
    per = collections.defaultdict(list)
    for (s, _), v in units.items():
        per[s].append(v)

    def diff(classes):
        return {s: (sum(v[x] in classes for v in vs) - sum(v[y] in classes for v in vs)) / len(vs) for s, vs in per.items()}
    return {"effect": diff(CORRECT), "effect_lenient": diff(LENIENT), "wrong_copy": diff(("wrong_copy", "over_placed")),
            "false_calls": {s: false[(s, x)] - false[(s, y)] for s in scored}, "lost_coverage": diff(SILENT)}, per


def contrast_events(b, e, ledger, refs, scored, status, x, y):
    """The paired comparison x minus y on one event endpoint."""
    p, lim = b["protocol"], b["protocol"]["limits"]
    cls = collections.defaultdict(dict)
    for r in ledger:
        if r["truth_keys"]:
            cls[(r["specimen_key"], r["truth_keys"][0])][r["arm"]] = r["class"]
    pos = {k: v for k, v in cls.items() if refs[k]["value"] == "present" and refs[k]["copy_key"]}
    fam = {s: c["family_cluster"] for s, c in scored.items()}
    mean = {k: cluster_mean(v, fam, p["seed"], p["bootstrap"], p["alpha"], lim["minimum_families"], bound=BOUND[k])
            for k, v in donor_differences(ledger, refs, scored, x, y)[0].items()}
    effect, harms = mean["effect"], {k: mean[k] for k in HARMS}
    pooled = [rate(sum(v[a] in CORRECT for v in pos.values()), len(pos)) for a in (x, y)]
    gates = {"benefit": verdict(effect, lim["benefit_margin"], "above"),
             **{k: verdict(v, lim[k + "_limit"], "below") for k, v in harms.items()}}
    if gates["benefit"] == "pass" and lim["minimum_informative_families"] is not None \
            and effect["informative_families"] < lim["minimum_informative_families"]:
        gates["benefit"] = "inconclusive"
    if any(v is None for v in lim.values()):
        decision = "exploratory: a limit is not set"
    elif "not_estimable" in gates.values():
        decision = "not estimable"
    elif "fail" in [gates[k] for k in harms]:
        decision = "harm above its limit"
    elif set(gates.values()) == {"pass"}:
        decision = "added value"
    else:
        decision = "no demonstrated benefit" if gates["benefit"] == "fail" else "inconclusive"
    paired = collections.Counter("both_correct" if c[x] in CORRECT and c[y] in CORRECT else f"{x}_only" if c[x] in CORRECT
                                 else f"{y}_only" if c[y] in CORRECT else "neither_correct" for c in pos.values())
    return {"contrast": [x, y], "events": len(pos), "paired": dict(sorted(paired.items())),
            "transitions": dict(sorted(collections.Counter(f"{v[y]} -> {v[x]}" for v in cls.values()).items())),
            "effect": effect, "effect_lenient": mean["effect_lenient"],
            "pooled": {x: pooled[0], y: pooled[1]}, "harms": harms, "gates": gates, "decision": decision}


def event_kind(v):
    return "SV" if max(len(v["ref"]), len(v["alt"])) >= match.SV_MIN else \
        "SNV" if len(v["ref"]) == len(v["alt"]) == 1 else "indel" if len(v["ref"]) != len(v["alt"]) else "MNV"


# ---- one value per specimen: counts, dosage, haplotype pairs ----

def whole(v, max_distance):
    """A measured dosage as a whole count, or None in the gray zone; the same rule as smn.whole_copies (B04)."""
    must(0 < max_distance < 0.5, "max_distance must lie between 0 and 0.5")
    return None if v is None or abs(v - round(v)) > max_distance else round(v)


def value_state(endpoint, truth, row, max_distance=None):
    """How one prediction row compares with a resolved reference value."""
    kind = schema.ENDPOINTS[endpoint][1]
    if kind == "dosage" and max_distance is not None and None in [whole(v, max_distance) for v in truth.values()]:
        return "reference_gray"   # the assay itself gives no whole count, whatever the arm did
    if row["status"] != "called":
        return row["status"]
    if row["value"] is None or row["alternatives"]:
        options = (row["alternatives"] or []) + ([row["value"]] if row["value"] is not None else [])
        hit = any(schema.canonical(endpoint, o) == schema.canonical(endpoint, truth) for o in options)
        return "set_compatible" if hit else "incorrect"
    if kind == "dosage":
        if max_distance is None:
            return "measured"
        got = {k: whole(v, max_distance) for k, v in row["value"].items()}
        return "gray" if None in got.values() else \
            "exact" if got == {k: whole(v, max_distance) for k, v in truth.items()} else "incorrect"
    if row["resolution"] != "resolved":
        return "partial"   # a value is printed, but part of it is missing or was chosen by convention
    return "exact" if schema.canonical(endpoint, row["value"]) == schema.canonical(endpoint, truth) else "incorrect"


def copies(value):
    """The gene copies of both homologs with their arrangement ignored. A deletion is no copy."""
    return sorted(t for h in value for t in h if t not in ("*5", "deletion"))


def value_table(b, e, scored, status):
    """Per arm tables and the paired comparison for an endpoint with one value per specimen."""
    p, kind = b["protocol"], schema.ENDPOINTS[e][1]
    near = p.get("max_distance", {}).get(e)
    refs, preds = {}, {}
    for r in b["reference"]:
        if r["endpoint"] == e:
            must(r["specimen_key"] not in refs, f"{e}: two reference values for {r['specimen_key']}")
            refs[r["specimen_key"]] = r
    must(set(refs) == set(scored), f"{e}: every scored specimen needs a reference row, unresolved included")
    for r in b["prediction"]:
        if r["endpoint"] == e and r["replicate"] == p["replicate"]:
            k = (r["specimen_key"], r["arm"])
            must(k not in preds, f"{e}: two predictions for one specimen")
            preds[k] = r
    ok = {s: r["value"] for s, r in refs.items() if r["resolution"] == "resolved"}
    out = {"flow": dict(sorted(collections.Counter(r["resolution"] for r in refs.values()).items())), "arms": {}}
    state = {}
    for a in p["plan"][e]:
        dev, conf, total = collections.defaultdict(list), collections.defaultdict(collections.Counter), 0
        for s, st in ((s, status[(s, e, a)]) for s in scored):
            row = preds.get((s, a))
            must(row["status"] == st if row else st != "called",
                 f"{e}: arm {a} is {st} for {s} but its row is {row['status'] if row else 'missing'}")
            if s not in ok:
                continue
            state[(s, a)] = value_state(e, ok[s], row or {"status": st}, near)
            if row and row["status"] == "called" and row["value"] and kind in ("counts", "dosage"):
                must(set(row["value"]) == set(ok[s]), f"{e}: components differ from the reference")
                for c, t in ok[s].items():
                    v = row["value"][c]
                    if v is not None:
                        dev[c].append(abs(v - t))
                        if kind == "counts":
                            conf[c][f"{t} -> {v}"] += 1
                total += None not in row["value"].values() and kind == "counts" and \
                    sum(row["value"].values()) == sum(ok[s].values())
        n = collections.Counter(v for (_, arm), v in state.items() if arm == a)
        whole_ = kind != "dosage" or near is not None   # without a max_distance a dosage has no exact match
        den = len(ok) - n["reference_gray"] if whole_ else 0
        called = sum(n[k] for k in ("exact", "incorrect", "set_compatible", "partial", "gray"))
        gap = set(b.get("cannot_report", {}).get(e, {}).get(a, ()))
        must(gap <= set(scored), f"{e}: cannot_report names a specimen that is not scored")
        out["arms"][a] = {"states": dict(sorted(n.items())), "exact": rate(n["exact"], den),
                          "exact_of_called": rate(n["exact"], called), "equal_sum": total if kind == "counts" else None,
                          "mean_abs_error": {c: math.fsum(v) / len(v) for c, v in sorted(dev.items())},
                          "confusion": {c: dict(sorted(v.items())) for c, v in sorted(conf.items())},
                          "exact_where_reportable": rate(sum(v == "exact" for (s, arm), v in state.items()
                                                             if arm == a and s not in gap),
                                                         sum(s not in gap for s in ok)) if gap else None}
        if kind == "haplotype_pair":   # coarser than exact, never added to it
            row = {s: preds.get((s, a)) or {"value": None, "alternatives": None} for s in ok}
            out["arms"][a]["same_copies"] = rate(sum(r["value"] is not None and copies(r["value"]) == copies(ok[s])
                                                     for s, r in row.items()), len(ok))
            out["arms"][a]["in_options"] = rate(sum(
                any(schema.canonical(e, o) == schema.canonical(e, ok[s])
                    for o in [*(r["alternatives"] or []), *([r["value"]] if r["value"] else [])])
                for s, r in row.items()), len(ok))
    if set(p["contrast"]) <= set(p["plan"][e]) and (kind != "dosage" or near is not None):
        x, y = p["contrast"]
        use = [s for s in ok if state[(s, x)] != "reference_gray"]
        pairs = collections.Counter((state[(s, x)] == "exact", state[(s, y)] == "exact") for s in use)
        alone = len({scored[s]["family_cluster"] for s in use}) == len(use)
        out["paired"] = {"both_correct": pairs[(True, True)], f"{x}_only": pairs[(True, False)],
                         f"{y}_only": pairs[(False, True)], "neither_correct": pairs[(False, False)],
                         "test": discordance(pairs[(True, False)], pairs[(False, True)], len(use), p["alpha"])
                         if use and alone else None,
                         "note": None if use and alone else "relatives in the set" if use else "no resolved specimen"}
    return out


# ---- report ----

def score(b):
    """(report, ledger) for one bundle."""
    scored, status = check(b)
    p, wins = b["protocol"], load_windows(b["windows"])
    events = [e for e in p["plan"] if schema.ENDPOINTS[e][1] == "event"]
    report = {"schema_version": schema.SCHEMA_VERSION, "run_id": p["run_id"], "partition": p["partition"],
              "bundle_sha256": digest(b), "protocol": p, "specimens": len(scored),
              "families": len({c["family_cluster"] for c in scored.values()}), "endpoints": {}}
    everything, outside = match_events(b, scored, status, wins, match.SV_RULE)
    strict = match_events(b, scored, status, wins)[0] if any(e.endswith(".sv") for e in events) else []
    spans = [[w.contig, w.start, w.end] for ws in wins.values() for w in ws.values()]
    for e in p["plan"]:
        if e not in events:
            report["endpoints"][e] = value_table(b, e, scored, status)
            continue
        refs = {(r["specimen_key"], r["unit_key"]): r for r in b["reference"] if r["endpoint"] == e}

        def table(ledger, a, keep=lambda r: True):
            """One arm over all specimens; unit keys are made unique across specimens first."""
            rows = [dict(r, truth_keys=[(r["specimen_key"], t) for t in r["truth_keys"]]) for r in ledger
                    if r["endpoint"] == e and r["arm"] == a]
            done = [s for s in scored if status[(s, e, a)] == "called"]
            bp = sum(max(0, min(z, w[2]) - max(q, w[1])) for s in done
                     for c, q, z in merged(i for m in b["masks"] if (m["specimen_key"], m["endpoint"]) == (s, e)
                                           for i in m["intervals"]) for w in spans if w[0] == c)
            return event_table([r for r in rows if keep(r)], refs, len(scored), len(done), bp)

        ledger = [r for r in everything if r["endpoint"] == e]
        out = {"flow": flow(refs), "arms": {a: dict(table(ledger, a), calls_outside_windows=outside[(e, a)])
                                            for a in p["plan"][e]}}
        kinds = sorted({event_kind(r["variant"]) for r in refs.values() if r["value"] == "present"})
        out["by_type"] = {k: {a: table(ledger, a, lambda r: r["truth_keys"] and event_kind(
            refs[r["truth_keys"][0]]["variant"]) == k)["copy_correct"] for a in p["plan"][e]} for k in kinds}
        if set(p["contrast"]) <= set(p["plan"][e]):
            x, y = p["contrast"]
            out["contrast"] = contrast_events(b, e, ledger, refs, scored, status, x, y)
            claims = claim_keys(b, ledger, wins)
            cells = [(s, e) for s in scored]
            out["additional_calls"] = {f"{x}_not_{y}": additional(claims, cells, x, y),
                                       f"{y}_not_{x}": additional(claims, cells, y, x)}
        if e.endswith(".sv"):
            out["exact_sequence_only"] = {a: table(strict, a)["copy_correct"] for a in p["plan"][e]}
        report["endpoints"][e] = out
    return report, everything


def flow(refs):
    n = collections.Counter()
    for r in refs.values():
        n["enrolled"] += 1
        if r["value"] is None:
            n[r["resolution"]] += 1
        else:
            n["truth_positive" if r["value"] == "present" else "truth_absent"] += 1
            n["copy_resolved_positive"] += r["value"] == "present" and r["copy_key"] is not None
    return dict(sorted(n.items()))


def digest(b):
    return hashlib.sha256(json.dumps(b, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def main(argv=None):
    a = sys.argv[1:] if argv is None else argv
    if len(a) != 3:
        sys.exit(__doc__)
    with open(a[0]) as fh:
        report, ledger = score(json.load(fh))
    with open(a[1], "w") as fh:
        json.dump(report, fh, indent=1, sort_keys=True)
        fh.write("\n")
    with open(a[2], "w") as fh:
        fh.writelines(json.dumps(r, sort_keys=True) + "\n" for r in ledger)


if __name__ == "__main__":
    main()
