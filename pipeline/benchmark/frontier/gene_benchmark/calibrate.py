#!/usr/bin/env python3
"""Gene benchmark B06/B09: measure on development data what the open scoring rules need.

    calibrate.py constants REF.fa CHROM OUT.json [--donors DONORS.json] --person TRUTH_PREFIX SEGDUPS_OR_- ARM=CALLS.vcf [ARM=CALLS.vcf ...]
                                                 [--person ...]
        Match real calls of development people again under other matching constants (GRID) and count what changes.
        --donors also writes, for the "families" command, what the first two arms found in segmental duplications.
        TRUTH_PREFIX_1.vcf/.bed and _2.vcf/.bed are the two haplotype truths of tier3/truth_calls.py.
    calibrate.py donors BUNDLE.json OUT.json [--endpoint E]
        Per-donor results of the contrast in one development bundle, one donor per family, for the next command.
    calibrate.py families DONORS.json OUT.json [--measure M] [--events K ...] [--counts COUNTS.json]
                          [--detect N ...] [--shrink X] [--margin M] [--studies N] [--reps N]
        Draw studies of 5 to 60 families from real development donors and report how often score.py's interval
        contains the true mean, and (measure "effect") how often its lower end clears the margin.
        COUNTS.json is a bare list of events per person; each simulated person then gets one of them, 0 included.
        --detect N finds the smallest true gain that N families would show with 90% power.
        DONORS.json: {"effect": [{"pairs": [both arms right, only A+, only B+, neither]}, ...],
        "false_calls": [{"value": B+ minus A+}, ...]}
    calibrate.py limits BUNDLE.json RERUN.json OUT.json [--endpoint E]
        The same development donors scored with two graph builds: rerun noise, and the margin and limits it gives.
    calibrate.py readout OUT.json k31m2=BUNDLE.json [k51m3=BUNDLE.json ...] [--endpoint E]
        The same development donors read with several candidate rules of the readout: counts per arm, and the rule that
        "Who sets the thresholds" in FRONTIER_GENE_ARMS.md selects, for the three arms together and for each alone.
    calibrate.py gate BUNDLE.json RERUN.json OUT.json --unknown BUILD1.json BUILD2.json [--cause TEXT] [--endpoint E]
        The pilot's test people on both graph builds, read by docs/frontier/FRONTIER_GENE_PILOT_GATE.md. --unknown
        takes the output of `locus_pilot.py unknown` for each build. --cause: why the arms differ there, only if it was
        written down before the test people were read and is how the method works, not a fault.

How each number turns into a rule is fixed in docs/frontier/FRONTIER_GENE_SCORING.md, "How the open rules are chosen".
Development people only: no command may see a final case. DONORS.json has one row per person without a name and stays
in the private workspace. The other outputs are totals over people.
"""
import argparse
import collections
import json
import os
import random
import re
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import realistic  # noqa: E402
from gene_benchmark import match, score  # noqa: E402

GRID = {"CLUSTER_GAP": (10, 20, 50, 100, 200), "MAX_ITEMS": (6, 8, 10, 12), "JOIN_GAP": (0, 10, 30, 50)}
GAINS = [g / 100 for g in range(2, 51)]
FAMILIES = (5, 8, 10, 12, 15, 20, 25, 30, 40, 50, 59, 60)
FLOOR = {"effect": 0.01, "wrong_copy": 0.01, "lost_coverage": 0.01, "false_calls": 0.1}   # smallest margin or limit used
CEILING = {"wrong_copy": 0.05, "lost_coverage": 0.05, "false_calls": 0.5}   # a noisier harm gets no limit
READOUT_ARMS, JUDGED, ERRORS, TIE = ("A+", "B+", "C+"), 60, 0.05, 0.02   # claims per arm, error share, recovery
GATE = {"error_share": 0.10, "added_errors": 0.05, "recovery": 0.50, "unknown_difference": 0.05, "rerun_noise": 0.05}
OUTCOMES = ("go_on", "hold", "exploratory", "development")   # the last one that any check gives is the result
WINDOW, EDGE = 10_000, 1_000   # bp; windows are cut only where no record lies within EDGE


# ---- real calls as schema-like rows ----

def small(seq, pos, ref, alt):
    """(0-based start, ref, alt) placed leftmost, or None for no change and for SVs."""
    s, r, a = match.trim(match.Window({"copy_key": "", "contig": "", "start": pos - 1, "strand": "+", "sequence": ref,
                                       "blocks": []}), {"contig": "", "start": pos - 1, "ref": ref, "alt": alt})
    if not (r or a) or max(len(r), len(a)) >= match.SV_MIN:
        return None
    match.must(seq[pos - 1:pos - 1 + len(ref)] == ref, f"reference allele mismatch at {pos}")
    return match.shifts(seq, (s + pos - 1, r, a))[0]


def row(chrom, change, haps, dose, key, name):
    s, r, a = change
    return {key: name, "endpoint": "small", "copy_key": chrom, "resolution": "resolved", "value": "present",
            "status": "called", "dose": dose, "haplotypes": haps, "phase_set": "one",
            "variant": {"contig": chrom, "start": s, "end": s + len(r), "ref": r, "alt": a}}


def read_truth(prefix, chrom, seq, mask):
    """Truth rows inside the callable mask, and how many records repeat a change on one haplotype."""
    seen, repeats = collections.defaultdict(list), 0
    for h in (1, 2):
        for line in open(f"{prefix}_{h}.vcf"):
            f = line.rstrip("\n").split("\t")
            if line.startswith("#") or f[0] != chrom:
                continue
            c = small(seq, int(f[1]), f[3].upper(), f[4].upper())
            if c is None:
                continue
            lo, hi = match.span(seq, c)
            if any(s <= lo and hi <= e for _, s, e in mask):
                repeats += h in seen[c]
                seen[c] = sorted({*seen[c], h})
    return [row(chrom, c, h, len(h), "unit_key", f"u{i}") for i, (c, h) in enumerate(sorted(seen.items()))], repeats


def read_calls(path, chrom, seq):
    out = []
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if line.startswith("#") or f[0] != chrom:
            continue
        gt = f[9].split(":")[0]
        alleles = gt.replace("|", "/").split("/")
        for i, alt in enumerate(f[4].upper().split(","), 1):
            on = [h for h, a in enumerate(alleles, 1) if a == str(i)]
            c = small(seq, int(f[1]), f[3].upper(), alt) if on else None
            if c:
                haps = ["*"] if len(on) == len(alleles) else on if "|" in gt else None
                out.append(row(chrom, c, haps, len(on), "prediction_key", f"p{len(out)}"))
    return out


def cut(rows, size):
    """[start, end) windows that together hold every row, cut only in empty stretches."""
    out = []
    for s, e in sorted((r["variant"]["start"], r["variant"]["end"]) for r in rows):
        if out and (s <= out[-1][1] + 2 * EDGE or e - out[-1][0] <= WINDOW):
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [(max(0, s - EDGE), min(size, e + EDGE)) for s, e in out]


# ---- matching constants ----

def matched(chrom, seq, truth, calls, mask, sd):
    """Counts of one person and arm under match.py's present constants, in and outside segmental duplications, and
    {unit: found} for the units inside them."""
    n, found = collections.Counter(), {}
    spans = cut(truth + calls, len(seq))
    put = {"unit_key": collections.defaultdict(list), "prediction_key": collections.defaultdict(list)}
    for r in truth + calls:
        k = next(i for i, (a, b) in enumerate(spans) if a <= r["variant"]["start"] and r["variant"]["end"] <= b)
        put["unit_key" if "unit_key" in r else "prediction_key"][k].append(r)
    at = {r.get("unit_key") or r["prediction_key"]: r["variant"]["start"] for r in truth + calls}
    for k, (a, b) in enumerate(spans):
        w = match.Window({"copy_key": chrom, "contig": chrom, "start": a, "strand": "+", "sequence": seq[a:b],
                          "blocks": [[0, 0, b - a]]})
        for m in match.match_window({chrom: w}, put["unit_key"][k], put["prediction_key"][k], mask):
            place = "sd" if realistic.inside(chrom, at[(m["truth_keys"] or m["prediction_keys"])[0]], sd) else "other"
            n[place, m["class"]] += 1
            if place == "sd" and m["truth_keys"]:
                found[m["truth_keys"][0]] = m["class"] in match.FOUND
    return n, found


def pairs(units):
    """[both, only a, only b, neither] of (a right, b right) pairs."""
    n = collections.Counter(units)
    return [n[True, True], n[True, False], n[False, True], n[False, False]]


def constants(ref_fa, chrom, people, donors=None):
    """People: [(truth prefix, segdup BED or None, {arm: calls VCF})]. One constant is changed at a time."""
    seq = dict(realistic.read_fasta(ref_fa))[chrom]
    data, repeats = [], 0
    for prefix, segdups, arms in people:
        mask = realistic.intersect(*(realistic.read_bed(f"{prefix}_{h}.bed", chrom) for h in (1, 2)))
        truth, again = read_truth(prefix, chrom, seq, mask)
        repeats += again
        sd = realistic.read_bed(segdups, chrom) if segdups else []
        data.append((truth, mask, sd, {a: read_calls(p, chrom, seq) for a, p in arms.items()}))
    base = {k: getattr(match, k) for k in GRID}
    donors = [] if donors is None else donors
    out = {"people": len(people), "truth_units": sum(len(t) for t, *_ in data),
           "truth_records_repeated_on_a_haplotype": repeats, "base": base, "settings": []}
    for name, value in [(None, None)] + [(k, v) for k, vs in GRID.items() for v in vs if v != base[k]]:
        if name:
            setattr(match, name, value)
        try:
            begun, arms = time.time(), collections.defaultdict(collections.Counter)
            for truth, mask, sd, calls in data:
                hits = []
                for a, rows in calls.items():
                    n, found = matched(chrom, seq, truth, rows, mask, sd)
                    arms[a] += n
                    hits.append(found)
                if name is None and len(hits) > 1 and hits[0]:
                    donors.append({"pairs": pairs((hits[0][u], hits[1][u]) for u in hits[0])})
        finally:
            for k, v in base.items():
                setattr(match, k, v)
        table = {a: {p: {c: v for (q, c), v in sorted(n.items()) if q == p} for p in ("sd", "other")}
                 for a, n in sorted(arms.items())}
        out["settings"].append({**base, **({name: value} if name else {}), "changed": name,
                                "seconds": round(time.time() - begun, 1), "arms": table})
    out["choice"] = {k: choose(out, k) for k in GRID}
    return out


def tally(setting, test):
    return sum(v for arm in setting["arms"].values() for part in arm.values() for c, v in part.items() if test(c))


def choose(out, name):
    """The rule of FRONTIER_GENE_SCORING.md for one matching constant, or None if no tried value meets it."""
    rows = {s[name]: s for s in out["settings"] if s["changed"] in (None, name)}
    units = out["truth_units"] * max(1, len(out["settings"][0]["arms"]))
    if name == "CLUSTER_GAP":
        found = {v: tally(s, lambda c: c in match.FOUND) for v, s in rows.items()}
        return next(v for v in sorted(found) if found[v] >= max(found.values()) - 0.001 * units)
    if name == "MAX_ITEMS":
        return next((v for v in sorted(rows) if tally(rows[v], lambda c: c == "missed.search_limit") <= 0.005 * units), None)

    def ahead(s):   # which arm makes more false calls
        n = [sum(part.get("false_call", 0) for part in arm.values()) for _, arm in sorted(s["arms"].items())]
        return [(x > y) - (x < y) for i, x in enumerate(n) for y in n[i + 1:]]
    return out["base"][name] if len({tuple(ahead(s)) for s in rows.values()}) == 1 else None


# ---- real development bundles ----

def contrast(b, e):
    """({measure: {donor: B+ minus A+}}, {donor: classes}, {donor: family}) of one development bundle."""
    match.must(b["protocol"]["partition"] == "development", "calibration may only read development donors")
    scored, _ = score.check(b)
    refs = {(r["specimen_key"], r["unit_key"]): r for r in b["reference"] if r["endpoint"] == e}
    ledger = [r for r in score.score(b)[1] if r["endpoint"] == e]
    return (*score.donor_differences(ledger, refs, scored, *b["protocol"]["contrast"]),
            {s: c["family_cluster"] for s, c in scored.items()})


def donors(b, e):
    diffs, per, family = contrast(b, e)
    x, y = b["protocol"]["contrast"]

    def one(names):   # the first donor of each family
        first = {family[s]: s for s in sorted(names, reverse=True)}
        return [first[f] for f in sorted(first)]
    return {"effect": [{"pairs": pairs((v[y] in score.CORRECT, v[x] in score.CORRECT) for v in per[s])} for s in one(per)], **{m: [{"value": diffs[m][s]} for s in one(diffs[m])] for m in score.HARMS}}


def limits(b, again, e):
    """Rerun noise is the mean absolute change in the contrast. The benefit margin takes its upper 95% bound. A harm
    limit takes the mean and has a ceiling, because there a wide bound would make passing easier."""
    for k in ("cohort", "reference", "masks", "windows"):
        match.must(sorted(map(str, b[k])) == sorted(map(str, again[k])), f"the two runs differ in {k}")
    match.must(b["protocol"]["contrast"] == again["protocol"]["contrast"], "the two runs differ in contrast")
    (one, _, family), (two, _, _) = contrast(b, e), contrast(again, e)
    out, p = {"endpoint": e, "noise": {}, "limits": {}}, b["protocol"]
    for m, least in FLOOR.items():
        moved = {s: abs(two[m][s] - v) for s, v in one[m].items()}
        r = score.cluster_mean(moved, family, p["seed"], p["bootstrap"], 0.05, 1, bound=score.BOUND[m] and 2)
        out["noise"][m] = {k: r[k] for k in ("donors", "families", "estimate", "high", "note")}
        if m == "effect":
            out["limits"]["benefit_margin"] = None if r["high"] is None else max(least, r["high"])
        else:
            ok = r["estimate"] is not None and r["estimate"] <= CEILING[m]
            out["limits"][m + "_limit"] = max(least, r["estimate"]) if ok else None
    return out


def reading(b, e):
    """{arm: counts} of one readout rule. A claim is judged only where the donor's mask is open on the copy it names:
    elsewhere a right claim could still be confirmed but a wrong one could not, and errors would look too rare."""
    match.must(b["protocol"]["partition"] == "development", "calibration may only read development donors")
    match.must(set(READOUT_ARMS) <= set(b["protocol"]["plan"].get(e, ())), f"the plan needs {READOUT_ARMS} for {e}")
    ledger = [r for r in score.score(b)[1] if r["endpoint"] == e]
    known = {(r["specimen_key"], r["unit_key"]) for r in b["reference"]
             if r["endpoint"] == e and r["value"] == "present" and r["copy_key"]}
    wins = score.load_windows(b["windows"])
    preds = {(r["specimen_key"], r["arm"], r["prediction_key"]): r for r in b["prediction"]
             if r["endpoint"] == e and r["replicate"] == b["protocol"]["replicate"]}
    masks = collections.defaultdict(list)
    for m in b["masks"]:
        if m["endpoint"] == e:
            masks[m["specimen_key"]] += m["intervals"]

    def is_open(s, p):
        w, at = next((w, at) for w in wins.values() for at in [match.locate(p["variant"], w)] if at)
        for c in [p["copy_key"]] if p["copy_key"] else w:
            change = match.transfer(match.trim(w[at], p["variant"]), w[at], w[c]) if c in w else None
            if change is None:
                if p["copy_key"]:
                    return False
                continue   # an open claim cannot mean a copy on which the change does not exist
            lo, hi = match.span(w[c].seq, change)
            if not any(x == w[c].contig and a <= w[c].start + lo and w[c].start + hi <= z
                       for x, a, z in score.merged(masks[s])):
                return False
        return True
    out = {}
    for arm in READOUT_ARMS:
        n, right = collections.Counter(), collections.defaultdict(list)
        for r in (r for r in ledger if r["arm"] == arm):
            s = r["specimen_key"]
            if r["class"] in score.CLAIM:
                kind = score.CLAIM[r["class"]]
                n[kind if kind == "unresolved" or all(is_open(s, preds[(s, arm, k)]) for k in r["prediction_keys"])
                  else "outside_mask"] += 1
            for t in r["truth_keys"]:
                if (s, t) in known:
                    right[s].append(r["class"] in score.CORRECT)
        judged = n["correct"] + n["wrong_copy"] + n["unassigned"] + n["contradicted"]
        out[arm] = {"claims": dict(sorted(n.items())), "judged": judged, "people": len(right),
                    "error_share": (n["wrong_copy"] + n["contradicted"]) / judged if judged else None,
                    "recovery": sum(sum(v) / len(v) for v in right.values()) / len(right) if right else None}
    return out


def pick(rules, arms):
    """The written rule: enough judged claims and few errors, then recovery, then the smallest k and most molecules."""
    def mean(name, field):
        return sum(rules[name][a][field] for a in arms) / len(arms)
    ok = [n for n, r in rules.items() if all(r[a]["judged"] >= JUDGED and r[a]["people"] for a in arms)
          and mean(n, "error_share") <= ERRORS + 1e-9]
    best = max((mean(n, "recovery") for n in ok), default=None)

    def order(name):
        k, molecules = map(int, re.findall(r"\d+", name))
        return k, -molecules
    return min((n for n in ok if mean(n, "recovery") >= best - TIE - 1e-9), key=order, default=None)


def readout(bundles, e):
    match.must(bundles and all(re.fullmatch(r"k\d+m\d+", n) for n in bundles), "name each rule like k51m3")
    one = next(iter(bundles.values()))
    for k in ("cohort", "reference", "masks", "windows"):
        match.must(all(sorted(map(str, b[k])) == sorted(map(str, one[k])) for b in bundles.values()),
                   f"the rules differ in {k}")
    rules = {n: reading(b, e) for n, b in bundles.items()}
    return {"endpoint": e, "rules": rules, "choice": pick(rules, READOUT_ARMS),
            "choice_of_each_arm": {a: pick(rules, (a,)) for a in READOUT_ARMS}}


def gate(b, again, unknown, e, cause=None):
    """The pilot's checks and their joint result. No check looks at how large a gain is, only whether there is one."""
    x, y = b["protocol"]["contrast"]
    shares = [{a: {k: u["arms"][a[0]][k] for k in ("unknown_share", "joined_unknown_share")} for a in (y, x)} for u in unknown]
    match.must(len(shares) == 2, "--unknown needs one file for each of the two builds")
    apart = max(abs(s[x][k] - s[y][k]) for s in shares for k in s[x])
    noise, builds = limits(b, again, e)["noise"], (b, again)
    seen, cells = [reading(z, e) for z in builds], [r for z in builds for r in z["execution"] if r["endpoint"] == e]
    diffs = [contrast(z, e) for z in builds]
    n = len(diffs[0][0]["effect"])
    match.must(n, "no person has a present change with a known copy")

    def mean(arm, field):
        v = [s[arm][field] for s in seen]
        return None if None in v else sum(v) / len(v)
    errors = {a: mean(a, "error_share") for a in (x, y)}
    answered = {s for _, per, _ in diffs for s, vs in per.items() if any(v[a] in score.CORRECT for v in vs for a in (x, y))}
    gain = sum(sum(d["effect"].values()) / n for d, _, _ in diffs) / 2
    checks = []

    def check(name, value, ok, outcome):   # ok is None when the claims are too few to say
        checks.append({"check": name, "value": value, "result": "not_judged" if ok is None else "go_on" if ok else outcome})
    judged = min(s[a]["judged"] for s in seen for a in (x, y))
    enough = judged >= JUDGED
    check("cells_that_did_not_finish", bad := sum(r["status"] != "called" for r in cells), not bad, "development")
    check("fewest_judged_claims", judged, enough, "exploratory")
    check("error_share", errors, max(errors.values()) <= GATE["error_share"] + 1e-9 if enough else None, "development")
    check("added_errors", errors[x] - errors[y] if enough else None,
          errors[x] - errors[y] <= GATE["added_errors"] + 1e-9 if enough else None, "development")
    recovery = {a: mean(a, "recovery") for a in (x, y)}
    check("recovery", recovery, max(recovery.values()) >= GATE["recovery"] - 1e-9, "development")
    check("people_without_a_correct_variant", n - len(answered), len(answered) == n, "development")
    check("unknown_panel_share", {"largest_difference": apart, "builds": shares, "cause": cause},
          apart <= GATE["unknown_difference"] + 1e-9 or bool(cause), "development")
    check("rerun_noise", noise["effect"]["estimate"], noise["effect"]["estimate"] <= GATE["rerun_noise"] + 1e-9, "development")
    check("gain", gain, gain > 1e-9, "hold")
    return {"endpoint": e, "people": n, "checks": checks, "arms": seen, "noise": noise,
            "result": max((c["result"] for c in checks if c["result"] != "not_judged"), key=OUTCOMES.index)}


# ---- number of families ----

def gain(d):
    _, a, b, _ = d["pairs"]
    return (b - a) / sum(d["pairs"])


def study(donors, n, events, scale, rng):
    """One simulated study: n families drawn from real donors, each with K events, a number drawn from a list, or its
    own number (None). A person without events is recruited and gives no value, as in score.py. scale multiplies each
    donor's gain; the share of events on which the arms disagree stays, unless the gain needs more."""
    values = {}
    for i in range(n):
        d = rng.choice(donors)
        if "value" in d:
            values[i] = d["value"]
            continue
        m, g = sum(d["pairs"]), max(-1, min(1, scale * gain(d)))
        k = rng.choice(events) if isinstance(events, list) else events or m
        split = max((d["pairs"][1] + d["pairs"][2]) / m, abs(g))
        win = (split + g) / 2
        if k:
            draws = [rng.random() for _ in range(k)]
            values[i] = (sum(r < win for r in draws) - sum(win <= r < split for r in draws)) / k
    return values


def cell(donors, measure, n, events, scale, true, margin, studies, reps, seed):
    """Coverage of the true mean, and power for the effect, over simulated studies of n families."""
    hold, clear, differ, rng = 0, 0, [], random.Random(f"{seed} {n} {events if not isinstance(events, list) else 'counts'}")
    for i in range(studies):
        r = score.cluster_mean(study(donors, n, events, scale, rng), range(n), seed + i, reps, 0.05, 1,
                               bound=score.BOUND[measure])
        if r["low"] is not None:   # no interval counts as a miss
            hold += r["low"] <= true <= r["high"]
            clear += r["low"] > margin
        differ.append(r["informative_families"])
    out = {"events": "counts" if isinstance(events, list) else events, "families": n, "coverage": hold / studies}
    if measure == "effect":   # 95% of studies have at least this many families in which the arms differ
        out.update(power=clear / studies, informative_families=sorted(differ)[int(0.05 * studies)])
    return out


def detectable(donors, n, events, margin, studies, reps, seed):
    """The smallest gain of GAINS with 90% power at n families, by bisection, or None if the largest has less."""
    mean = sum(map(gain, donors)) / len(donors)
    match.must(mean > 0, "the development gain must be positive to be scaled")

    def power(g):
        return cell(donors, "effect", n, events, g / mean, g, margin, studies, reps, seed)["power"]
    lo, hi = 0, len(GAINS)
    while lo < hi:
        mid = (lo + hi) // 2
        lo, hi = (lo, mid) if power(GAINS[mid]) >= 0.9 else (mid + 1, hi)
    return GAINS[lo] if lo < len(GAINS) else None


def families(donors, measure="effect", events=(None,), shrink=0.5, margin=0.01, studies=2000, reps=1000, seed=20261223,
             sizes=FAMILIES, detect=()):
    match.must(donors, "no donor to draw from")
    out = {"measure": measure, "donors": len(donors), "studies": studies, "reps": reps, "seed": seed}
    if measure == "effect":
        match.must(all(sum(d["pairs"]) for d in donors), "every donor needs at least one event")
        true = shrink * sum(map(gain, donors)) / len(donors)
        out.update(true_mean=true, margin=margin, shrink=shrink,
                   missed_by_a=sum(1 - sum(d["pairs"][:2]) / sum(d["pairs"]) for d in donors) / len(donors),
                   disagreement=sum(sum(d["pairs"][1:3]) / sum(d["pairs"]) for d in donors) / len(donors))
    else:
        true, events = sum(d["value"] for d in donors) / len(donors), (None,)
        out["true_mean"] = true
    out["cells"], out["choice"], out["smallest_detectable_gain"] = [], {}, []
    for k in events:
        name = "counts" if isinstance(k, list) else str(k)
        cells = [cell(donors, measure, n, k, shrink, true, margin, studies, reps, seed) for n in sorted({*sizes, *detect})]
        out["cells"] += cells
        out["choice"][name] = next((c for i, c in enumerate(cells) if c.get("power", 1) >= 0.9
                                    and all(d["coverage"] >= 0.93 for d in cells[i:])), None)
        if measure == "effect":
            out["smallest_detectable_gain"] += [{"events": name, "families": n, "gain": detectable(
                donors, n, k, margin, studies, reps, seed)} for n in detect]
    return out


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("constants")
    c.add_argument("ref_fa"), c.add_argument("chrom"), c.add_argument("out")
    c.add_argument("--donors")
    c.add_argument("--person", nargs="+", action="append", required=True)
    f = sub.add_parser("families")
    f.add_argument("donors"), f.add_argument("out")
    f.add_argument("--measure", choices=("effect", *score.HARMS), default="effect")
    f.add_argument("--events", type=int, nargs="*", default=[])
    f.add_argument("--counts")
    f.add_argument("--detect", type=int, nargs="*", default=[])
    for name, kind, default in (("shrink", float, 0.5), ("margin", float, 0.01), ("studies", int, 2000), ("reps", int, 1000)):
        f.add_argument("--" + name, type=kind, default=default)
    for cmd, files in (("donors", ("bundle",)), ("limits", ("bundle", "rerun"))):
        q = sub.add_parser(cmd)
        for name in (*files, "out"):
            q.add_argument(name)
        q.add_argument("--endpoint", default="smn.small_variant")
    r = sub.add_parser("readout")
    r.add_argument("out"), r.add_argument("bundles", nargs="+", metavar="RULE=BUNDLE.json")
    r.add_argument("--endpoint", default="smn.small_variant")
    g = sub.add_parser("gate")
    g.add_argument("bundle"), g.add_argument("rerun"), g.add_argument("out")
    g.add_argument("--unknown", nargs=2, metavar="UNKNOWN.json", required=True)
    g.add_argument("--cause")
    g.add_argument("--endpoint", default="smn.small_variant")
    a = p.parse_args(argv)

    def load(path):
        with open(path) as fh:
            return json.load(fh)
    if a.cmd == "constants":
        rows = []
        res = constants(a.ref_fa, a.chrom, [(x[0], None if x[1] == "-" else x[1], dict(y.split("=", 1) for y in x[2:]))
                                            for x in a.person], rows)
        if a.donors:
            with open(a.donors, "w") as fh:
                json.dump({"effect": rows}, fh)
    elif a.cmd == "families":
        counts = load(a.counts) if a.counts else None
        match.must(counts is None or counts and all(type(k) is int and k >= 0 for k in counts) and any(counts),
                   "COUNTS.json must be a list of whole numbers, not all 0")
        res = families(load(a.donors)[a.measure], a.measure, [counts] if counts else [None, *a.events], a.shrink,
                       a.margin, a.studies, a.reps, detect=a.detect)
    elif a.cmd == "readout":
        match.must(len({x.partition("=")[0] for x in a.bundles}) == len(a.bundles), "a rule is given twice")
        res = readout({n: load(path) for n, _, path in (x.partition("=") for x in a.bundles)}, a.endpoint)
    elif a.cmd == "gate":
        res = gate(load(a.bundle), load(a.rerun), [load(z) for z in a.unknown], a.endpoint, a.cause)
    elif a.cmd == "donors":
        res = donors(load(a.bundle), a.endpoint)
    else:
        res = limits(load(a.bundle), load(a.rerun), a.endpoint)
    with open(a.out, "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
