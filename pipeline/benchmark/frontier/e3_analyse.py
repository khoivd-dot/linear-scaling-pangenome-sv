#!/usr/bin/env python3
"""Frontier E3 analysis (docs/FRONTIER_E3.md section 4): paired arm-minus-M differences and the pre-registered rules.

    e3_analyse.py SUMMARY.json OUT.json [--labels tier4/haps_e3_labels.tsv] [--stats DIR]
                  [--other SUMMARY_p98k311.json] [--spot SUMMARY_spot.json] [--plant PLANT.json]
SUMMARY is tier4/summarize.py's output for one tier4-e3 run (graphs "<region>.<strategy>"). Caller: path-walk
--refill-ends (truth_pathwalk_refill; primary) and vg deconstruct + vcfbub -a 10000 (truth_a10k; secondary).
Per haplotype, F1 inside (f1_sd) and outside (f1_other) GIAB v3.3 segdups; haplotypes with no in-SD truth record
are left out of in-SD statistics. Interval: 95% bootstrap of the mean over people (both haplotypes move together),
10,000 resamples, seed 42.

Rules, applied only when the run's setting is p95k79 (primary): 1 median r17 in-SD F1 gain F-M >= 0.05; 2 its
interval excludes 0; 3 the spot-check run's median gain >= 0.035 (--spot); 4 planted variants: at least 200
accepted and F's wrong-copy count <= M's + 5 (--plant); 5 median F-M >= -0.015 outside SDs at r17 and inside SDs
at r22. "Closes most of the gap" additionally needs median(F-M) >= half the median paired gap M(p98k311) - M(p95k79)
at r17 (--other).
"""
import argparse
import csv
import json
import os
import random
import statistics

HERE = os.path.dirname(os.path.abspath(__file__))
CALLERS = {"pathwalk_refill": "truth_pathwalk_refill", "deconstruct_a10k": "truth_a10k"}


def per_hap(summary, graph, caller, field):
    g = summary["graphs"].get(graph) or {}
    t = g.get(CALLERS[caller])
    if not t:
        return {}
    out = {}
    for h, v in t["per_hap"].items():
        a = v["all"]
        if field == "f1_sd" and not a.get("n_sd"):
            continue
        out[h] = a[field]
    return out


def boot_mean(diffs, n=10_000, seed=42):
    """diffs: {haplotype: value}; resample people (SAMPLE of SAMPLE#HAP)."""
    people = {}
    for h, v in diffs.items():
        people.setdefault(h.split("#")[0], []).append(v)
    keys = sorted(people)
    if len(keys) < 2:
        return None
    rng = random.Random(seed)
    means = []
    for _ in range(n):
        vals = [x for k in (rng.choice(keys) for _ in keys) for x in people[k]]
        means.append(sum(vals) / len(vals))
    means.sort()
    return [round(means[int(0.025 * n)], 4), round(means[int(0.975 * n) - 1], 4)]


def compare(summary, region, arm, caller, field, base="mono"):
    a = per_hap(summary, f"{region}.{arm}", caller, field)
    m = per_hap(summary, f"{region}.{base}", caller, field)
    d = {h: round(a[h] - m[h], 4) for h in a if h in m}
    if not d:
        return None
    return {"n": len(d), "median": round(statistics.median(d.values()), 4),
            "mean": round(sum(d.values()) / len(d), 4), "ci95_mean": boot_mean(d), "per_hap": d}


def labels(path):
    if not path or not os.path.exists(path):
        return {}
    return {r["prefix"]: r["label"] for r in csv.DictReader(open(path), delimiter="\t")}


def describe(summary, lab):
    """Descriptive counts, no rule attached: graph length and per-haplotype self-revisit share (bp re-entering nodes
    the path already used; merged paralogs show up here without any reference), final and seqwish graphs."""
    out = {}
    for name, g in sorted(summary["graphs"].items()):
        e = {"final_total_bp": (g.get("stats") or {}).get("total_bp")}
        for key, rv in (("final", g.get("path_revisit_share")), ("seqwish", (g.get("seqwish") or {}).get("path_revisit_share"))):
            if not rv:
                continue
            ref = [v for k, v in rv.items() if k.startswith("GRCh38#")]
            hap = {"#".join(k.split("#")[:2]): v for k, v in rv.items() if not k.startswith("GRCh38#")}
            e[f"{key}_grch38_revisit"] = ref[0] if ref else None
            e[f"{key}_hap_revisit_median"] = round(statistics.median(hap.values()), 4) if hap else None
            for L in ("H1", "H2"):
                v = [x for h, x in hap.items() if lab.get(h) == L]
                if v and name.startswith("r17"):
                    e[f"{key}_hap_revisit_median_{L}"] = round(statistics.median(v), 4)
        if g.get("seqwish"):
            e["seqwish_total_bp"] = g["seqwish"].get("total_bp")
        out[name] = e
    return out


def analyse(summary, lab=None, stats=None, other=None, spot=None, plant=None):
    lab = lab or {}
    setting = summary.get("pggb")
    arms = sorted({k.split(".", 1)[1] for k in summary["graphs"]} - {"mono"})
    res = {"setting": setting, "rep": summary.get("rep"), "arms": {}}
    for region in ("r17", "r22"):
        for arm in arms:
            if f"{region}.{arm}" not in summary["graphs"]:
                continue
            e = {}
            for caller in CALLERS:
                for field in ("f1_sd", "f1_other"):
                    c = compare(summary, region, arm, caller, field)
                    if c and region == "r17" and lab:
                        for L in ("H1", "H2"):
                            v = [x for h, x in c["per_hap"].items() if lab.get(h) == L]
                            c[f"median_{L}"] = round(statistics.median(v), 4) if v else None
                            c[f"n_{L}"] = len(v)
                    e[f"{caller}.{field}"] = c
            res["arms"][f"{region}.{arm}"] = e
    for region in ("r17", "r22"):
        for caller in CALLERS:
            m = per_hap(summary, f"{region}.mono", caller, "f1_sd")
            if m:
                res.setdefault("mono_in_sd_median", {})[f"{region}.{caller}"] = round(statistics.median(m.values()), 4)
    res["graph"] = describe(summary, lab)
    if stats:
        res["paf"] = stats
    if setting != "p95k79":
        res["rules"] = "not applied (secondary setting)"
        return res
    f17 = (res["arms"].get("r17.F") or {}).get("pathwalk_refill.f1_sd")
    f17o = (res["arms"].get("r17.F") or {}).get("pathwalk_refill.f1_other")
    f22 = (res["arms"].get("r22.F") or {}).get("pathwalk_refill.f1_sd")
    rules = {}
    rules["1_median_gain_ge_0.05"] = bool(f17 and f17["median"] >= 0.05)
    rules["2_ci_excludes_0"] = bool(f17 and f17["ci95_mean"] and (f17["ci95_mean"][0] > 0 or f17["ci95_mean"][1] < 0))
    if spot:
        s = compare(spot, "r17", "F", "pathwalk_refill", "f1_sd")
        res["spot"] = s
        rules["3_spot_median_ge_0.035"] = bool(s and s["median"] >= 0.035)
    else:
        rules["3_spot_median_ge_0.035"] = "pending"
    if plant:
        # frontier/plant.py score: "planted" counts the accepted sites (plant writes only those); callers M and F
        acc = plant.get("planted")
        tally = {c: plant.get("callers", {}).get(c, {}).get("all", {}) for c in ("M", "F")}
        wm, wf = tally["M"].get("wrong_copy"), tally["F"].get("wrong_copy")
        res["plant"] = {"accepted": acc, "M": tally["M"], "F": tally["F"]}
        if acc is not None and acc < 200:
            rules["4_planted"] = "inconclusive (fewer than 200 accepted)"
        else:
            rules["4_planted"] = bool(wm is not None and wf is not None and wf <= wm + 5)
    else:
        rules["4_planted"] = "pending"
    rules["5_no_cost"] = bool(f17o and f22 and f17o["median"] >= -0.015 and f22["median"] >= -0.015)
    res["rules"] = rules
    vals = list(rules.values())
    if any(v == "pending" for v in vals):
        verdict = "pending"
    elif str(rules["4_planted"]).startswith("inconclusive"):
        verdict = "no claim (planted check inconclusive: fewer than 200 accepted sites)"
    elif all(v is True for v in vals):
        verdict = "claim survives: a positional orthology filter reduces paralog collapse at 17q21.31 (-p 95 -k 79)"
    elif rules["1_median_gain_ge_0.05"] and rules["2_ci_excludes_0"] and rules["3_spot_median_ge_0.035"] is True \
            and rules["4_planted"] is False:
        verdict = "agrees better with alignment-based truth (not a reduction in collapse)"
    elif all(rules[k] is True for k in list(rules)[:4]) and not rules["5_no_cost"]:
        verdict = "trade-off, no claim"
    else:
        verdict = "claim dropped"
    res["verdict"] = verdict
    if other and f17:
        gap = compare({"graphs": {"r17.hi": other["graphs"].get("r17.mono"), "r17.mono": summary["graphs"]["r17.mono"]}},
                      "r17", "hi", "pathwalk_refill", "f1_sd")
        if gap:
            res["gap_p98k311_minus_p95k79"] = {k: gap[k] for k in ("n", "median", "mean")}
            res["closes_most_of_gap"] = bool(gap["median"] > 0 and f17["median"] >= gap["median"] / 2)
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("summary"); ap.add_argument("out")
    ap.add_argument("--labels", default=os.path.join(HERE, "..", "tier4", "haps_e3_labels.tsv"))
    ap.add_argument("--stats"); ap.add_argument("--other"); ap.add_argument("--spot"); ap.add_argument("--plant")
    a = ap.parse_args(argv)
    load = lambda p: json.load(open(p)) if p and os.path.exists(p) else None  # noqa: E731
    stats = None
    if a.stats and os.path.isdir(a.stats):
        stats = {}
        for reg in sorted(os.listdir(a.stats)):
            d = os.path.join(a.stats, reg)
            stats[reg] = {f[:-5]: json.load(open(os.path.join(d, f))) for f in sorted(os.listdir(d)) if f.endswith(".json")}
            if "offdiag" in stats[reg]:
                stats[reg]["offdiag"].pop("top_offdiag_pairs", None)
    res = analyse(load(a.summary), labels(a.labels), stats, load(a.other), load(a.spot), load(a.plant))
    json.dump(res, open(a.out, "w"), indent=1)
    print(json.dumps({k: res.get(k) for k in ("setting", "rules", "verdict", "mono_in_sd_median")}, indent=1))


if __name__ == "__main__":
    main()
