#!/usr/bin/env python3
"""Frontier E3 arm C, post hoc: path-walk on the stitched windows0 graphs against arm M and vg deconstruct.

    e3c_compare.py OUT.json TIER4_SUMMARY.json:E3C_SUMMARY.json [...]
Each pair is one tier4-e3 run summary (docs/results/tier4_runs/) and the tier4-e3c re-call of its builds
(docs/results/frontier_runs/frontier_e3c_pathwalk_*.json). Paired per-haplotype in-SD F1 differences with the
E3 statistics (median, people bootstrap); outside the pre-registered rules (FRONTIER_E3.md, Deviations 1).
"""
import json
import os
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "tier4"))
from e3_analyse import compare, per_hap  # noqa: E402
from summarize import truth  # noqa: E402


def one(t4_path, e3c_path):
    s = json.load(open(t4_path))
    e = json.load(open(e3c_path))
    out = {"tier4": os.path.basename(t4_path), "e3c": os.path.basename(e3c_path), "regions": {}}
    for g, v in sorted(e["graphs"].items()):
        region = g.split(".")[0]
        tmp = os.path.join("/tmp", "e3c_raw.json")
        json.dump(v["truth_pathwalk_refill"], open(tmp, "w"))
        s["graphs"][g]["truth_pathwalk_refill"] = truth(tmp)
        c = per_hap(s, g, "pathwalk_refill", "f1_sd")
        pooled = {k: s["graphs"][x][y]["all"]["sd"]["f1"] for k, x, y in (
            ("C_pathwalk", g, "truth_pathwalk_refill"), ("C_deconstruct_a10k", g, "truth_a10k"),
            ("M_pathwalk", f"{region}.mono", "truth_pathwalk_refill"), ("M_deconstruct_a10k", f"{region}.mono", "truth_a10k"))}
        r = {"pooled_sd_f1": pooled, "C_pathwalk_median_sd_f1": round(statistics.median(c.values()), 4),
             "C_pathwalk_haps_below_0.8": sum(x < 0.8 for x in c.values()),
             "C_minus_M_pathwalk": compare(s, region, "windows0", "pathwalk_refill", "f1_sd"),
             "C_pathwalk_minus_C_deconstruct": None}
        d = {h: round(c[h] - x, 4) for h, x in per_hap(s, g, "deconstruct_a10k", "f1_sd").items() if h in c}
        r["C_pathwalk_minus_C_deconstruct"] = {"n": len(d), "median": round(statistics.median(d.values()), 4)}
        for k in ("C_minus_M_pathwalk",):
            r[k] = {kk: vv for kk, vv in r[k].items() if kk != "per_hap"}
        out["regions"][region] = r
    return out


def main(argv=None):
    a = argv if argv is not None else sys.argv[1:]
    res = {"note": "post hoc, outside the E3 rules (FRONTIER_E3.md Deviations 1)",
           "runs": [one(*p.split(":")) for p in a[1:]]}
    json.dump(res, open(a[0], "w"), indent=1)
    for r in res["runs"]:
        for reg, v in r["regions"].items():
            print(r["e3c"], reg, v["pooled_sd_f1"], "median C-M", v["C_minus_M_pathwalk"]["median"],
                  v["C_minus_M_pathwalk"]["ci95_median"], "pw-vg on C", v["C_pathwalk_minus_C_deconstruct"]["median"])


if __name__ == "__main__":
    main()
