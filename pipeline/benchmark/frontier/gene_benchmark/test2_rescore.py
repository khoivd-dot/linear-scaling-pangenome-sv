#!/usr/bin/env python3
"""The Test 2 follow-up of docs/frontier/FRONTIER_GENE_ARMS.md: the saved calls scored once more, everywhere and only where
path-walk had compared every panel haplotype. Not registered; the verdict of Test 2 stays.

    test2_rescore.py COVERED.tsv OUT.json --truth DIR --results DIR --ref chr22.fa --sdf DIR --work DIR [--rtg rtg]

Runs realistic.py's vcfeval as Test 2 did. "original" must give the counts saved with the run, or the script stops before
it writes anything. Totals only, nobody is named.
"""
import argparse
import glob
import json
import os
import shutil
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test2_ends as t2  # noqa: E402
from test2_ends import rl  # noqa: E402

COUNTS = ("tp_base", "fn", "tp_call", "fp")


def summary(rows):
    """rows: one {panel: {"sd": counts, "other": counts}} per person."""
    out = {}
    for w in ("sd", "other"):
        gain = [round(r["pathwalk"][w]["f1"] - r["deconstruct"][w]["f1"], 5) for r in rows]
        out[w] = {"path_walk_minus_deconstruct_f1": {
            "median": round(statistics.median(gain), 5), "mean": round(statistics.mean(gain), 5), "lowest": min(gain), "highest": max(gain),
            "bootstrap_ci95_mean": rl.bootstrap_ci(gain), "people": len(gain), "people_above_0": sum(x > 0 for x in gain)}}
        for p in rl.PANELS:
            out[w][p] = {"mean_" + k: round(statistics.mean(r[p][w][k] for r in rows), 4) for k in ("f1", "recall", "precision")}
            out[w][p].update({k: sum(r[p][w][k] for r in rows) for k in COUNTS})
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("covered")
    ap.add_argument("out")
    for x in ("truth", "results", "ref", "sdf", "work"):
        ap.add_argument("--" + x, required=True)
    ap.add_argument("--rtg", default="rtg")
    a = ap.parse_args()
    cov, start, end = t2.read_covered(a.covered)
    everywhere = [("chr22", start, end)]
    for spans in cov.values():
        everywhere = rl.intersect(everywhere, [("chr22", s, e) for s, e in spans])
    people = sorted(os.path.basename(p).split("_")[1] for p in glob.glob(os.path.join(a.results, "calls_*_pathwalk.vcf")))
    res = {"haplotypes": len(cov), "compared_in_every_haplotype": [list(x[1:]) for x in everywhere], "people": len(people)}
    for name in ("original", "restricted"):
        truth, rows = os.path.join(a.work, name, "truth"), []
        shutil.copytree(a.truth, truth, dirs_exist_ok=True)
        for who in people:
            pre, row = os.path.join(truth, "r22"), {}
            for h in "12":
                bed = f"{pre}_{who}_{h}.bed"
                if name == "restricted":
                    rl.write_bed(rl.intersect(rl.read_bed(bed, "chr22"), everywhere), bed)
            for p in rl.PANELS:
                row[p] = rl.vcfeval(argparse.Namespace(
                    calls=os.path.join(a.results, f"calls_{who}_{p}.vcf"), out_json=os.path.join(a.work, name, f"{who}_{p}.json"),
                    sample=who, truth=pre, segdups=os.path.join(truth, "segdups.bed"), chrom="chr22", ref=a.ref, sdf=a.sdf, rtg=a.rtg))
                if "error" in row[p]:
                    sys.exit("vcfeval failed: " + row[p]["error"])
                if name == "original":
                    was = json.load(open(os.path.join(a.results, f"vcfeval_{who}_{p}.json")))
                    if any(row[p][w][k] != was[w][k] for w in ("sd", "other") for k in COUNTS):
                        sys.exit("the original score does not repeat")
            rows.append(row)
        res[name] = summary(rows)
    res["original_counts_repeat_the_saved_ones"] = True
    with open(a.out, "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
