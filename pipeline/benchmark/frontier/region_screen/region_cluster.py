#!/usr/bin/env python3
"""Is one option of vg as good as path-walk? A trial on the three development regions
(docs/frontier/FRONTIER_DUPLICATED_REGIONS_CLUSTER.md, which has the rules).

    region_cluster.py export GRAPH.gfa OUT.vcf CHROM START [--cluster F]
        vg deconstruct -a, with -L F if given, then vcfbub -l 0 -a 10000, and no vcfwave (needs docker)
    region_cluster.py gate OUT.json REGION_DIR...
        Prints the panels that may be genotyped. REGION_DIR/reconstruct.json holds the four exports of one graph, compared with the
        assemblies on the same pieces (arms.py reconstruct), under the letters below.
    region_cluster.py verdict OUT.json TABLE.tsv...
        The F1 of each panel against path-walk --exact, from region_calls.py's tables. Totals only.
"""
import argparse
import csv
import json
import os
import statistics
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, ".."), os.path.join(HERE, "..", "..", "tier3")]
import region_score  # noqa: E402

LETTERS = {"standard": "A", "cluster": "B", "plain": "C", "pathwalk_exact": "D"}
NEW, FIRST = ("cluster", "plain"), "pathwalk_exact"
REGIONS = 3
KEPT_LESS_MOST = 1.0                     # points of all changed pieces that a panel may keep less than path-walk
AS_GOOD, ONE_REGION, WORSE = -0.5, -1.0, -1.0   # points of F1 against path-walk: the mean, any one region, the mean


def gate(dirs):
    if len(dirs) != REGIONS:
        raise SystemExit(f"region_cluster: the rule is for {REGIONS} regions, not {len(dirs)}")
    kept, total = {a: {} for a in LETTERS}, {}
    for d in dirs:
        name = os.path.basename(os.path.normpath(d))
        with open(os.path.join(d, "reconstruct.json")) as fh:
            x = json.load(fh)
        total[name] = x["totals"]["segments_source_differs"]
        for a, letter in LETTERS.items():
            kept[a][name] = x["arms"][letter]["segments"].get("matches_source", 0)
    share = {a: 100 * sum(k.values()) / sum(total.values()) for a, k in kept.items()}
    go = [a for a in NEW if share[a] >= share[FIRST] - KEPT_LESS_MOST and all(kept[a][n] >= kept["standard"][n] for n in total)]
    return {"changed_pieces": total, "kept": kept, "kept_percent": {a: round(v, 2) for a, v in share.items()}, "genotype": go}


def verdict(tables):
    """A failed run counts as F1 0. region_calls.py has made sure that all panels share a person's truth records."""
    cells, mean = defaultdict(lambda: defaultdict(list)), {}
    for path in tables:
        with open(path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if int(r["truth_records"]) >= region_score.MIN_TRUTH:
                    cells[r["region"]][r["arm"]].append(region_score.f1(*(int(r[k]) for k in ("tp_truth", "fn", "tp_call", "fp"))))
    for region, by in cells.items():
        if len({len(v) for v in by.values()}) != 1:
            raise SystemExit(f"region_cluster: {region}: a panel lacks somebody")
        mean[region] = {a: statistics.mean(v) for a, v in by.items()}
    if len(mean) != REGIONS:
        raise SystemExit(f"region_cluster: the rule is for {REGIONS} regions, the tables have {len(mean)}")
    out = {"people": {r: len(next(iter(by.values()))) for r, by in cells.items()}, "f1": {r: {a: round(v, 2) for a, v in x.items()} for r, x in mean.items()}, "against_pathwalk": {}}
    if len({frozenset(x) for x in mean.values()}) != 1:
        raise SystemExit("region_cluster: the regions have different panels")
    for a in sorted(set(next(iter(mean.values()))) - {FIRST}):
        by = {r: x[a] - x[FIRST] for r, x in mean.items()}
        m = statistics.mean(by.values())
        out["against_pathwalk"][a] = {"mean": round(m, 3), "by_region": {r: round(v, 3) for r, v in by.items()}}
        if a in NEW:
            out["against_pathwalk"][a]["answer"] = ("as good here" if m >= AS_GOOD and min(by.values()) >= ONE_REGION else
                                                    "worse here" if m <= WORSE else "open")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("export")
    for x in ("gfa", "out", "chrom", "start"):
        p.add_argument(x)
    p.add_argument("--cluster", type=float)
    for cmd in ("gate", "verdict"):
        p = sub.add_parser(cmd); p.add_argument("out"); p.add_argument("inputs", nargs="+")
    a = ap.parse_args(argv)
    if a.cmd == "export":
        import score_vs_truth
        score_vs_truth.graph_vcf(a.gfa, a.out, a.chrom, int(a.start), None, "-l 0 -a 10000", options=f"-L {a.cluster:g}" if a.cluster else "", wave=False)
        return
    got = gate(a.inputs) if a.cmd == "gate" else verdict(a.inputs)
    with open(a.out, "w") as fh:
        json.dump(got, fh, indent=1)
    print(" ".join(got["genotype"]) if a.cmd == "gate" else json.dumps(got["against_pathwalk"]))


if __name__ == "__main__":
    main()
