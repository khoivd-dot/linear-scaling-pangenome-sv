#!/usr/bin/env python3
"""Is one option of vg as good as path-walk? A trial on the three development regions
(docs/frontier/FRONTIER_DUPLICATED_REGIONS_CLUSTER.md, which has the rules).

    region_cluster.py export GRAPH.gfa OUT.vcf CHROM START [--cluster F]
        vg deconstruct -a, with -L F if given, then vcfbub -l 0 -a 10000, and no vcfwave (needs docker)
    region_cluster.py gate OUT.json REGION_DIR...
        Prints the panels that may be genotyped. REGION_DIR/reconstruct.json holds the four exports of one graph, compared with the
        assemblies on the same pieces (arms.py reconstruct), under the letters below.
    region_cluster.py verdict OUT.json --old TABLE.tsv... [--cluster TABLE.tsv...] [--plain TABLE.tsv...]
        The F1 of each new panel against path-walk --exact, from region_calls.py's tables: one scoring run without a new panel, and one
        more for each new panel, because a panel can take truth records out of the score of all. Totals only.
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


def counts(tables):
    """{region: {arm: {person: (tp_truth, fn, tp_call, fp)}}}. A failed run has found nothing, so its F1 is 0."""
    out = defaultdict(lambda: defaultdict(dict))
    for path in tables:
        with open(path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["person"] in out[r["region"]][r["arm"]]:
                    raise SystemExit(f"region_cluster: {r['region']}: a person is there twice")
                out[r["region"]][r["arm"]][r["person"]] = tuple(int(r[k]) for k in ("tp_truth", "fn", "tp_call", "fp"))
    if len(out) != REGIONS:
        raise SystemExit(f"region_cluster: the rule is for {REGIONS} regions, the tables have {len(out)}")
    return out


def against(mine, his):
    """The mean F1 of one panel minus the mean of another, both {region: {person: counts}}, and rule 2's answer."""
    by = {r: statistics.mean(region_score.f1(*mine[r][p]) - region_score.f1(*his[r][p]) for p in mine[r]) for r in mine}
    m = statistics.mean(by.values())
    return {"mean": round(m, 3), "by_region": {r: round(v, 3) for r, v in by.items()},
            "answer": "as good here" if m >= AS_GOOD and min(by.values()) >= ONE_REGION else "worse here" if m <= WORSE else "open"}


def verdict(runs):
    """runs: {"old": tables of the scoring run without a new panel, "cluster": tables of the run with that panel as well, ...}."""
    old = counts(runs.pop("old"))
    who = {r: [p for p, c in x[FIRST].items() if c[0] + c[1] >= region_score.MIN_TRUTH] for r, x in old.items()}

    def pick(table, arm):
        return {r: {p: table[r][arm][p] for p in who[r]} for r in old}
    base = pick(old, FIRST)
    out = {"people": {r: len(p) for r, p in who.items()}, "new": {},
           "f1": {a: {r: round(statistics.mean(region_score.f1(*c) for c in x.values()), 2) for r, x in pick(old, a).items()}
                  for a in next(iter(old.values()))}}
    for a, tables in runs.items():
        new = counts(tables)
        mine, his = pick(new, a), pick(new, FIRST)
        less = {r: {p: sum(base[r][p][:2]) - sum(mine[r][p][:2]) for p in who[r]} for r in old}   # below 0: more could be judged with this panel
        gone = {r: {p: max(0, n) for p, n in x.items()} for r, x in less.items()}
        first = against(mine, his)
        # the changes that nobody was scored on because of this panel: it has missed them all, and path-walk gets what it had there
        strict = against({r: {p: (t, fn + gone[r][p], c, fp) for p, (t, fn, c, fp) in x.items()} for r, x in mine.items()}, base)
        good = first["answer"] == "as good here"
        out["new"][a] = {"answer": "open" if good and strict["answer"] != first["answer"] else first["answer"], "against_pathwalk": first,
                         "with_records_gone_as_missed": strict, "truth_records": {r: sum(sum(c[:2]) for c in x.values()) for r, x in base.items()},
                         "truth_records_gone": {r: sum(x.values()) for r, x in gone.items()},
                         "truth_records_gained": {r: sum(max(0, -n) for n in x.values()) for r, x in less.items()}}
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("export")
    for x in ("gfa", "out", "chrom", "start"):
        p.add_argument(x)
    p.add_argument("--cluster", type=float)
    p = sub.add_parser("gate"); p.add_argument("out"); p.add_argument("inputs", nargs="+")
    p = sub.add_parser("verdict"); p.add_argument("out"); p.add_argument("--old", nargs="+", required=True)
    for x in NEW:
        p.add_argument("--" + x, nargs="+")
    a = ap.parse_args(argv)
    if a.cmd == "export":
        import score_vs_truth
        score_vs_truth.graph_vcf(a.gfa, a.out, a.chrom, int(a.start), None, "-l 0 -a 10000", options=f"-L {a.cluster:g}" if a.cluster else "", wave=False)
        return
    got = gate(a.inputs) if a.cmd == "gate" else verdict({x: getattr(a, x) for x in ("old", *NEW) if getattr(a, x)})
    with open(a.out, "w") as fh:
        json.dump(got, fh, indent=1)
    print(" ".join(got["genotype"]) if a.cmd == "gate" else json.dumps(got["new"]))


if __name__ == "__main__":
    main()
