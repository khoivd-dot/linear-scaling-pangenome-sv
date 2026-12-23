#!/usr/bin/env python3
"""How much of Test 2 (docs/frontier/FRONTIER_REALISTIC2.md) lies where path-walk had not compared every panel haplotype?

    test2_ends.py COVERED.tsv OUT.json --panels DIR --truth DIR --results DIR

COVERED.tsv is `pathwalk_call.py --covered` on the second build of the same graph, because Test 2 did not write one and its
graph is gone. A zone is set by how many of the panel's haplotypes were not compared at a position: none, 1-9, 10-29, 30+.
Counts scored records per zone, before any right or wrong is looked at: truth records and calls inside each person's
callable regions, in and outside segmental duplications, beside the totals that rtg vcfeval reported. For the panel it
counts, at the places path-walk did not compare, what each panel says of the haplotype. Totals only, nobody is named.
"""
import argparse
import collections
import glob
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import realistic as rl  # noqa: E402

ZONES = ("none", "1-9", "10-29", "30+")


def zone(n):
    return ZONES[(n > 0) + (n > 9) + (n > 29)]


def read_covered(path):
    """{(sample, hap index): [(start0, end0)]}, first start, last end."""
    got = collections.defaultdict(list)
    for line in open(path):
        _, s, e, sample, hap = line.split()
        got[(sample, int(hap) - 1)].append((int(s), int(e)))
    spans = [x for v in got.values() for x in v]
    return got, min(s for s, _ in spans), max(e for _, e in spans)


def compared(spans, pos0):
    return any(s <= pos0 < e for s, e in spans)


def records(path):
    for line in open(path):
        if not line.startswith("##"):
            yield line.rstrip("\n").split("\t")


def panel(path, covered):
    """What the panel says at (record, haplotype) pairs that path-walk did not compare, and at how many records."""
    n, at = collections.Counter(), 0
    rows = records(path)
    names = next(rows)[9:]
    for f in rows:
        out = [(i, h) for i, s in enumerate(names) for h in (0, 1) if not compared(covered[(s, h)], int(f[1]) - 1)]
        at += bool(out)
        for i, h in out:
            a = f[9 + i].split(":")[0].replace("/", "|").split("|")[h]
            n["missing" if a == "." else "reference" if a == "0" else "change"] += 1
    return {"records_with_an_uncompared_haplotype": at, "uncompared_haplotypes_say": dict(sorted(n.items()))}


def first_last(path, covered, start, end):
    """Haplotypes whose first or last change in this VCF lies outside the span COVERED gives: 0 if both builds agree."""
    seen = {}
    rows = records(path)
    names = next(rows)[9:]
    for f in rows:
        for i, s in enumerate(names):
            for h, a in enumerate(f[9 + i].split(":")[0].replace("/", "|").split("|")):
                if a not in ".0":
                    p = int(f[1]) - 1
                    lo, hi = seen.get((s, h), (p, p))
                    seen[(s, h)] = min(lo, p), max(hi, p)
    out = [max(min(s for s, _ in covered[k]) - lo, hi - max(e for _, e in covered[k]), 0) for k, (lo, hi) in seen.items()]
    return {"haplotypes": len(seen), "with_a_change_over_1000_bp_outside_the_span": sum(x > 1000 for x in out), "largest_bp": max(out)}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("covered")
    ap.add_argument("out")
    for x in ("panels", "truth", "results"):
        ap.add_argument("--" + x, required=True)
    a = ap.parse_args()
    cov, start, end = read_covered(a.covered)
    depth = lambda p: sum(not compared(v, p) for v in cov.values())  # noqa: E731
    cuts = sorted({start, end} | {x for v in cov.values() for se in v for x in se})
    steps = [("chr22", s, e, zone(depth(s))) for s, e in zip(cuts, cuts[1:])]
    sd_all = rl.read_bed(os.path.join(a.truth, "segdups.bed"), "chr22")
    blank = lambda: {w: dict.fromkeys(ZONES, 0) for w in ("sd", "other")}  # noqa: E731
    res = {"haplotypes": len(cov), "region": [start, end], "bp": dict.fromkeys(ZONES, 0), "callable_bp": blank(), "people": 0,
           "truth_records": blank(), "calls": {}, "vcfeval_totals": {}, "sd_share_outside_none": {}}
    for _, s, e, z in steps:
        res["bp"][z] += e - s
    shares = collections.defaultdict(list)
    for path in sorted(glob.glob(os.path.join(a.results, "calls_*_pathwalk.vcf"))):
        who = os.path.basename(path).split("_")[1]
        res["people"] += 1
        pre = os.path.join(a.truth, "r22_" + who)
        ok = rl.intersect(rl.read_bed(pre + "_1.bed", "chr22"), rl.read_bed(pre + "_2.bed", "chr22"))
        sd = rl.intersect(ok, sd_all)
        for c, s, e, z in steps:
            both, dup = (sum(y - x for _, x, y in rl.intersect(iv, [(c, s, e)])) for iv in (ok, sd))
            res["callable_bp"]["sd"][z] += dup
            res["callable_bp"]["other"][z] += both - dup

        def count(positions, into, key):
            mine = collections.Counter()
            for p in positions:
                if start <= p < end and rl.inside("chr22", p, ok):
                    w, z = "sd" if rl.inside("chr22", p, sd) else "other", zone(depth(p))
                    into[w][z] += 1
                    mine[w, z] += 1
            n = sum(mine["sd", z] for z in ZONES)
            shares[key].append(1 - mine["sd", "none"] / n if n else 0)
        truth = rl.diploid_records(rl.read_haploid(pre + "_1.vcf"), rl.read_haploid(pre + "_2.vcf"))
        count((r[0] - 1 for r in truth), res["truth_records"], "truth")
        for p in rl.PANELS:
            rows = records(os.path.join(a.results, f"calls_{who}_{p}.vcf"))
            next(rows)
            count((int(f[1]) - 1 for f in rows), res["calls"].setdefault(p, blank()), p)
            v = json.load(open(os.path.join(a.results, f"vcfeval_{who}_{p}.json")))
            t = res["vcfeval_totals"].setdefault(p, {"sd": collections.Counter(), "other": collections.Counter()})
            for w in ("sd", "other"):
                t[w].update(truth=v[w]["tp_base"] + v[w]["fn"], calls=v[w]["tp_call"] + v[w]["fp"])
    for k, v in shares.items():
        res["sd_share_outside_none"][k] = {"lowest": round(min(v), 4), "highest": round(max(v), 4)}
    res["panel"] = {p: panel(os.path.join(a.panels, p + ".bubbles.vcf"), cov) for p in rl.PANELS}
    res["test2_pathwalk_vcf_against_the_spans"] = first_last(os.path.join(a.panels, "pathwalk.vcf"), cov, start, end)
    with open(a.out, "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
