#!/usr/bin/env python3
"""Frontier E3 arms F and R (docs/FRONTIER_E3.md section 3): filter a wfmash alignment PAF before seqwish.

    e3_paf_filter.py positional ALN.paf PROJ_DIR OUT.paf STATS.json [--d 100000] [--max-gap 1000]
        Arm F. Drop a record when the GRCh38 offsets of its query and target midpoints (e3_offdiag.Projections:
        each haplotype through its own minimap2 chain to the GRCh38 slice) differ by more than D. A record with
        either midpoint unprojected is kept. STATS has kept and dropped bp, unprojected bp kept, and the QC gate:
        per sequence pair, the share of within-D bp kept (must be >= 0.95).
    e3_paf_filter.py reciprocal ALN.paf OUT.paf STATS.json
        Arm R. Within each ordered pair of sequences (query, target), drop a record when another record of that
        pair with more matching bases (PAF column 10) overlaps at least 50% of its query interval or at least
        50% of its target interval. Equal matches drop neither.

Output records are the input lines, unchanged and in input order. pggb -a takes the result.
"""
import argparse
import collections
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from e3_offdiag import Projections  # noqa: E402


def records(path):
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 12:
                yield line, {"q": p[0], "qs": int(p[2]), "qe": int(p[3]), "t": p[5], "ts": int(p[7]),
                             "te": int(p[8]), "matches": int(p[9])}


def positional(aln, proj_dir, out, stats, d=100_000, max_gap=1000):
    P = Projections(proj_dir, max_gap)
    tot = collections.Counter()
    pair_within = collections.defaultdict(lambda: [0, 0])   # (pair) -> [within-D bp, within-D bp kept]
    with open(out, "w") as fo:
        for line, r in records(aln):
            bp = r["qe"] - r["qs"]
            a, b = P.ends(r)
            tot["in_bp"] += bp
            tot["in_records"] += 1
            if a is None or b is None:
                tot["unprojected_kept_bp"] += bp
                keep = True
            else:
                keep = abs(a - b) <= d
                if keep:
                    w = pair_within[f"{r['q']}\t{r['t']}"]
                    w[0] += bp
                    w[1] += bp
            if keep:
                fo.write(line)
                tot["kept_bp"] += bp
                tot["kept_records"] += 1
            else:
                tot["dropped_bp"] += bp
                tot["dropped_records"] += 1
    worst = min((k / w for w, k in pair_within.values() if w), default=1.0)
    res = {"arm": "F", "d": d, "max_gap": max_gap, **tot, "missing_projection": sorted(P.missing),
           "qc_gate": {"rule": "per sequence pair, share of within-D aligned bp kept >= 0.95",
                       "worst_pair_share": round(worst, 6), "pass": worst >= 0.95}}
    json.dump(res, open(stats, "w"), indent=1)
    return res


def overlap(a0, a1, b0, b1):
    return max(0, min(a1, b1) - max(a0, b0))


def reciprocal(aln, out, stats):
    recs = list(records(aln))
    by_pair = collections.defaultdict(list)
    for i, (_, r) in enumerate(recs):
        by_pair[(r["q"], r["t"])].append(i)
    drop = set()
    for idx in by_pair.values():
        for i in idx:
            r = recs[i][1]
            ql, tl = r["qe"] - r["qs"], r["te"] - r["ts"]
            for j in idx:
                s = recs[j][1]
                if j == i or s["matches"] <= r["matches"]:
                    continue
                if (ql and overlap(r["qs"], r["qe"], s["qs"], s["qe"]) >= 0.5 * ql) or \
                   (tl and overlap(r["ts"], r["te"], s["ts"], s["te"]) >= 0.5 * tl):
                    drop.add(i)
                    break
    tot = collections.Counter()
    with open(out, "w") as fo:
        for i, (line, r) in enumerate(recs):
            bp = r["qe"] - r["qs"]
            tot["in_bp"] += bp
            tot["in_records"] += 1
            if i in drop:
                tot["dropped_bp"] += bp
                tot["dropped_records"] += 1
            else:
                fo.write(line)
                tot["kept_bp"] += bp
                tot["kept_records"] += 1
    res = {"arm": "R", **tot}
    json.dump(res, open(stats, "w"), indent=1)
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("positional")
    p.add_argument("aln"); p.add_argument("proj_dir"); p.add_argument("out"); p.add_argument("stats")
    p.add_argument("--d", type=int, default=100_000); p.add_argument("--max-gap", type=int, default=1000)
    r = sub.add_parser("reciprocal")
    r.add_argument("aln"); r.add_argument("out"); r.add_argument("stats")
    a = ap.parse_args(argv)
    res = positional(a.aln, a.proj_dir, a.out, a.stats, a.d, a.max_gap) if a.cmd == "positional" \
        else reciprocal(a.aln, a.out, a.stats)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
