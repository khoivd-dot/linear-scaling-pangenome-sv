#!/usr/bin/env python3
"""Frontier E3 go/no-go (docs/frontier/FRONTIER_E3.md section 4): how much of a wfmash all-vs-all alignment PAF joins
sequence from different GRCh38 positions ("off-diagonal")?

Each haplotype record's position is projected to GRCh38 through its own minimap2 alignment to the GRCh38
slice (pipeline/prepare/project_chunks.chained_alignment: one colinear chain, gaps become D + I). A position
inside an aligned block maps to its GRCh38 offset; a position in an insertion of at most --max-gap bp maps to
the insertion's reference point; anything else (long insertions, outside the chain) has no projection.
GRCh38 records (name starting with --ref-prefix) use their own offset. For each alignment record, the
query midpoint and the target base aligned to it (from the record's CIGAR) are projected; the record is off-diagonal at D when both project
and their GRCh38 offsets differ by more than D, and "unprojected" when either does not.

    e3_offdiag.py ALN.paf PROJ_DIR OUT.json [--d 25000 100000 400000] [--max-gap 1000] [--ref-prefix GRCh38#]
PROJ_DIR holds one minimap2 PAF (with cg:Z) per haplotype record, named <record name with '#' and ':' as '_'>.paf.
Aligned bp of a record = its query span (qe - qs). The go/no-go rule uses D = 100 kb: off-diagonal bp under 1%
of all aligned bp means a positional filter cannot change the graph.
"""
import argparse
import bisect
import collections
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", ".."))
from pipeline.prepare.project_chunks import CIGAR, chained_alignment  # noqa: E402


def proj_name(name):
    return re.sub(r"[#:]", "_", name) + ".paf"


def hap_to_ref(aln, max_gap=1000):
    """f(q) -> GRCh38 offset or None, q in the haplotype record's forward coordinates."""
    rev = aln["strand"] == "-"
    q = aln["qs"] if not rev else aln["qlen"] - aln["qe"]   # walk in the reference-oriented frame
    t = aln["ts"]
    blocks = []   # (q_start, t_start, length) aligned runs; insertions are gaps in q between runs
    ins = []      # (q_start, q_end, t) insertions
    for n, op in CIGAR.findall(aln["cigar"]):
        n = int(n)
        if op in "M=X":
            if blocks and blocks[-1][0] + blocks[-1][2] == q and blocks[-1][1] + blocks[-1][2] == t:
                b = blocks[-1]
                blocks[-1] = (b[0], b[1], b[2] + n)
            else:
                blocks.append((q, t, n))
            q, t = q + n, t + n
        elif op in "DN":
            t += n
        elif op == "I":
            ins.append((q, q + n, t))
            q += n
    starts = [b[0] for b in blocks]
    qlen = aln["qlen"]

    def f(pos):
        p = qlen - 1 - pos if rev else pos
        i = bisect.bisect_right(starts, p) - 1
        if i >= 0 and p < blocks[i][0] + blocks[i][2]:
            return blocks[i][1] + (p - blocks[i][0])
        for a, b, tt in ins:
            if a <= p < b:
                return tt if b - a <= max_gap else None
        return None
    return f


def read_paf(path):
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 12:
                cg = next((x[5:] for x in p[12:] if x.startswith("cg:Z:")), None)
                yield {"q": p[0], "qs": int(p[2]), "qe": int(p[3]), "t": p[5], "ts": int(p[7]), "te": int(p[8]),
                       "matches": int(p[9]), "strand": p[4], "cg": cg}


def aligned_pair(r):
    """The query midpoint and the target base aligned to it, read from the record's CIGAR (seqwish's convention:
    target forward from ts; query forward from qs on '+', backward from qe on '-'). Without a CIGAR, both
    interval midpoints. Midpoints of the two intervals are not aligned to each other when the record carries a
    net insertion or deletion (an H2 slice is ~1.8 Mb against ~1.2 Mb for H1), hence the CIGAR walk."""
    half = (r["qe"] - r["qs"]) // 2
    qpos = r["qs"] + half if r.get("strand", "+") == "+" else r["qe"] - 1 - half
    if not r.get("cg"):
        return qpos, (r["ts"] + r["te"]) // 2
    q = t = 0
    for n, op in CIGAR.findall(r["cg"]):
        n = int(n)
        if op in "=XM":
            if q + n > half:
                return qpos, r["ts"] + t + (half - q)
            q += n; t += n
        elif op == "I":
            if q + n > half:
                return qpos, r["ts"] + t
            q += n
        elif op == "D":
            t += n
    return qpos, r["ts"] + t


class Projections:
    """name -> f(pos) -> GRCh38 offset or None; GRCh38 records map to themselves."""

    def __init__(self, proj_dir, max_gap=1000, ref_prefix="GRCh38#"):
        self.dir, self.max_gap, self.ref_prefix = proj_dir, max_gap, ref_prefix
        self.f, self.missing = {}, set()

    def __call__(self, name):
        if name.startswith(self.ref_prefix):
            return lambda pos: pos
        if name not in self.f:
            path = os.path.join(self.dir, proj_name(name))
            try:
                if not os.path.exists(path):
                    raise SystemExit
                self.f[name] = hap_to_ref(chained_alignment(path), self.max_gap)
            except SystemExit:   # no file, or no primary MAPQ >= 20 alignment: every position unprojected
                self.missing.add(name)
                self.f[name] = lambda pos: None
        return self.f[name]

    def ends(self, r):
        """GRCh38 offsets of a record's query midpoint and of the target base aligned to it (None where not projected)."""
        qpos, tpos = aligned_pair(r)
        return self(r["q"])(qpos), self(r["t"])(tpos)


def prefix(name):
    return "#".join(name.split("#")[:2])


def count(aln_paf, proj_dir, ds=(25_000, 100_000, 400_000), max_gap=1000, ref_prefix="GRCh38#"):
    P = Projections(proj_dir, max_gap, ref_prefix)
    missing = P.missing
    per_hap = collections.defaultdict(collections.Counter)
    tot = collections.Counter()
    pairs = collections.defaultdict(collections.Counter)
    for r in read_paf(aln_paf):
        bp = r["qe"] - r["qs"]
        kind = "hap-ref" if r["q"].startswith(ref_prefix) or r["t"].startswith(ref_prefix) else "hap-hap"
        a, b = P.ends(r)
        for side in (r["q"], r["t"]):
            per_hap[prefix(side)]["aligned_bp"] += bp
        keys = ["all", kind]
        tot["records"] += 1
        for k in keys:
            tot[f"bp_{k}"] += bp
        if a is None or b is None:
            for k in keys:
                tot[f"unprojected_bp_{k}"] += bp
            continue
        if abs(a - b) > 100_000:
            for side in (r["q"], r["t"]):
                per_hap[prefix(side)]["offdiag_bp_d100000"] += bp
        for d in ds:
            if abs(a - b) > d:
                for k in keys:
                    tot[f"offdiag_bp_{k}_d{d}"] += bp
                tot[f"offdiag_records_d{d}"] += 1
                pairs[f"{r['q']}\t{r['t']}"][d] += bp
    out = {"aln_paf": os.path.basename(aln_paf), "max_gap": max_gap, "ds": list(ds), "records": tot["records"],
           "missing_projection": sorted(missing)}
    for k in ("all", "hap-hap", "hap-ref"):
        b = tot[f"bp_{k}"]
        out[k] = {"aligned_bp": b, "unprojected_bp": tot[f"unprojected_bp_{k}"],
                  "unprojected_share": round(tot[f"unprojected_bp_{k}"] / b, 6) if b else None}
        for d in ds:
            o = tot[f"offdiag_bp_{k}_d{d}"]
            out[k][f"offdiag_bp_d{d}"] = o
            out[k][f"offdiag_share_d{d}"] = round(o / b, 6) if b else None
    for d in ds:
        out[f"offdiag_records_d{d}"] = tot[f"offdiag_records_d{d}"]
    top = sorted(pairs.items(), key=lambda kv: -kv[1][100_000] if 100_000 in ds else -max(kv[1].values()))[:20]
    out["top_offdiag_pairs"] = [{"pair": k.replace("\t", " / "), **{f"d{d}": v[d] for d in ds}} for k, v in top]
    out["per_haplotype"] = {h: {"aligned_bp": c["aligned_bp"], "offdiag_bp_d100000": c["offdiag_bp_d100000"],
                                "offdiag_share_d100000": round(c["offdiag_bp_d100000"] / c["aligned_bp"], 6)}
                            for h, c in sorted(per_hap.items()) if c["aligned_bp"]}
    share = out["all"].get("offdiag_share_d100000")
    if share is not None:
        out["go_no_go"] = {"rule": "off-diagonal bp at D = 100 kb under 1% of aligned bp -> redesign",
                           "share": share, "verdict": "go" if share >= 0.01 else "no-go (redesign)"}
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("paf"); ap.add_argument("proj_dir"); ap.add_argument("out")
    ap.add_argument("--d", type=int, nargs="+", default=[25_000, 100_000, 400_000])
    ap.add_argument("--max-gap", type=int, default=1000)
    ap.add_argument("--ref-prefix", default="GRCh38#")
    a = ap.parse_args(argv)
    res = count(a.paf, a.proj_dir, tuple(a.d), a.max_gap, a.ref_prefix)
    json.dump(res, open(a.out, "w"), indent=1)
    print(json.dumps({k: res[k] for k in ("records", "all", "go_no_go") if k in res}, indent=1))


if __name__ == "__main__":
    main()
