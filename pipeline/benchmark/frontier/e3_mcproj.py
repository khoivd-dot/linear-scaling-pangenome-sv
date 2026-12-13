#!/usr/bin/env python3
"""Frontier E3 QC gate (docs/frontier/FRONTIER_E3.md section 4): an independent projection to check arm F's drops.

Arm F decides "off-diagonal" from each haplotype's minimap2 asm5 chain to the GRCh38 slice. This projects the
same positions through a different alignment, HPRC release 2's minigraph-cactus chains of each assembly against
GRCh38 (<assembly>_vs_GRCh38.chain.gz; the assembly contig is the chain's target, GRCh38 its query), using every
chain on the contig, either strand. A position covered by blocks of more than one chain, or by none, has no
projection. Then, for the records F dropped and for those it kept, it counts the bp whose two ends also land more
than D apart under the minigraph-cactus projection.

    e3_mcproj.py ALN.paf F.json CHAINS_DIR HAPS_TSV REGION OUT.json [--d 100000]
ALN.paf is the unfiltered PAF (M.paf), F.json the stats of the positional arm built from it (its D is reused),
HAPS_TSV tier4/haps_e3.tsv (assembly of each SAMPLE#HAP), REGION r17 or r22.
Gate: of F's dropped bp with both ends projected here, at least 90% must also be off-diagonal here.
"""
import argparse
import bisect
import csv
import gzip
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "tier4"))
from e3_offdiag import Projections, aligned_pair, read_paf  # noqa: E402
from sets import REGIONS  # noqa: E402

GATE = 0.90
NAME = re.compile(r"^([^#]+#[^#]+)#(.+?)(_rc)?:(\d+)-(\d+)$")


def chain_blocks(path, contig, chrom):
    """Contig length and [(contig_start, contig_end, chain_id, grch38_start, step)] for every block of every
    chain on this contig."""
    out, cid, use, tsize = [], 0, False, None
    with gzip.open(path, "rt") as fh:
        for line in fh:
            p = line.split()
            if not p:
                continue
            if p[0] == "chain":
                cid += 1
                use = p[2] == contig and p[7] == chrom and p[4] == "+"
                if use:
                    t, q, qsize, qstrand, tsize = int(p[5]), int(p[10]), int(p[8]), p[9], int(p[3])
                continue
            if not use:
                continue
            size = int(p[0])
            g0, step = (q, 1) if qstrand == "+" else (qsize - 1 - q, -1)
            out.append((t, t + size, cid, g0, step))
            if len(p) == 3:
                t += size + int(p[1]); q += size + int(p[2])
    out.sort()
    return tsize, out


class McProjection:
    """record name -> f(slice position) -> GRCh38 offset from the region start, or None."""

    def __init__(self, chains_dir, haps_tsv, region):
        self.chrom, self.start, _ = REGIONS[region]
        self.asm = {f"{r['sample']}#{r['hap']}": r["assembly"] for r in csv.DictReader(open(haps_tsv), delimiter="\t")
                    if r["region"] == region}
        self.dir, self.f, self.missing = chains_dir, {}, set()

    def __call__(self, name):
        if name.startswith("GRCh38#"):
            return lambda pos: pos
        if name not in self.f:
            self.f[name] = self._load(name)
        return self.f[name]

    def _load(self, name):
        m = NAME.match(name)
        path = m and os.path.join(self.dir, f"{self.asm.get(m.group(1), '')}_vs_GRCh38.chain.gz")
        if not m or not os.path.exists(path):
            self.missing.add(name)
            return lambda pos: None
        contig, rc, s, e = m.group(2), bool(m.group(3)), int(m.group(4)), int(m.group(5))
        tsize, blocks = chain_blocks(path, contig, self.chrom)
        starts = [b[0] for b in blocks]
        width = max((b[1] - b[0] for b in blocks), default=0)

        def f(pos):
            # tier4/chunk_fasta.py: an _rc record is s..e of the reverse-complemented contig
            c = tsize - 1 - (s + pos) if rc else s + pos
            hits = set()
            i = bisect.bisect_right(starts, c) - 1
            while i >= 0 and blocks[i][0] > c - width - 1:   # every block that could contain c
                b0, b1, cid, g0, step = blocks[i]
                if b0 <= c < b1:
                    hits.add((cid, g0 + step * (c - b0)))
                i -= 1
            if len({h[0] for h in hits}) != 1:
                return None
            return next(iter(hits))[1] - self.start
        return f


def check(aln, f_json, chains_dir, haps_tsv, region, d=None):
    fs = json.load(open(f_json))
    d = d or fs["d"]
    P = Projections(os.path.join(os.path.dirname(os.path.abspath(f_json)), "proj"), fs.get("max_gap", 1000))
    M = McProjection(chains_dir, haps_tsv, region)
    c = {k: 0 for k in ("dropped_bp", "dropped_mc_projected_bp", "dropped_mc_offdiag_bp",
                        "kept_bp", "kept_mc_projected_bp", "kept_mc_offdiag_bp")}
    for r in read_paf(aln):
        bp = r["qe"] - r["qs"]
        a, b = P.ends(r)
        side = "dropped" if a is not None and b is not None and abs(a - b) > d else "kept"
        qpos, tpos = aligned_pair(r)
        x, y = M(r["q"])(qpos), M(r["t"])(tpos)
        c[f"{side}_bp"] += bp
        if x is not None and y is not None:
            c[f"{side}_mc_projected_bp"] += bp
            c[f"{side}_mc_offdiag_bp"] += bp * (abs(x - y) > d)
    agree = c["dropped_mc_offdiag_bp"] / c["dropped_mc_projected_bp"] if c["dropped_mc_projected_bp"] else None
    return {"region": region, "d": d, **c, "missing_chain": sorted(M.missing),
            "dropped_agree_share": round(agree, 4) if agree is not None else None,
            "kept_mc_offdiag_share": round(c["kept_mc_offdiag_bp"] / c["kept_mc_projected_bp"], 4)
            if c["kept_mc_projected_bp"] else None,
            "qc_gate": {"rule": f"of F's dropped bp projected by minigraph-cactus chains, >= {GATE} also off-diagonal",
                        "pass": agree is not None and agree >= GATE}}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for x in ("aln", "f_json", "chains", "haps", "region", "out"):
        ap.add_argument(x)
    ap.add_argument("--d", type=int)
    a = ap.parse_args(argv)
    res = check(a.aln, a.f_json, a.chains, a.haps, a.region, a.d)
    json.dump(res, open(a.out, "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != "missing_chain"}, indent=1))


if __name__ == "__main__":
    main()
