#!/usr/bin/env python3
"""Frontier E3: label each 17q21.31 haplotype of tier4/haps_e3.tsv H1 or H2 (docs/frontier/FRONTIER_E3.md, Panel).

GRCh38 carries H1 at 17q21.31. In the minigraph-cactus chain of an assembly against GRCh38
(<assembly>_vs_GRCh38.chain.gz; the assembly is the chain's target, GRCh38 its query), an H2 haplotype has
MAPT inverted relative to the flanks: the GRCh38 bases of MAPT are aligned by a chain on the opposite strand
to the chain that covers the whole region (the one haps_e3.tsv records). The label is H2 when opposite-strand
chains align more of MAPT (GRCh38 chr17:45,894,527-46,028,334) than same-strand ones, H1 when the reverse,
and "unclear" when fewer than half of MAPT's bases are aligned at all.

    e3_labels.py CHAINS_DIR OUT.tsv
"""
import collections
import csv
import gzip
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
MAPT = ("chr17", 45_894_527, 46_028_334)


def mapt_strand_bp(path, contig, chrom=MAPT[0], start=MAPT[1], end=MAPT[2]):
    """{GRCh38 strand in the chain: aligned GRCh38 bp inside [start, end)} over chains on this contig."""
    out = collections.Counter()
    use = False
    with gzip.open(path, "rt") as fh:
        for line in fh:
            p = line.split()
            if not p:
                continue
            if p[0] == "chain":
                use = p[2] == contig and p[7] == chrom
                if use:
                    strand, qsize, q = p[9], int(p[8]), int(p[10])
                continue
            if not use:
                continue
            size = int(p[0])
            a, b = (q, q + size) if strand == "+" else (qsize - q - size, qsize - q)
            out[strand] += max(0, min(b, end) - max(a, start))
            q += size + (int(p[2]) if len(p) == 3 else 0)
    return out


def label(counts, region_strand, length=MAPT[2] - MAPT[1]):
    same = counts.get(region_strand, 0)
    opp = sum(v for k, v in counts.items() if k != region_strand)
    if same + opp < length / 2:
        return "unclear"
    return "H2" if opp > same else "H1"


def main(argv=None):
    chains, out = (argv or sys.argv[1:])[:2]
    rows = [r for r in csv.DictReader(open(os.path.join(HERE, "..", "tier4", "haps_e3.tsv")), delimiter="\t")
            if r["region"] == "r17"]
    with open(out, "w") as fh:
        fh.write("prefix\tassembly\tcontig\tmapt_same_strand_bp\tmapt_opposite_strand_bp\tlabel\n")
        for r in rows:
            c = mapt_strand_bp(os.path.join(chains, f"{r['assembly']}_vs_GRCh38.chain.gz"), r["contig"])
            same = c.get(r["strand"], 0)
            opp = sum(v for k, v in c.items() if k != r["strand"])
            fh.write(f"{r['sample']}#{r['hap']}\t{r['assembly']}\t{r['contig']}\t{same}\t{opp}\t{label(c, r['strand'])}\n")


if __name__ == "__main__":
    main()
