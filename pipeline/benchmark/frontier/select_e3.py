#!/usr/bin/env python3
"""Frontier E3 panel (docs/frontier/FRONTIER_E3.md): tier4/haps_e3.tsv, the 20 people of tier4/haps_heldout.tsv at
17q21.31 (r17) and 22q11.2 (r22).

r22 rows are copied from haps_heldout.tsv. r17 rows use the minigraph-cactus GRCh38 chain that covers
chr17:45.4-46.6 Mb plus 50 kb on each side (tier2/select_samples.py's best_chain). A person with a haplotype
that has no covering chain is replaced as a whole by the next eligible person of a seeded draw (seed 1, sorted
names, excluding the panel, HG00733 and HG002). On 2026-12-12 every one of the 40 haplotypes had a covering
chain, so there were no replacements.

    select_e3.py CHAINS_DIR INDEX.csv OUT.tsv
CHAINS_DIR holds <assembly>_vs_GRCh38.chain.gz and INDEX.csv is assemblies_release2_v1.0.index.csv, both fetched
as in tier3/scaling_select.sh.
"""
import csv
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tier2"))
from select_samples import best_chain  # noqa: E402

T4 = os.path.join(HERE, "..", "tier4")
R17 = ("chr17", 45_400_000, 46_600_000)
PAD = 50_000
FIELDS = ["region", "sample", "hap", "assembly", "contig", "strand", "url"]


def r17_rows(chains, index, sample):
    rows = [r for r in index.values() if r["sample_id"] == sample]
    out = []
    for r in sorted(rows, key=lambda r: r["haplotype"]):
        f = os.path.join(chains, f"{r['assembly_name']}_vs_GRCh38.chain.gz")
        b = best_chain(f, R17[0], R17[1] - PAD, R17[2] + PAD) if os.path.exists(f) else None
        if not b:
            return None
        url = r["assembly"].replace("s3://human-pangenomics/", "https://s3-us-west-2.amazonaws.com/human-pangenomics/")
        out.append({"region": "r17", "sample": sample, "hap": r["haplotype"], "assembly": r["assembly_name"],
                    "contig": b[1], "strand": b[2], "url": url})
    return out if len(out) == 2 else None


def main(argv=None):
    chains, index_csv, out = (argv or sys.argv[1:])[:3]
    index = {r["assembly_name"]: r for r in csv.DictReader(open(index_csv))}
    held = list(csv.DictReader(open(os.path.join(T4, "haps_heldout.tsv")), delimiter="\t"))
    people = list(dict.fromkeys(r["sample"] for r in held))
    pool = sorted({r["sample_id"] for r in index.values()} - set(people) - {"HG00733", "HG002"})
    draw = random.Random(1).sample(pool, len(pool))
    r22, r17, replaced = [], [], []
    for s in people:
        rows = r17_rows(chains, index, s)
        while rows is None:
            new = draw.pop(0)
            rows = r17_rows(chains, index, new)
            if rows is not None:
                replaced.append((s, new))
                s = new
        r17 += rows
    keep = {r["sample"] for r in r17}
    r22 = [dict(r) for r in held if r["sample"] in keep]
    for old, new in replaced:
        sys.exit(f"FATAL: {old} replaced by {new}; r22 rows for {new} need contig selection on r22 too")
    with open(out, "w") as fh:
        w = csv.DictWriter(fh, FIELDS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in r22 + r17:
            w.writerow({k: r[k] for k in FIELDS})
    print(f"{len(keep)} people, {len(r22)} r22 and {len(r17)} r17 rows, replacements: {replaced or 'none'}")


if __name__ == "__main__":
    main()
