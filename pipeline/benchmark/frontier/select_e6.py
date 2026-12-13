#!/usr/bin/env python3
"""Frontier E6 panel (docs/frontier/FRONTIER_E6.md): tier4/haps_e6.tsv, 100 haplotypes (50 people) at 17q21.31.

The first 40 rows are the r17 rows of tier4/haps_e3.tsv (E3's 20 people, which have assembly truth). The other 30
people come from the same seeded draw as select_e3.py (seed 1, sorted release 2 sample names, without E3's people,
HG00733 and HG002), keeping each person whose two haplotypes both have one minigraph-cactus GRCh38 chain covering
chr17:45.4-46.6 Mb plus 50 kb on each side (select_e3.r17_rows). A person without one is skipped.

    select_e6.py CHAINS_DIR INDEX.csv OUT.tsv
CHAINS_DIR and INDEX.csv as in select_e3.py.
"""
import csv
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from select_e3 import FIELDS, T4, r17_rows  # noqa: E402

N_PEOPLE = 50


def main(argv=None):
    chains, index_csv, out = (argv or sys.argv[1:])[:3]
    index = {r["assembly_name"]: r for r in csv.DictReader(open(index_csv))}
    e3 = [r for r in csv.DictReader(open(os.path.join(T4, "haps_e3.tsv")), delimiter="\t") if r["region"] == "r17"]
    people = list(dict.fromkeys(r["sample"] for r in e3))
    pool = sorted({r["sample_id"] for r in index.values()} - set(people) - {"HG00733", "HG002"})
    draw = random.Random(1).sample(pool, len(pool))
    rows, skipped = list(e3), []
    while len(people) < N_PEOPLE:
        if not draw:
            sys.exit(f"FATAL: only {len(people)} eligible people")
        s = draw.pop(0)
        got = r17_rows(chains, index, s)
        if got is None:
            skipped.append(s)
            continue
        people.append(s)
        rows += got
    with open(out, "w") as fh:
        w = csv.DictWriter(fh, FIELDS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: r[k] for k in FIELDS})
    print(f"{len(people)} people, {len(rows)} r17 rows; skipped (no covering chain): {' '.join(skipped) or 'none'}")


if __name__ == "__main__":
    main()
