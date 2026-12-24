#!/usr/bin/env python3
"""B02 of the gene benchmark: which short words inside SMN1 or SMN2 tell the two genes apart.

Input: the per-copy differences of variant_count.py (variants.tsv, private) and the GRCh38 gene windows of
person_reference.py. Each named copy is rebuilt from GRCh38 and its differences. Prints counts only.
A stretch that variant_count.py could not read is GRCh38 here, which can only make the genes look more different.
"""
import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

SHARES, OTHERS = (0.9, 0.8), (0, 0.05, 0.2)      # least share of one gene's copies, most of the other's


def rebuild(start, ref, diffs):
    """The sequence of one copy. diffs: [(position, ref bases, new bases)]"""
    out, at = [], 0
    for pos, old, new in sorted(diffs, key=lambda d: d[0]):
        i = pos - start
        old = old[:len(ref) - i]        # a deletion can run past the end of the gene
        if i < at or ref[i:i + len(old)] != old:
            raise ValueError("a difference does not fit the GRCh38 window")
        out += [ref[at:i], new]
        at = i + len(old)
    return "".join(out) + ref[at:]


def marks(copies, gene, other, windows, k):
    """How well words of k bases mark one gene. sites: runs of marking GRCh38 words, as the base they all share."""
    def carriers(g):
        return Counter(w for s in copies[g] for w in {s[i:i + k] for i in range(len(s) - k + 1)})
    mine, theirs, ref = carriers(gene), carriers(other), windows[gene][1]
    n, m = len(copies[gene]), len(copies[other])
    out = {"best_share_with_none_in_other": round(max((c / n for w, c in mine.items() if not theirs[w]), default=0), 3)}
    for share in SHARES:
        for most in OTHERS:
            good = {w for w, c in mine.items() if c >= share * n and theirs[w] <= most * m}
            runs = []
            for i in (i for i in range(len(ref) - k + 1) if ref[i:i + k] in good):
                if runs and i == runs[-1][1] + 1:
                    runs[-1][1] = i
                else:
                    runs.append([i, i])
            out[f"in_{share:.0%}_and_at_most_{most:.0%}_of_other"] = {
                "words": len(good), "sites": len(runs),
                "first_and_last_site": [runs[0][1], runs[-1][1]] if runs else None}
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--variants", type=Path, required=True)
    ap.add_argument("--windows", type=Path, required=True)
    a = ap.parse_args()
    windows = {r["copy_key"]: (r["start"], r["sequence"]) for r in map(json.loads, a.windows.read_text().splitlines())}
    diffs, copies = defaultdict(list), defaultdict(list)
    with open(a.variants, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rows = diffs[r["donor"], r["haplotype"], r["copy"], r["gene"]]     # a copy without a difference has one row
            if r["position"]:
                rows.append((int(r["position"]), r["ref"], r["alt"]))
    for (*_, gene), rows in diffs.items():
        if gene in windows:
            copies[gene].append(rebuild(*windows[gene], rows))
    one, two = windows
    print(json.dumps({
        "people": len({k[0] for k in diffs}), "copies": {g: len(s) for g, s in copies.items()},
        "gene_bases": {g: len(s) for g, (_, s) in windows.items()},
        "words": {k: {g: marks(copies, g, o, windows, k) for g, o in ((one, two), (two, one))} for k in (31, 51, 71)}},
        indent=1))


if __name__ == "__main__":
    main()
