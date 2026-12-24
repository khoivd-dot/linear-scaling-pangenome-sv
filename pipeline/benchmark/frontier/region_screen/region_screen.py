#!/usr/bin/env python3
"""Rank GRCh38's duplicated regions by how much of them short reads could tell apart.

    region_screen.py segdups_gt10kb.bed.gz segdups.bed.gz covered.bed genes.gtf.gz out.json [gene_condition_source_id]

covered.bed comes from unique_words.c, run on both lists merged. The rule and its limits: docs/frontier/FRONTIER_DUPLICATED_REGIONS.md.
The last file is ClinVar's table of genes and diseases; with it a second draw covers regions with a disease gene.
Uses the public reference only, no person's data.
"""
import csv
import gzip
import json
import random
import re
import sys
from bisect import bisect_right

GAP = 100_000              # duplicated stretches nearer than this belong to one region
MIN_DUPLICATED = 100_000   # duplicated bases a region needs
MAX_LENGTH = 5_000_000     # longest region to build a graph of
CUTOFF = 0.20              # share of duplicated bases under a word that occurs once
LONGEST_DRAWN = 1_500_000  # longest region that the study draws
GROUPS = {"20 to 40%": (0.20, 0.40), "40 to 60%": (0.40, 0.60), "60% or more": (0.60, 1.01)}
USED = [("chr22", 18_600_000, 21_500_000), ("chr17", 45_400_000, 46_600_000)]   # regions the project has tuned on or scored
NO_DISEASE = re.compile("susceptib|blood group|quantitat|metabolism|response|risk|resistance|predisposition|addiction", re.I)
AUTOSOMES = {f"chr{i}" for i in range(1, 23)}
# places where the answer is known: short reads worked at the first two and not at the SMN genes
# (CYP2D6 lies in copies under 10 kb, so it is measured on GIAB's list of all segmental duplications)
CONTROLS = {"22q11.2": ("chr22", 18_600_000, 21_500_000, True), "CYP2D6": ("chr22", 42_126_498, 42_130_810, True),
            "SMN1": ("chr5", 70_924_940, 70_953_015, False), "SMN2": ("chr5", 70_049_522, 70_077_595, False)}


def merge(intervals, gap=0):
    out = []
    for a, b in sorted(intervals):
        if out and a <= out[-1][1] + gap:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def read_bed(path):
    by = {}
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rt") as f:
        for line in f:
            if line.strip() and not line.startswith(("#", "track", "browser")):
                c, a, b = line.split()[:3]
                by.setdefault(c, []).append((int(a), int(b)))
    return {c: Bases(merge(v)) for c, v in by.items()}


class Bases:
    """Sorted, separate intervals that can say how many of their bases lie in [a, b)."""

    def __init__(self, intervals):
        self.intervals = intervals
        self.starts = [a for a, _ in intervals]
        self.before = [0]
        for a, b in intervals:
            self.before.append(self.before[-1] + b - a)

    def below(self, x):
        i = bisect_right(self.starts, x)
        if not i:
            return 0
        a, b = self.intervals[i - 1]
        return self.before[i - 1] + min(x, b) - a

    def within(self, a, b):
        return self.below(b) - self.below(a)


def overlap(x, y):
    """Bases that lie in both of two lists of sorted, separate intervals."""
    out, i, j = [], 0, 0
    while i < len(x) and j < len(y):
        a, b = max(x[i][0], y[j][0]), min(x[i][1], y[j][1])
        if a < b:
            out.append([a, b])
        if x[i][1] < y[j][1]:
            i += 1
        else:
            j += 1
    return Bases(out)


def readable(dup, covered):
    return {c: overlap(dup[c].intervals, covered[c].intervals) for c in dup if c in covered}


def measure(dup, covered, c, a, b):
    """Duplicated bases in [a, b) and the share of them under a word that occurs once."""
    n = dup[c].within(a, b) if c in dup else 0
    return n, round(covered[c].within(a, b) / n, 4) if n and c in covered else 0.0


def read_genes(path):
    genes = []
    with gzip.open(path, "rt") as f:
        for line in f:
            x = line.split("\t")
            if len(x) == 9 and x[2] == "gene" and 'gene_biotype "protein_coding"' in x[8]:
                name = re.search(r'gene_name "([^"]+)"', x[8])
                if name:
                    genes.append(("chr" + x[0], int(x[3]) - 1, int(x[4]), name[1]))
    return genes


def screen(dup, short, covered, genes):
    whole = readable(short, covered)       # covered.bed holds both lists, so each list needs its own share of it
    covered = readable(dup, covered)
    controls = {}
    for name, (c, a, b, works) in CONTROLS.items():
        n, share = measure(*((short, whole) if name == "CYP2D6" else (dup, covered)), c, a, b)
        controls[name] = {"duplicated": n, "share": share, "expected_to_pass": works, "as_expected": n > 0 and (share >= CUTOFF) == works}
    regions, dropped = [], {"short": 0, "long": []}
    for c in sorted(AUTOSOMES & dup.keys(), key=lambda c: int(c[3:])):
        for a, b in merge(dup[c].intervals, GAP):
            n, share = measure(dup, covered, c, a, b)
            if n < MIN_DUPLICATED:
                dropped["short"] += 1
                continue
            if b - a > MAX_LENGTH:
                dropped["long"].append([c, a, b, n, share])
                continue
            inside = []
            for gc, ga, gb, name in genes:
                if gc == c and ga < b and gb > a:
                    m, s = measure(dup, covered, c, ga, gb)
                    if m >= (gb - ga) / 2:
                        inside.append([name, s])
            regions.append({"region": f"{c}:{a + 1}-{b}", "length": b - a, "duplicated": n, "share": share,
                            "passes": share >= CUTOFF, "genes": sorted(inside)})
    regions.sort(key=lambda r: -r["share"])
    return {"rule": {"gap": GAP, "min_duplicated": MIN_DUPLICATED, "max_length": MAX_LENGTH, "cutoff": CUTOFF, "word": 31},
            "controls": controls, "controls_ok": all(v["as_expected"] for v in controls.values()),
            "regions": regions, "dropped": dropped}


def disease_genes(path):
    """Genes that ClinVar's table names as the cause of a disease, without traits, blood groups and mere risk factors."""
    with open(path, newline="") as f:
        return {r["AssociatedGenes"] for r in csv.DictReader(f, delimiter="\t") if r["AssociatedGenes"] and not NO_DISEASE.search(r["DiseaseName"])}


def draw(regions, wanted=None):
    """The order in which regions are tried, per group. One seed, the project's usual 42, and no other was tried.

    wanted: only regions where one of these genes is itself readable."""
    out = {}
    for name, (low, high) in GROUPS.items():
        names = []
        for r in regions:
            c, span = r["region"].split(":")
            a, b = map(int, span.split("-"))
            used = any(c == d and a <= y and b > x for d, x, y in USED)
            if low <= r["share"] < high and r["length"] <= LONGEST_DRAWN and not used and any(wanted is None or (g in wanted and s >= CUTOFF) for g, s in r["genes"]):
                names.append(r["region"])
        names.sort()
        random.Random(42).shuffle(names)
        out[name] = names
    return out


def main():
    dup, short, covered = map(read_bed, sys.argv[1:4])
    out = screen(dup, short, covered, read_genes(sys.argv[4]))
    out["draw"] = draw(out["regions"])
    if len(sys.argv) > 6:
        wanted = disease_genes(sys.argv[6])
        out["draw_disease"] = draw(out["regions"], wanted)
        out["disease_genes"] = sorted({g for r in out["regions"] for g, _ in r["genes"]} & wanted)
    with open(sys.argv[5], "w") as f:
        json.dump(out, f, indent=1)
    print("controls", json.dumps(out["controls"]), "ok" if out["controls_ok"] else "NOT as expected")
    print(len(out["regions"]), "regions,", sum(r["passes"] for r in out["regions"]), "pass")


if __name__ == "__main__":
    main()
