#!/usr/bin/env python3
"""Could choosing panel haplotypes for each person help? A count on saved genotypes (FRONTIER_DUPLICATED_REGIONS_HAPLOTYPES.md).

    region_words.py DATA REGIONS.json > region_words_development.json

Single-base changes only, for both panels with long calls over 10 kb set aside. Per class of PanGenie's UK (words of a site's own): sites, true
changes that some panel haplotype has, how many of these were missed or got a wrong number of copies, and wrong calls. Then the share of true
changes that no panel haplotype has, with 5, 10, 20 and all haplotypes. Prints totals, no person.
DATA: REGION/cut/ARM/cut10000.* (panels), regions/REGION/truth/r_PERSON_{1,2}.{vcf,bed}, w/regions/REGION/geno/PERSON_NAME.vcf.
"""
import bisect
import collections
import glob
import json
import multiprocessing
import os
import random
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import heldout  # noqa: E402

ARMS = {"pathwalk_exact": "cut10000", "mc": "mc_cut10000"}   # panel folder: name of its genotypes
SMALLER, DRAWS, ENOUGH = (5, 10, 20), 10, 36                 # panels of fewer haplotypes: 10 random ones each, regions with at least 36


def words(n):
    return "0" if n == 0 else "1 to 5" if n <= 5 else "6 to 30" if n <= 30 else "over 30"


def records(path):
    with open(path) as fh:
        for line in fh:
            if line[0] != "#":
                yield line.rstrip("\n").split("\t")


def single(calls):
    return [(int(p), r, a) for p, r, a in calls if len(r) == len(a) == 1]


def carriers(vcf, table):
    """({single-base change: panel haplotypes that have it}, number of haplotypes)"""
    have, n = collections.defaultdict(set), 0
    for f in records(vcf):
        calls = [[]] + [single(table[int(f[1])].get(a, [])) for a in f[4].split(",")]
        genotypes = [x for g in f[9:] for x in re.split(r"[|/]", g)]
        n = len(genotypes)
        for i, x in enumerate(genotypes):
            for c in calls[int(x)] if x != "." else []:
                have[c].add(i)
    return have, n


def genotyped(vcf, table):
    """([(start, end, words)], {single-base change: copies called})"""
    sites, called = [], collections.Counter()
    for f in records(vcf):
        p, alts = int(f[1]), f[4].split(",")
        sites.append((p, p + len(f[3]), int(re.search(r"UK=(\d+)", f[7])[1])))
        for x in re.split(r"[|/]", f[9].split(":")[0]):
            if x not in ".0":
                called.update(single(table[p].get(alts[int(x) - 1], [])))
    return sites, called


def truth(prefix):
    """The two haplotypes: [(judged intervals, single-base changes)]"""
    out = []
    for h in "12":
        with open(f"{prefix}_{h}.bed") as fh:
            bed = sorted(tuple(map(int, x.split()[1:3])) for x in fh if x.strip())
        out.append((bed, set(single((f[1], f[3], f[4]) for f in records(f"{prefix}_{h}.vcf")))))
    return out


def covered(bed, pos):
    i = bisect.bisect_right(bed, (pos - 1, float("inf"))) - 1
    return i >= 0 and pos <= bed[i][1]


def person(have, n, sites, called, haplotypes, low, high, subsets):
    """Counter of one person in one region"""
    c, starts = collections.Counter(), [s[0] for s in sites]

    def at(pos):
        i = bisect.bisect_right(starts, pos) - 1
        return words(sites[i][2])

    def judged(pos):
        return low < pos <= high and all(covered(bed, pos) for bed, _ in haplotypes)

    c.update(("sites", words(u)) for p, _, u in sites if low < p <= high)
    true = collections.Counter(x for _, calls in haplotypes for x in calls if judged(x[0]))
    for x, copies in true.items():
        c["true", "all"] += 1
        for k, several in subsets.items():
            c["not in", k] += sum(not (have.get(x, set()) & s) for s in several) / len(several)
        if x not in have:
            c["true", "in no panel haplotype"] += 1
            continue
        c["in the panel", at(x[0])] += 1
        if not called[x]:
            c["missed", at(x[0])] += 1
        elif called[x] != copies:
            c["wrong copies", at(x[0])] += 1
    c.update(("wrong calls", at(x[0])) for x in called if judged(x[0]) and x not in true)
    return c


def region(job):
    data, name = job
    folder, (low, high), out = name.replace(":", "_"), map(int, name.split(":")[1].split("-")), {}
    for arm, geno in ARMS.items():
        base = f"{data}/{folder}/cut/{arm}/cut10000"
        table = heldout.load_alleles(base + ".alleles.tsv")
        have, n = carriers(base + ".vcf", table)
        rng = random.Random(1)
        subsets = {k: [set(rng.sample(range(n), k)) for _ in range(DRAWS)] for k in SMALLER} if n >= ENOUGH else {}
        total = collections.Counter()
        for path in sorted(glob.glob(f"{data}/regions/{folder}/truth/r_*_1.vcf")):
            who = os.path.basename(path)[2:-6]
            saved = [f"{data}/w/regions/{folder}/geno/{who}_{x}.vcf" for x in (geno, arm)]   # a panel without a long call was genotyped once
            total += person(have, n, *genotyped(next(x for x in saved if os.path.exists(x)), table), truth(path[:-6]), low, high, subsets)
            total["people"] += 1
        out[arm] = total, n
    return name, out


def main(data, regions):
    with open(regions) as fh:
        names = json.load(fh)["regions"]
    with multiprocessing.Pool(4) as pool:
        got = pool.map(region, [(data, x) for x in names])
    out = {"regions": len(got), "people": max(r["mc"][0]["people"] for _, r in got)}
    for arm in ARMS:
        c, grow = collections.Counter(), collections.Counter()
        for _, r in got:
            c += r[arm][0]
            if r[arm][1] >= ENOUGH:
                grow += r[arm][0]
        rows = {u: {k: c[k, u] for k in ("sites", "in the panel", "missed", "wrong copies", "wrong calls")} for u in map(words, (0, 1, 6, 31))}
        share = {str(k): round(100 * grow["not in", k] / grow["true", "all"], 2) for k in SMALLER}
        share["all"] = round(100 * grow["true", "in no panel haplotype"] / grow["true", "all"], 2)
        out[arm] = {"true": c["true", "all"], "in_no_panel_haplotype": c["true", "in no panel haplotype"], "by_words": rows,
                    "percent_in_no_haplotype_by_panel_size": share, "regions_for_panel_size": sum(r[arm][1] >= ENOUGH for _, r in got),
                    "percent_of_sites_without_words": {x: round(100 * r[arm][0]["sites", "0"] / sum(v for k, v in r[arm][0].items() if k[0] == "sites"), 1)
                                                       for x, r in got}}
    json.dump(out, sys.stdout, indent=1)
    print()


if __name__ == "__main__":
    main(*sys.argv[1:3])
