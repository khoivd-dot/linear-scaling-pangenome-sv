#!/usr/bin/env python3
"""How many true changes are in none of 40, 60, 80 and 100 haplotypes? A count without a graph.
Rules: docs/frontier/FRONTIER_DUPLICATED_REGIONS_LARGER_PANEL.md

    region_larger.py rows S3_LIST MORE.txt OUT.tsv
        the assemblies of the first 30 people of MORE.txt who have two, for region_people.py, under the names NEW01 to NEW30.
        S3_LIST: HPRC's file names, one a line
    region_larger.py check REGIONS.json HAPS PANELS TRUTH OUT.json
        before anything of the new people is read: ends with an error if the count at 40 haplotypes does not fit what is known
    region_larger.py count REGIONS.json HAPS PANELS TRUTH OUT.json

HAPS/REGION/r_PERSON_{1,2}.{vcf,bed}: a haplotype's own sequence of the window, aligned by region_calls.py truth. A new person who has not both does
not cross the window. PANELS/REGION/cut/pathwalk_exact/uncut.vcf: its header names the people in the panel we built.
TRUTH/REGION/truth/r_PERSON_{1,2}.{vcf,bed}: the ten people's, made in the same way by the trial. OUT.json holds totals only. The rest is private.
"""
import json
import math
import os
import re
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from region_words import covered, records, single  # noqa: E402

NEW, DRAWN = 30, {40: 0, 60: 10, 80: 20, 100: 30}   # haplotypes: how many of the new people
FALL, MEDIAN = 2.0, 1.0                             # what decides
TRUE = 152_148                                      # the trial's true changes over all regions
HIGHEST = 10.6                                      # mean share at 40 haplotypes: about a point above path-walk's panel
# where HPRC's alignments keep the trial's changes within 5%, the mean share at 40 must be the one of the first count, within a point
SAME, FIRST_COUNT = ("chr12:33936581-34263890", "chr12:38057136-38361819", "chr15:30076789-30844901", "chr16:2534142-2691053", "chr1:1464080-1752193",
                     "chr7:149889694-150306674"), 6.73
S3 = "https://s3-us-west-2.amazonaws.com/human-pangenomics/"


def rows(listed, more, out):
    with open(listed) as fh:
        files = fh.read().split()
    with open(more) as fh:
        more = [x.split()[0] for x in fh if x.strip()]
    two = [sorted(x for x in files if re.fullmatch(rf"working/HPRC[^/]*/{who}/assemblies/release2/{who}_(pat|mat|hap1|hap2)_hprc_r2_v[\d.]+\.fa\.gz", x))
           for who in more]
    at = [i for i, x in enumerate(two) if len(x) == 2][:NEW]
    assert len(set(more)) == len(more) and len(at) == NEW, "not 30 new people"
    print(f"{NEW} new people, {at[-1] + 1 - NEW} spares used")
    with open(out, "w") as fh:
        fh.write("sample\thap\tassembly\turl\n")
        for i, k in enumerate(at, 1):
            fh.writelines(f"NEW{i:02d}\t{h}\t{os.path.basename(x)[:-6]}\t{S3}{x}\n" for h, x in enumerate(two[k], 1))


def people(folder):
    """Who has both haplotypes there"""
    have = {x for x in os.listdir(folder) if x.endswith(".vcf")} if os.path.isdir(folder) else set()
    return sorted(x[2:-6] for x in have if x.endswith("_1.vcf") and x[:-6] + "_2.vcf" in have)


def saved(folder, who):
    """One person's two haplotypes: (judged intervals, single-base changes)"""
    out = []
    for h in "12":
        with open(f"{folder}/r_{who}_{h}.bed") as fh:
            bed = sorted(tuple(map(int, x.split()[1:3])) for x in fh if x.strip())
        out.append((bed, set(single((f[1], f[3], f[4]) for f in records(f"{folder}/r_{who}_{h}.vcf")))))
    return out


def share(true, panel, new):
    """Percent of the true changes (one set per person) that no haplotype has, for 40, 60, 80 and 100: exact means over the choices of new people.

    panel: all changes of the panel's people. new: one set for each new person who can enter the panel."""
    none = dict.fromkeys(DRAWN, 0.0)
    for x in (x for one in true for x in one if x not in panel):
        have = sum(x in s for s in new)
        for h, k in DRAWN.items():
            none[h] += math.comb(NEW - have, k) / math.comb(NEW, k)
    return {h: 100 * n / sum(map(len, true)) for h, n in none.items()}


def region(low, high, panel, haps, truth):
    """Totals of one region"""
    ten, there = people(truth), people(haps)
    assert set(panel) <= set(there), "somebody of our panel has no sequence"
    assert not set(ten) & set(there), "somebody lends haplotypes to their own truth"
    own = {who: saved(truth, who) for who in ten}
    true = [{x for _, s in two for x in s if low < x[0] <= high and all(covered(b, x[0]) for b, _ in two)} for two in own.values()]
    inside = {who: {x for _, s in saved(haps, who) for x in s if low < x[0] <= high} for who in there if who in panel or who.startswith("NEW")}
    have, new = set().union(*(inside[p] for p in panel)), [s for p, s in inside.items() if p not in panel]
    seen = {x for two in own.values() for _, s in two for x in s}
    return {"haplotypes": {40: 2 * len(panel), 100: 2 * len(inside)}, "true": sum(map(len, true)), "percent_in_none": share(true, have, new),
            "offered_and_in_none_of_the_ten": {40: len(have - seen), 100: len(have.union(*new) - seen)}}


def summary(found):
    mean = {h: statistics.mean(r["percent_in_none"][h] for r in found.values()) for h in DRAWN}
    falls = [r["percent_in_none"][40] - r["percent_in_none"][100] for r in found.values()]
    fall, median = statistics.mean(falls), statistics.median(falls)
    return {"mean_percent_in_none": mean, "fall_mean": fall, "fall_median": median, "answer": "build" if fall >= FALL and median >= MEDIAN else "stop"}


def rounded(x):
    return {k: rounded(v) for k, v in x.items()} if isinstance(x, dict) else round(x, 2) if isinstance(x, float) else x


def every(regions, haps, panels, truth):
    """{region: totals}"""
    with open(regions) as fh:
        names, out = json.load(fh)["regions"], {}
    for r in names:
        at = r.replace(":", "_")
        with open(f"{panels}/{at}/cut/pathwalk_exact/uncut.vcf") as fh:
            panel = next(x for x in fh if x.startswith("#CHROM")).split()[9:]
        out[r] = region(*map(int, r.split(":")[1].split("-")), panel, f"{haps}/{at}", f"{truth}/{at}/truth")
    return out


def write(out, x):
    with open(out, "w") as fh:
        json.dump(rounded(x), fh, indent=1)
        fh.write("\n")


def check(regions, haps, panels, truth, out):
    found = {r: {"haplotypes": x["haplotypes"][40], "true": x["true"], "percent_in_none": x["percent_in_none"][40]}
             for r, x in every(regions, haps, panels, truth).items()}
    mean, same = (statistics.mean(found[r]["percent_in_none"] for r in names) for names in (found, SAME))
    true = sum(x["true"] for x in found.values())
    write(out, {"true": true, "mean_percent_in_none_at_40": mean, "in_the_six_regions_of_the_check": same, "regions": found})
    if true != TRUE or mean > HIGHEST or abs(same - FIRST_COUNT) > 1:
        sys.exit(f"stopped: {true} true changes, {mean:.2f}% of the changes are in none of the 40 haplotypes, and {same:.2f}% in the six regions of the check")


def count(regions, haps, panels, truth, out):
    found = every(regions, haps, panels, truth)
    write(out, {**summary(found), "regions": found})


if __name__ == "__main__":
    if len(sys.argv) < 5 or sys.argv[1] not in ("rows", "check", "count"):
        sys.exit(__doc__)
    {"rows": rows, "check": check, "count": count}[sys.argv[1]](*sys.argv[2:])
