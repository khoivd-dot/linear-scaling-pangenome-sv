#!/usr/bin/env python3
"""How many true changes are in none of 40, 60, 80 and 100 haplotypes? A count without a graph.
Rules: docs/frontier/FRONTIER_DUPLICATED_REGIONS_LARGER_PANEL.md

    region_larger.py take BAM GENOME.fa REGIONS.json PEOPLE_ALL.json OUT_PREFIX
        one haplotype, from HPRC's alignment of it to GRCh38: OUT_PREFIX.json with, per region, its single-base changes, where exactly one
        alignment can be judged (as in tier3/truth_calls.py), and whether the haplotype crosses the window
    region_larger.py check REGIONS.json HAPS PANELS TRUTH OUT.json
        before anybody new is read: ends with an error if the alignments don't fit the panels we built. That is if fewer than 90% of our own
        panel people, over all regions, cross by the alignments, or if the mean share at 40 haplotypes is outside its limits
    region_larger.py count REGIONS.json MORE.txt HAPS PANELS TRUTH OUT.json
        MORE.txt: the 30 new people, one a line. HAPS/PERSON_{1,2}.json from take. PANELS/REGION/cut/pathwalk_exact/uncut.vcf: its header names
        the people in the panel we built. TRUTH/REGION/truth/r_PERSON_{1,2}.{vcf,bed}: the trial's truth of the ten people.
        OUT.json holds totals only. All the rest is private.
"""
import json
import math
import os
import re
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "tier3")]
from region_words import covered, records, single  # noqa: E402

END, LEAST = 45_000, 10_000           # the ends of a window (region_people.py), and the shortest alignment that counts (truth_calls.py)
NEW, DRAWN = 30, {40: 0, 60: 10, 80: 20, 100: 30}   # haplotypes: how many of the new people
FALL, MEDIAN, FIRST = 2.0, 1.0, (6.6, 15.0)         # what decides, and where the mean share at 40 haplotypes must lie
CROSS = 0.9                                         # of our panel people, who all crossed when their assemblies were read


def spans(regions, people_all):
    with open(regions) as fh, open(people_all) as fp:
        at = json.load(fp)["regions"]
        return {r: (r.split(":")[0], *(tuple(map(int, x.split(":")[1].split("-"))) for x in (r, at[r]["window"]))) for r in json.load(fh)["regions"]}


def oriented(aln, pos):
    """Position on the contig, counted in the direction of the alignment, of the reference position `pos` inside it"""
    r, q = aln.reference_start, 0
    for op, n in aln.cigartuples:
        if op in (0, 7, 8):
            if pos < r + n:
                return q + max(0, pos - r)
            r, q = r + n, q + n
        elif op in (2, 3):
            if pos < r + n:
                return q
            r += n
        elif op in (1, 4, 5):
            q += n
    return q


def crosses(alns, start, end):
    """Both ends of the window on one contig, each once, on one strand, half to twice as far apart as in GRCh38"""
    found = []
    for a, b in ((start, start + END), (end - END, end)):
        here = [(x, min(b, x.reference_end) - max(a, x.reference_start)) for x in alns]
        here = [(x, n) for x, n in here if n >= LEAST]
        if len(here) != 1 or here[0][1] < END / 2:
            return False
        found.append(here[0][0])
    x, y = found
    if x.query_name != y.query_name or x.is_reverse != y.is_reverse:
        return False
    a, b = max(start, x.reference_start), min(end, y.reference_end) - 1
    return 0.5 <= (oriented(y, b) - oriented(x, a)) / (b - a) <= 2


def take(bam, genome, regions, people_all, out):
    import pysam
    from truth_calls import callable_intervals, calls
    got = {}
    with pysam.AlignmentFile(bam) as fh, pysam.FastaFile(genome) as fa:
        for name, (chrom, (low, high), (start, end)) in spans(regions, people_all).items():
            alns = [x for x in fh.fetch(chrom, start, end) if not x.is_unmapped and not x.is_secondary]
            where = callable_intervals([x for x in alns if x.reference_start < high and x.reference_end > low], low, high, LEAST, 50_000, 5)
            ref = " " * (low - 1) + fa.fetch(chrom, low - 1, high + 1).upper()   # calls() indexes the reference by position
            found = {c for s, e, aln in where for c in single((p + 1, r, a) for p, r, a in calls(aln, ref, s, e))}
            got[name] = {"crosses": crosses(alns, start, end), "judged": [(s, e) for s, e, _ in where], "changes": sorted(found)}
    with open(out + ".json", "w") as fh:
        json.dump(got, fh)


def saved(folder, who):
    """The trial's truth of one person: two haplotypes (judged intervals, changes)"""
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


def region(low, high, panel, more, haps, folder):
    """Totals of one region. haps(person): their two haplotypes as `take` wrote them"""
    ten = sorted(x[2:-6] for x in os.listdir(folder) if re.fullmatch(r"r_.*_1\.vcf", x))
    assert not set(ten) & set(panel + more) and not set(panel) & set(more), "somebody is on two lists"

    def read(who):
        return [(sorted(map(tuple, h["judged"])), set(map(tuple, h["changes"])), h["crosses"]) for h in haps(who)]

    aligned, old = [], []
    for who in ten:
        trial, now = saved(folder, who), read(who)
        places = [bed for bed, *_ in trial]
        old.append({x for _, s in trial for x in s if low < x[0] <= high and all(covered(b, x[0]) for b in places)})
        places += [bed for bed, *_ in now]
        aligned.append({x for _, s, _ in now for x in s if low < x[0] <= high and all(covered(b, x[0]) for b in places)})
    ours = [read(p) for p in panel]
    enter = [p for p in map(read, more) if all(c for *_, c in p)]
    have, new = set().union(*(s for p in ours for _, s, _ in p)), [p[0][1] | p[1][1] for p in enter]
    seen = {x for who in ten for _, s, _ in read(who) for x in s}
    return {"haplotypes": {40: 2 * len(ours), 100: 2 * len(ours + enter)}, "true": sum(map(len, aligned)), "percent_in_none": share(aligned, have, new),
            "with_the_trials_truth": {"true": sum(map(len, old)), "percent_in_none": share(old, have, new)},
            "offered_and_in_none_of_the_ten": {40: len(have - seen), 100: len(have.union(*new) - seen)},
            "panel_people_who_cross_by_the_alignments": sum(all(c for *_, c in p) for p in ours)}


def summary(rows):
    mean = {h: statistics.mean(r["percent_in_none"][h] for r in rows.values()) for h in DRAWN}
    falls = [r["percent_in_none"][40] - r["percent_in_none"][100] for r in rows.values()]
    fall, median = statistics.mean(falls), statistics.median(falls)
    answer = "find the reason first" if not FIRST[0] <= mean[40] <= FIRST[1] else "build" if fall >= FALL and median >= MEDIAN else "stop"
    return {"mean_percent_in_none": mean, "fall_mean": fall, "fall_median": median, "answer": answer,
            "mean_with_the_trials_truth": {h: statistics.mean(r["with_the_trials_truth"]["percent_in_none"][h] for r in rows.values()) for h in DRAWN}}


def rounded(x):
    return {k: rounded(v) for k, v in x.items()} if isinstance(x, dict) else round(x, 2) if isinstance(x, float) else x


def every(regions, more, haps, panels, truth):
    """{region: totals}"""
    data, rows = {}, {}

    def person(who):
        if who not in data:
            data[who] = []
            for h in "12":
                with open(f"{haps}/{who}_{h}.json") as fh:
                    data[who].append(json.load(fh))
        return data[who]

    with open(regions) as fh:
        names = json.load(fh)["regions"]
    for r in names:
        at = r.replace(":", "_")
        with open(f"{panels}/{at}/cut/pathwalk_exact/uncut.vcf") as fh:
            panel = next(x for x in fh if x.startswith("#CHROM")).split()[9:]
        rows[r] = region(*map(int, r.split(":")[1].split("-")), panel, more, lambda who: [h[r] for h in person(who)], f"{truth}/{at}/truth")
    return rows


def write(out, x):
    with open(out, "w") as fh:
        json.dump(rounded(x), fh, indent=1)
        fh.write("\n")


def check(regions, haps, panels, truth, out):
    rows = every(regions, [], haps, panels, truth)
    crossing = sum(r["panel_people_who_cross_by_the_alignments"] for r in rows.values()) / sum(r["haplotypes"][40] / 2 for r in rows.values())
    at_40 = statistics.mean(r["percent_in_none"][40] for r in rows.values())
    write(out, {"panel_people_who_cross_percent": 100 * crossing, "mean_percent_in_none_at_40": at_40,
                "regions": {r: {"panel_people": x["haplotypes"][40] // 2, "cross": x["panel_people_who_cross_by_the_alignments"],
                                "true": x["true"], "percent_in_none": x["percent_in_none"][40],
                                "true_in_the_trial": x["with_the_trials_truth"]["true"],
                                "percent_in_none_with_the_trials_truth": x["with_the_trials_truth"]["percent_in_none"][40]} for r, x in rows.items()}})
    if crossing < CROSS or not FIRST[0] <= at_40 <= FIRST[1]:
        sys.exit(f"stopped: {100 * crossing:.1f}% of our panel people cross, and {at_40:.2f}% of the changes are in none of the 40 haplotypes")


def count(regions, more, haps, panels, truth, out):
    with open(more) as fh:
        more = [x.split()[0] for x in fh if x.strip()]
    assert len(set(more)) == NEW, "not 30 new people"
    rows = every(regions, more, haps, panels, truth)
    write(out, {**summary(rows), "regions": rows})


if __name__ == "__main__":
    if len(sys.argv) < 7 or sys.argv[1] not in ("take", "check", "count"):
        sys.exit(__doc__)
    {"take": take, "check": check, "count": count}[sys.argv[1]](*sys.argv[2:])
