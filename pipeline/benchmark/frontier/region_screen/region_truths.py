#!/usr/bin/env python3
"""How far two truths of the same people agree, and what that does to the scores (docs/frontier/FRONTIER_DUPLICATED_REGIONS_GENOTYPES.md).

    region_truths.py OUT.json OLD_REGIONS NEW_REGIONS OLD_TABLES NEW_TABLES
        *_REGIONS/REGION/truth/r_PERSON_HAP.{vcf,bed}, and *_TABLES/REGION.tsv from region_calls.py score. All of these are private;
        OUT.json holds totals and names nobody. Arms that only one of the two scored are left out.
"""
import csv
import json
import os
import statistics
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from realistic import intersect, read_bed  # noqa: E402
from region_score import f1  # noqa: E402

COUNTS = "tp_truth", "fn", "tp_call", "fp"


def truth(root, region, person):
    """(where both haplotypes can be judged, the variants of each)"""
    chrom, beds, haps = region.split("_")[0], [], []
    for h in "12":
        at = f"{root}/{region}/truth/r_{person}_{h}"
        beds.append(read_bed(at + ".bed", chrom))
        with open(at + ".vcf") as fh:
            haps.append({(int(f[1]) - 1, f[3], f[4]) for f in (x.rstrip("\n").split("\t") for x in fh if x[0] != "#")})
    return intersect(*beds), haps


def table(path):
    with open(path) as fh:
        return {(r["person"], r["arm"]): tuple(int(r[c]) for c in COUNTS) for r in csv.DictReader(fh, delimiter="\t")}


def compare(old, new, old_table, new_table, region):
    people = sorted({p for p, _ in new_table})
    arms = sorted({a for _, a in old_table} & {a for _, a in new_table})
    span = lambda bed: sum(x[-1] - x[-2] for x in bed)  # noqa: E731
    out = {"people": len(people), "same_counts_in_every_arm": 0, "of_these_truths_differ": 0, "judged_bases": {"old": 0, "new": 0, "both": 0},
           "variants_where_both_judge": {"same": 0, "only_old": 0, "only_new": 0}, "other_counts_although_the_truths_agree": 0}
    for p in people:
        (bed_a, a), (bed_b, b) = truth(old, region, p), truth(new, region, p)
        both = intersect(bed_a, bed_b)
        for k, bed in (("old", bed_a), ("new", bed_b), ("both", both)):
            out["judged_bases"][k] += span(bed)
        a, b = ([{v for v in hap if any(x[-2] <= v[0] and v[0] + len(v[1]) <= x[-1] for x in both)} for hap in haps] for haps in (a, b))
        n = [sum(len(op(x, y)) for x, y in zip(a, b)) for op in (set.__and__, set.__sub__, lambda x, y: y - x)]
        for k, x in zip(out["variants_where_both_judge"], n):
            out["variants_where_both_judge"][k] += x
        agree = not n[1] and not n[2] and span(bed_a) == span(both) == span(bed_b)
        same = all(old_table[p, x] == new_table[p, x] for x in arms)
        out["same_counts_in_every_arm"] += same
        out["of_these_truths_differ"] += same and not agree
        out["other_counts_although_the_truths_agree"] += agree and not same
    out["f1"] = {}
    for x in arms:
        a, b = ([f1(*t[p, x]) for p in people] for t in (old_table, new_table))
        out["f1"][x] = {"old": round(statistics.mean(a), 2), "new": round(statistics.mean(b), 2),
                        "largest_move_of_one_person": round(max(abs(i - j) for i, j in zip(a, b)), 2)}
    return out


def main(out, old, new, old_tables, new_tables):
    regions = sorted(x[:-4] for x in os.listdir(new_tables) if x.endswith(".tsv"))
    got = {r: compare(old, new, table(f"{old_tables}/{r}.tsv"), table(f"{new_tables}/{r}.tsv"), r) for r in regions}
    with open(out, "w") as fh:
        json.dump({"schema_version": 1, "old": "HPRC's published alignments", "new": "our alignment of each person's own sequence of the window",
                   "regions": got}, fh, indent=1)
        fh.write("\n")


if __name__ == "__main__":
    if len(sys.argv) != 6:
        sys.exit(__doc__)
    main(*sys.argv[1:])
