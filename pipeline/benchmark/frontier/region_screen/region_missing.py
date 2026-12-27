#!/usr/bin/env python3
"""The trial without the 20% limit on missing genotypes (docs/frontier/FRONTIER_DUPLICATED_REGIONS_MISSING.md, which has the rules).

    region_missing.py panel IN.vcf REF.fa OLD.vcf OUT.vcf OUT.alleles.tsv OUT.json
        The panel without the limit, from the same export (heldout.py bubbles --max-missing 1). OLD.vcf is the panel of the main test.
        Stops unless every line of OLD.vcf is in OUT.vcf unchanged and every other site was missing in more than 20% of the haplotypes.
        OUT.json: the sites that come back. Totals only.
    region_missing.py verdict OUT.json --regions region_missing_regions.json --base TABLE.tsv... --standard_all TABLE.tsv...
                      --mc_all TABLE.tsv... [--left-out REGION=REASON...]
        The rules' answer from region_calls.py's tables: one scoring run with the old panels, and one more for each new panel. Every
        listed region needs a base table or a reason to be left out. Totals only.
"""
import argparse
import json
import os
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, ".."), HERE]
import heldout  # noqa: E402
import region_score  # noqa: E402
from region_cut_score import MIN_PEOPLE, differences, interval, read  # noqa: E402

FIRST, HPRC, STANDARD = "pathwalk_exact", "mc", "standard"
LIMIT = 0.2     # the share of haplotypes without a genotype that the main test allowed
POINTS = 1.0    # of F1: the least that counts as a cost or a gain, the most that is "little", and the lead that can be explained


# ---------------------------------------------------------------- the panels
def sites(path):
    with open(path) as fh:
        return [line for line in fh if line[0] != "#"]


def panel(vcf, ref, old, out_vcf, out_tsv):
    stats = heldout.bubbles(vcf, ref, out_vcf, out_tsv, max_missing=1)
    before, now = sites(old), sites(out_vcf)
    known = set(before)
    back = [x for x in now if x not in known]
    region_score.must([x for x in now if x in known] == before, "a site of the old panel is not in the new one unchanged")
    region_score.must(not stats.get("dropped_missing"), "a site was dropped without the limit")
    genotypes = [[a for g in x.rstrip("\n").split("\t")[9:] for a in g.split("|")] for x in back]
    region_score.must(all(g.count(".") > LIMIT * len(g) for g in genotypes), "a new site was not dropped by the limit")
    count = lambda rows: sum(a not in ".0" for x in rows for g in x.rstrip("\n").split("\t")[9:] for a in g.split("|"))  # noqa: E731
    return {"sites": len(before), "sites_that_come_back": len(back), "alternative_alleles_in_haplotypes": count(before),
            "alternative_alleles_in_haplotypes_that_come_back": count(back), "haplotypes": stats["haplotypes"],
            "grch38_bases_of_the_sites_that_come_back": sum(len(x.split("\t", 4)[3]) for x in back),
            "longest_site_that_comes_back": max((len(x.split("\t", 4)[3]) for x in back), default=0),
            "haplotypes_missing_there_percent": round(100 * sum(g.count(".") for g in genotypes) / sum(map(len, genotypes)), 1) if back else None}


# ---------------------------------------------------------------- the rules
def both_ways(new, old_there, old_alone):
    """The new panel minus the old one, each {person: (tp_truth, fn, tp_call, fp)}: within the second run, and with the truth records of
    the first run that are gone in the second as missed by the new panel, against the old panel's first run."""
    less = {p: sum(old_alone[p][:2]) - sum(new[p][:2]) for p in new}
    strict = {p: (c[0], c[1] + max(0, less[p]), *c[2:]) for p, c in new.items()}
    return ({"same_run": differences(new, old_there), "with_records_gone_as_missed": differences(strict, old_alone)},
            {"gone": sum(max(0, n) for n in less.values()), "gained": sum(max(0, -n) for n in less.values())})


def over_regions(by):
    """{region: {person: difference}} -> the mean of the regions with its interval over regions."""
    means = {r: statistics.mean(x.values()) for r, x in by.items()}
    m, (low, high) = statistics.mean(means.values()), interval(list(means.values()))
    return m, low, high, {"mean": round(m, 2), "interval_over_regions": [round(low, 2), round(high, 2)],
                          "median_region": round(statistics.median(means.values()), 2),
                          "sd_between_regions": round(statistics.stdev(means.values()), 2),
                          "by_region": {r: round(v, 2) for r, v in means.items()},
                          "regions_that_lose_more_than_1_point": sorted(r for r, v in means.items() if v < -POINTS)}


def answer(m, low, high):
    if m >= POINTS and low > 0:
        return "the limit costs F1"
    if m <= -POINTS and high < 0:
        return "the limit helps"
    return "little either way" if low > -POINTS and high < POINTS else "open"


def what_comes_back(new, old):
    """Calls of the new panel that the old one has not, added up over people, in the same run."""
    s = lambda x, k: sum(c[k] for c in x.values())  # noqa: E731
    return {"truth_records": sum(sum(c[:2]) for c in old.values()), "more_true_changes_found": s(new, 0) - s(old, 0), "more_false_calls": s(new, 3) - s(old, 3)}


def verdict(lists, base_tables, all_tables, mc_tables, left_out=None):
    (base, records), left_out = read(base_tables), dict(left_out or {})
    listed, sample, must = set(lists["sample"]) | set(lists["mc_changes"]), lists["sample"], region_score.must
    must(set(base) <= listed and set(left_out) <= listed, "a region that is not on the list")
    must(not set(base) & set(left_out), "a region is left out and has a table")
    must(set(base) | set(left_out) == listed, f"no table and no reason for {', '.join(sorted(listed - set(base) - set(left_out)))}")
    who = {r: sorted(p for p in x[FIRST] if records[r][p] >= region_score.MIN_TRUTH) for r, x in base.items()}
    left_out |= {r: f"fewer than {MIN_PEOPLE} people who count" for r in base if len(who[r]) < MIN_PEOPLE}
    pick = lambda table, r, a: {p: table[r][a][p] for p in who[r]}  # noqa: E731
    f1 = lambda x: round(statistics.mean(region_score.f1(*c) for c in x.values()), 2)  # noqa: E731
    out = {"left_out": left_out, "people": {r: len(who[r]) for r in sorted(base) if r not in left_out}}

    # rules 1, 4 and 5: the standard export on the sample
    table, regions, ways, records_moved, back, lead = read(all_tables)[0], [r for r in sample if r not in left_out], {}, {}, {}, {}
    must(len(regions) > 1, "fewer than two regions of the sample are left")
    must(set(regions) <= set(table), f"no table without the limit for {', '.join(sorted(set(regions) - set(table)))}")
    f = {a: {r: f1(pick(base, r, a)) for r in regions} for a in (STANDARD, FIRST, HPRC)} | {"standard_all": {}}
    for r in regions:
        new, old = pick(table, r, "standard_all"), pick(table, r, STANDARD)
        got, records_moved[r] = both_ways(new, old, pick(base, r, STANDARD))
        for w, x in got.items():
            ways.setdefault(w, {})[r] = x
        back[r], f["standard_all"][r] = what_comes_back(new, old), f1(new)
        lead.setdefault("with_the_limit", {})[r] = differences(pick(base, r, FIRST), pick(base, r, STANDARD))
        lead.setdefault("without_the_limit", {})[r] = differences(pick(table, r, FIRST), new)
    got = {w: over_regions(x) for w, x in ways.items()}
    each = {w: answer(*x[:3]) for w, x in got.items()}
    out |= {"regions_of_the_sample": len(regions), "f1": f,
            "standard_without_the_limit": {"answer": each["same_run"] if len(set(each.values())) == 1 else "open",
                                           **{w: {**x[3], "answer": each[w]} for w, x in got.items()}, "truth_records": records_moved,
                                           "comes_back": back, "comes_back_in_all": {k: sum(x[k] for x in back.values()) for k in next(iter(back.values()))}}}

    # rule 2: path-walk against the standard export, a description
    leads = {w: over_regions(x) for w, x in lead.items()}
    explained = leads["with_the_limit"][0] >= POINTS
    out["pathwalk_minus_standard"] = {**{w: x[3] for w, x in leads.items()}, "part_of_the_lead_that_the_limit_explains_percent":
                                      round(100 * (1 - leads["without_the_limit"][0] / leads["with_the_limit"][0])) if explained else
                                      "not said: path-walk is not 1 point ahead here"}

    # rule 3: HPRC's route, each region on its own and no answer
    table, out["mc_without_the_limit"] = read(mc_tables)[0], {}
    for r in (r for r in lists["mc_changes"] if r not in left_out):
        must(r in table, f"no table without the limit for HPRC's route in {r}")
        new, old = pick(table, r, "mc_all"), pick(table, r, HPRC)
        got, moved = both_ways(new, old, pick(base, r, HPRC))
        x = {w: {"mean": round(statistics.mean(v.values()), 2), "interval_over_people": [round(e, 2) for e in interval(list(v.values()))]} for w, v in got.items()}
        out["mc_without_the_limit"][r] = {"f1": {HPRC: f1(pick(base, r, HPRC)), "mc_all": f1(new)}, **x, "truth_records": moved, "comes_back": what_comes_back(new, old)}
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("panel")
    for x in ("vcf", "ref", "old", "out_vcf", "out_tsv", "out"):
        p.add_argument(x)
    p = sub.add_parser("verdict"); p.add_argument("out"); p.add_argument("--regions", required=True)
    for x in ("base", "standard_all", "mc_all"):
        p.add_argument("--" + x, nargs="+", required=True)
    p.add_argument("--left-out", nargs="+", default=[], type=lambda x: x.split("=", 1))
    a = ap.parse_args(argv)
    if a.cmd == "panel":
        got = panel(a.vcf, a.ref, a.old, a.out_vcf, a.out_tsv)
    else:
        with open(a.regions) as fh:
            got = verdict(json.load(fh), a.base, a.standard_all, a.mc_all, dict(a.left_out))
    with open(a.out, "w") as fh:
        json.dump(got, fh, indent=1)


if __name__ == "__main__":
    main()
