#!/usr/bin/env python3
"""The trial of smaller sites: what region_calls.py does not count, and the answer (docs/frontier/FRONTIER_DUPLICATED_REGIONS_SITES.md).

    region_cut_score.py large WORK SEGDUPS.bed OUT.json --panel NAME=SECOND.vcf... [--jobs N]
        Changes of 1 kb and more, by region_calls.py's tolerant rule: those that pathwalk_exact and mc find, those that each cut panel
        NAME finds, and those that it finds with its second file (region_cut.py compare). A change in that file counts as called where
        the genotypes of the uncut panel have it and the cut panel has not found it already. Totals only. WORK is the region's folder
        of region_calls.py.
    region_cut_score.py verdict OUT.json --regions region_cut_regions.json --main region_scores_main.json --panels panels.json
                         --base TABLE.tsv... [--NAME TABLE.tsv...] [--large REGION=LARGE.json...] [--left-out REGION=REASON...]
        The rules' answer from region_calls.py's tables: one scoring run with pathwalk_exact and mc, and one more for each new panel.
        NAME is cut100000, cut10000 or mc_cut10000. Every listed region needs a base table or a reason to be left out. A region whose
        cut panel is the same file (panels.json) has no table and a difference of 0. LARGE.json: the file of `large` for every region
        that is scored; without them no version is taken. Totals only.
"""
import argparse
import csv
import json
import os
import statistics
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import realistic  # noqa: E402
import region_calls  # noqa: E402
import region_score  # noqa: E402
from gene_benchmark.match import one_to_one  # noqa: E402
from heldout import read_vcf  # noqa: E402

FIRST, HPRC = "pathwalk_exact", "mc"
NEW = {"cut100000": (FIRST, "longer_than_100000"), "cut10000": (FIRST, "longer_than_10000"), "mc_cut10000": (HPRC, "longer_than_10000")}
VERSIONS = ("cut100000", "cut10000")   # A and B; the third panel is described only
LEAST = 1_000
WITH = " with the second file"
MIN_PEOPLE, BETTER, LOSS, BEHIND, ALIKE = 5, 1.0, 1.0, 1.0, 0.5   # people a region needs; the others are points of F1
TRADE = 2.0   # percentage points of the large changes that a version with its second file may find less than pathwalk_exact


# ---------------------------------------------------------------- large changes
def matched(truth, calls, zone):
    """Counter over (side, size, matched) for events of LEAST bases or more that lie in the zone."""
    pairs = one_to_one([(d, i, j) for i, x in enumerate(truth) for j, y in enumerate(calls)
                        for d in [region_calls.same_event(x, y)] if d is not None])
    out = Counter()
    for side, rows, hit in (("truth", truth, {i for i, _ in pairs}), ("calls", calls, {j for _, j in pairs})):
        out.update((side, region_calls.size_class(x.size), k in hit) for k, x in enumerate(rows) if x.size >= LEAST and zone(x))
    return out


def second_events(R, start, path, least):
    """The large changes of a second file, to look them up in a person's genotypes. Each is there as written and as region_calls.py's spell
    places it on its own, because spell can move a genotype's change to another copy of a repeat or leave it where it is."""
    out = []
    for _, p, ref, alts, _ in read_vcf(path):
        if abs(len(ref) - len(alts[0])) >= least:
            edit = p - start, p - start + len(ref), alts[0]
            out += region_calls.events(R, [[(p - start, ref, alts[0])], region_calls.spell(R, [edit], Counter())], least)
    return out


def with_second(cut, uncut, aside):
    """The cut panel's events, and those of the uncut panel that the second file has and the cut panel has not found itself."""
    near = lambda rows, others: [(d, i, j) for i, x in enumerate(rows) for j, y in enumerate(others)  # noqa: E731
                                 for d in [region_calls.same_event(x, y)] if d is not None]
    in_file = {i for _, i, _ in near(uncut, aside)}
    more = [x for i, x in enumerate(uncut) if i in in_file]
    there = {i for i, _ in one_to_one(near(more, cut))}
    return cut + [x for i, x in enumerate(more) if i not in there]


def large_of(d, person, aside, least):
    truth, bed = region_calls.truth_of(d, person)
    if not bed:
        return {}
    zone = lambda x: (realistic.inside(d.chrom, d.start + x.start, d.sd)  # noqa: E731
                      and any(s < d.start + x.start and d.start + x.end < e for _, s, e in bed))
    got = {}
    for a in (FIRST, HPRC, *aside):
        p = os.path.join(d.work, "geno", f"{person}_{a}.vcf")
        haps = [region_calls.spell(d.R, x, Counter()) for x in region_calls.chosen(p, d.start, Counter())] if os.path.exists(p) else []
        got[a] = region_calls.events(d.R, haps, least)
    for a, rows in aside.items():
        got[a + WITH] = with_second(got[a], got[NEW[a][0]], rows)
    t = region_calls.events(d.R, truth, least)
    return {a: matched(t, c, zone) for a, c in got.items()}


def large(work, segdups, second, jobs):
    d, total, least = region_calls.load(work, segdups, "truth/r"), defaultdict(Counter), int(LEAST * region_calls.SV_RULE["pctsize"])
    aside = {a: second_events(d.R, d.start, path, least) for a, path in second.items()}
    n = len(d.people)
    with ProcessPoolExecutor(jobs, mp_context=get_context("fork")) as pool:
        for one in pool.map(large_of, [d] * n, d.people, [aside] * n, [least] * n):
            for a, c in one.items():
                total[a].update(c)
    return {a: {side: {size: {"all": c[side, size, True] + c[side, size, False], "matched": c[side, size, True]}
                       for size in ("1 to 10 kb", "over 10 kb")} for side in ("truth", "calls")} for a, c in total.items()}


# ---------------------------------------------------------------- the rules
def read(tables):
    """({region: {arm: {person: (tp_truth, fn, tp_call, fp)}}}, {region: {person: truth records, counted without any call}})"""
    out, records = defaultdict(lambda: defaultdict(dict)), defaultdict(dict)
    for path in tables:
        with open(path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                region_score.must(r["person"] not in out[r["region"]][r["arm"]], f"a person is there twice: {r['region']}")
                out[r["region"]][r["arm"]][r["person"]] = tuple(int(r[k]) for k in ("tp_truth", "fn", "tp_call", "fp"))
                records[r["region"]][r["person"]] = int(r["truth_records"])
    return out, records


def interval(x, alpha=0.05):
    """(low, high) of the mean by Student's t."""
    m, half = statistics.mean(x), region_score.t_quantile(1 - alpha / 2, len(x) - 1) * statistics.stdev(x) / len(x) ** 0.5
    return m - half, m + half


def differences(mine, his):
    return {p: region_score.f1(*mine[p]) - region_score.f1(*his[p]) for p in his}


def better(by):
    """Rules 2 and 3 on {region: {person: difference}}. The interval over people has each person's mean distance from the regions' means."""
    means, people = {r: statistics.mean(x.values()) for r, x in by.items()}, defaultdict(list)
    for r, x in by.items():
        for p, v in x.items():
            people[p].append(v - means[r])
    m, own = statistics.mean(means.values()), [statistics.mean(x) for x in people.values()]
    low, high = (m - statistics.mean(own) + e for e in interval(own))
    clear = [r for r, x in by.items() if means[r] < -LOSS and interval(list(x.values()), 0.05 / len(by))[1] < 0]
    two = lambda x: [round(v, 2) for v in x]  # noqa: E731
    return {"mean": round(m, 2), "interval_over_people": two((low, high)), "median_region": round(statistics.median(means.values()), 2),
            "interval_over_regions": two(interval(list(means.values()))), "regions_with_a_gain_over_1_point": sum(v > LOSS for v in means.values()),
            "by_region": {r: round(v, 2) for r, v in means.items()},
            "regions_that_lose_more_than_1_point": sorted(r for r, v in means.items() if v < -LOSS), "clearly_worse": sorted(clear),
            "better": m >= BETTER and low > 0 and not clear}


def add_up(files):
    """The regions' files of `large`, added up: {panel: {side: {size: {"all", "matched"}}}}, and the versions that are a trade."""
    out = {}
    for path in files:
        with open(path) as fh:
            got = json.load(fh)
        for v, (arm, _) in NEW.items():   # a panel that is the uncut one here finds what the uncut one finds
            for a in (v, v + WITH):
                got.setdefault(a, got[arm])
        for a, sides in got.items():
            for side, sizes in sides.items():
                for size, x in sizes.items():
                    out.setdefault(a, {}).setdefault(side, {}).setdefault(size, Counter()).update(x)
    share = lambda a, size: 100 * out[a]["truth"][size]["matched"] / max(1, out[a]["truth"][size]["all"])  # noqa: E731
    trade = [v for v in VERSIONS if v + WITH in out and any(share(v + WITH, s) < share(FIRST, s) - TRADE for s in out[FIRST]["truth"])]
    return out, trade


def verdict(listed, main, panels, base_tables, new_tables, left_out=None, large_files=None):
    (base, records), left_out = read(base_tables), left_out or {}
    region_score.must(set(base) <= set(listed) and set(left_out) <= set(listed), "a region that is not on the list")
    region_score.must(not set(base) & set(left_out), "a region is left out and has a table")
    region_score.must(set(base) | set(left_out) == set(listed),
                      f"no table and no reason for {', '.join(sorted(set(listed) - set(base) - set(left_out)))}")
    who = {r: sorted(p for p in x[FIRST] if records[r][p] >= region_score.MIN_TRUTH) for r, x in base.items()}
    regions = sorted(r for r in base if len(who[r]) >= MIN_PEOPLE)
    old = {a: {r: {p: base[r][a][p] for p in who[r]} for r in regions} for a in (FIRST, HPRC)}
    mean_f1 = lambda x: {r: round(statistics.mean(region_score.f1(*c) for c in v.values()), 2) for r, v in x.items()}  # noqa: E731
    behind = [r for r in regions if main[r]["f1"][FIRST] - main[r]["f1"][HPRC] < -BEHIND]
    again = statistics.mean(statistics.mean(differences(old[FIRST][r], old[HPRC][r]).values()) for r in behind) if behind else 0
    left_out = {**left_out, **{r: f"fewer than {MIN_PEOPLE} people who count" for r in base if r not in regions}}
    rule_1 = {"regions": behind, "mean_against_hprc": round(again, 2), "the_loss_is_there_again": bool(behind) and again <= -BEHIND}
    out = {"regions": len(regions), "left_out": left_out, "people": {r: len(who[r]) for r in regions},
           "f1": {a: mean_f1(x) for a, x in old.items()},
           "rule_1": rule_1, "new": {}}
    for name, tables in new_tables.items():
        arm, key = NEW[name]
        table, first, strict, f, gone, gained, alike = read(tables)[0], {}, {}, {}, {}, {}, []
        for r in regions:
            if panels[r][arm][key]["same_file"]:
                region_score.must(r not in table, f"{r} has a table of {name}, although the panel is the same file")
                alike.append(r); first[r] = strict[r] = dict.fromkeys(who[r], 0.0); f[r] = old[arm][r]; gone[r] = gained[r] = 0
                continue
            region_score.must(r in table, f"{r} has no table of {name}")
            mine, his = ({p: table[r][a][p] for p in who[r]} for a in (name, arm))
            less = {p: sum(old[arm][r][p][:2]) - sum(mine[p][:2]) for p in who[r]}
            gone[r], gained[r], f[r] = sum(max(0, n) for n in less.values()), sum(max(0, -n) for n in less.values()), mine
            first[r] = differences(mine, his)
            # truth records that nobody was scored on because of the new panel: it has missed them all, the old one gets what it had
            strict[r] = differences({p: (c[0], c[1] + max(0, less[p]), *c[2:]) for p, c in mine.items()}, old[arm][r])
        a, b = better(first), better(strict)
        both = [x.pop("better") for x in (a, b)]
        out["new"][name] = {"against": arm, "better": all(both), "f1": mean_f1(f), "same_run": a,
                            "with_records_gone_as_missed": b, "same_panel": alike, "truth_records_gone": gone, "truth_records_gained": gained}
    trade = []
    if large_files:
        region_score.must(set(regions) <= set(large_files), f"no large changes for {', '.join(sorted(set(regions) - set(large_files)))}")
        for r in regions:
            with open(large_files[r]) as fh:
                rows = json.load(fh)
            for name in new_tables:
                arm, key = NEW[name]
                for row in (name, name + WITH):
                    region_score.must((row in rows) != panels[r][arm][key]["same_file"],
                                      f"{r}: the large changes must have a row '{row}' exactly where the panel is not the same file")
        out["large_changes"], trade = add_up([large_files[r] for r in regions])
        out["trade_and_no_improvement"] = trade
    good = [v for v in VERSIONS if v in out["new"] and out["new"][v]["better"] and v not in trade]
    if len(good) == 2:
        m = [out["new"][v]["same_run"]["mean"] for v in good]
        good = [good[0] if m[1] - m[0] <= ALIKE else good[1]]
    if not rule_1["the_loss_is_there_again"]:
        out["taken"] = "no answer: the loss is not there again"
    elif not large_files and good:
        out["taken"] = "undecided: the large changes were not counted"
    else:
        out["taken"] = good[0] if good else "none"
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("large"); p.add_argument("work"); p.add_argument("segdups"); p.add_argument("out")
    p.add_argument("--panel", nargs="+", required=True, type=lambda x: x.split("=", 1)); p.add_argument("--jobs", type=int, default=1)
    p = sub.add_parser("verdict"); p.add_argument("out")
    for n in ("regions", "main", "panels"):
        p.add_argument("--" + n, required=True)
    p.add_argument("--base", nargs="+", required=True)
    for n in ("large", "left-out"):
        p.add_argument("--" + n, nargs="+", default=[], type=lambda x: x.split("=", 1))
    for n in NEW:
        p.add_argument("--" + n, nargs="+", default=[])
    a = ap.parse_args(argv)
    if a.cmd == "large":
        got = large(a.work, a.segdups, dict(a.panel), a.jobs)
    else:
        listed, scores, panels = (json.load(open(x)) for x in (a.regions, a.main, a.panels))
        got = verdict(listed["regions"], scores["score"]["regions"], panels["regions"], a.base,
                      {n: getattr(a, n) for n in NEW if getattr(a, n)}, dict(a.left_out), dict(a.large))
    with open(a.out, "w") as fh:
        json.dump(got, fh, indent=1)


if __name__ == "__main__":
    main()
