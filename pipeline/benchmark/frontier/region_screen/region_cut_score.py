#!/usr/bin/env python3
"""The trial of smaller sites: what region_calls.py does not count, and the answer (docs/frontier/FRONTIER_DUPLICATED_REGIONS_SITES.md).

    region_cut_score.py large WORK SEGDUPS.bed OUT.json --panel NAME=SECOND.vcf... [--jobs N]
        Changes of 1 kb and more, by region_calls.py's tolerant rule: those that pathwalk_exact finds, those that each cut panel NAME
        finds, and those that it finds with its second file (region_cut.py compare). A change in that file counts as called where
        pathwalk_exact's genotypes have it. Totals only. WORK is the region's folder of region_calls.py.
    region_cut_score.py verdict OUT.json --main region_scores_main.json --panels panels.json --base TABLE.tsv... [--NAME TABLE.tsv...]
                         [--large LARGE.json...]
        The rules' answer from region_calls.py's tables: one scoring run with pathwalk_exact and mc, and one more for each new panel.
        NAME is cut100000, cut10000 or mc_cut10000. A region whose cut panel is the same file (panels.json) has no table and a
        difference of 0. LARGE.json: the files of `large` for every region. Without tables of a version nothing is said about it. Totals only.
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


def large_of(d, person, second):
    truth, bed = region_calls.truth_of(d, person)
    if not bed:
        return {}
    least = int(LEAST * region_calls.SV_RULE["pctsize"])
    zone = lambda x: (realistic.inside(d.chrom, d.start + x.start, d.sd)  # noqa: E731
                      and any(s < d.start + x.start and d.start + x.end < e for _, s, e in bed))
    got = {}
    for a in (FIRST, *second):
        p = os.path.join(d.work, "geno", f"{person}_{a}.vcf")
        haps = [region_calls.spell(d.R, x, Counter()) for x in region_calls.chosen(p, d.start, Counter())] if os.path.exists(p) else []
        got[a] = region_calls.events(d.R, haps, least)
    for a, path in second.items():
        aside = region_calls.events(d.R, [[(p - d.start, ref, alts[0])] for _, p, ref, alts, _ in read_vcf(path)], least)
        got[a + WITH] = got[a] + [x for x in got[FIRST] if any(region_calls.same_event(x, y) is not None for y in aside)]
    t = region_calls.events(d.R, truth, least)
    return {a: matched(t, c, zone) for a, c in got.items()}


def large(work, segdups, second, jobs):
    d, total = region_calls.load(work, segdups, "truth/r"), defaultdict(Counter)
    with ProcessPoolExecutor(jobs, mp_context=get_context("fork")) as pool:
        for one in pool.map(large_of, [d] * len(d.people), d.people, [second] * len(d.people)):
            for a, c in one.items():
                total[a].update(c)
    return {a: {side: {size: {"all": c[side, size, True] + c[side, size, False], "matched": c[side, size, True]}
                       for size in ("1 to 10 kb", "over 10 kb")} for side in ("truth", "calls")} for a, c in total.items()}


# ---------------------------------------------------------------- the rules
def read(tables):
    """{region: {arm: {person: (tp_truth, fn, tp_call, fp)}}}"""
    out = defaultdict(lambda: defaultdict(dict))
    for path in tables:
        with open(path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                region_score.must(r["person"] not in out[r["region"]][r["arm"]], f"a person is there twice: {r['region']}")
                out[r["region"]][r["arm"]][r["person"]] = tuple(int(r[k]) for k in ("tp_truth", "fn", "tp_call", "fp"))
    return out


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
        for v in VERSIONS:   # a version whose panel is the uncut one here finds what pathwalk_exact finds
            for a in (v, v + WITH):
                got.setdefault(a, got[FIRST])
        for a, sides in got.items():
            for side, sizes in sides.items():
                for size, x in sizes.items():
                    out.setdefault(a, {}).setdefault(side, {}).setdefault(size, Counter()).update(x)
    share = lambda a, size: 100 * out[a]["truth"][size]["matched"] / max(1, out[a]["truth"][size]["all"])  # noqa: E731
    trade = [v for v in VERSIONS if v + WITH in out and any(share(v + WITH, s) < share(FIRST, s) - TRADE for s in out[FIRST]["truth"])]
    return out, trade


def verdict(main, panels, base_tables, new_tables):
    base = read(base_tables)
    who = {r: sorted(p for p, c in x[FIRST].items() if c[0] + c[1] >= region_score.MIN_TRUTH) for r, x in base.items()}
    regions = sorted(r for r in base if len(who[r]) >= MIN_PEOPLE)
    old = {a: {r: {p: base[r][a][p] for p in who[r]} for r in regions} for a in (FIRST, HPRC)}
    mean_f1 = lambda x: {r: round(statistics.mean(region_score.f1(*c) for c in v.values()), 2) for r, v in x.items()}  # noqa: E731
    behind = [r for r in regions if main[r]["f1"][FIRST] - main[r]["f1"][HPRC] < -BEHIND]
    again = statistics.mean(statistics.mean(differences(old[FIRST][r], old[HPRC][r]).values()) for r in behind) if behind else 0
    out = {"regions": len(regions), "left_out_for_too_few_people": sorted(set(base) - set(regions)), "people": {r: len(who[r]) for r in regions},
           "f1": {a: mean_f1(x) for a, x in old.items()},
           "rule_1": {"regions": behind, "mean_against_hprc": round(again, 2), "the_loss_is_there_again": bool(behind) and again <= -BEHIND}, "new": {}}
    for name, tables in new_tables.items():
        arm, key = NEW[name]
        table, first, strict, f, gone, gained, alike = read(tables), {}, {}, {}, {}, {}, []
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
    good = [v for v in VERSIONS if v in out["new"] and out["new"][v]["better"]] if out["rule_1"]["the_loss_is_there_again"] else []
    if len(good) == 2:
        m = [out["new"][v]["same_run"]["mean"] for v in good]
        good = [good[0] if m[1] - m[0] <= ALIKE else good[1]]
    out["taken"] = good[0] if good else None
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("large"); p.add_argument("work"); p.add_argument("segdups"); p.add_argument("out")
    p.add_argument("--panel", nargs="+", required=True, type=lambda x: x.split("=", 1)); p.add_argument("--jobs", type=int, default=1)
    p = sub.add_parser("verdict"); p.add_argument("out"); p.add_argument("--main", required=True); p.add_argument("--panels", required=True)
    p.add_argument("--base", nargs="+", required=True); p.add_argument("--large", nargs="+", default=[])
    for n in NEW:
        p.add_argument("--" + n, nargs="+", default=[])
    a = ap.parse_args(argv)
    if a.cmd == "large":
        got = large(a.work, a.segdups, dict(a.panel), a.jobs)
    else:
        with open(a.main) as fm, open(a.panels) as fp:
            got = verdict(json.load(fm)["score"]["regions"], json.load(fp)["regions"], a.base, {n: getattr(a, n) for n in NEW if getattr(a, n)})
        if a.large:
            got["large_changes"], got["trade_and_no_improvement"] = add_up(a.large)
    with open(a.out, "w") as fh:
        json.dump(got, fh, indent=1)


if __name__ == "__main__":
    main()
