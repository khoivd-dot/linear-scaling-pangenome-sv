#!/usr/bin/env python3
"""Scoring and study size of the duplicated-regions study (docs/frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md).

    region_score.py score TABLE.tsv REGION_SCREEN.json OUT.json
        TABLE.tsv has one row per region, person and arm: region, person, arm, status, truth_records, tp_truth, fn, tp_call, fp.
        truth_records is counted without any call (region_calls.py people) and alone decides whether a person counts in a region.
        status is "called", "failed" or "not_built". A failed run counts as no calls. "not_built" is for standard_keep alone: the region
        has no such panel, and is left out of that comparison only. OUT.json holds totals and nobody's name.
    region_score.py alone TABLE.tsv OUT.json
        For regions outside the draw, such as those with a disease gene: each region's gains with an interval over its people, which speaks
        for that region only, and the plain mean over the regions. Nothing is tested.
    region_score.py repeat FLAGGED.tsv SAME_PEOPLE.tsv REGION_SCREEN.json OUT.json
        The comparisons in the regions of the draw with the stretches that Flagger marks left out of the truth, beside the same people
        and regions with them. Described, not tested. Only regions with at least FEWEST people in both tables.
    region_score.py power OUT.json
        For several spreads between regions: the smallest mean gain that the study calls better with 90% power, and the chance of showing
        "no worse than HPRC's route" for several true differences.

Gains are differences of F1 in points (0.01 of F1). Standard library only.
"""
import csv
import functools
import json
import math
import statistics
import sys
from collections import Counter, defaultdict

ARMS = ("standard", "standard_keep", "pathwalk_exact", "mc")
FIRST = "pathwalk_exact"      # chosen on the development people
MAY_LACK, LEAST_BUILT = "standard_keep", 2 / 3   # its panel has a time limit; the share of each group's regions that must have it for a test
# tested in this order; the first one that is not shown ends the testing. mc, HPRC's route, is the main comparison
STEPS = (("mc", "no worse"), ("standard", "better"), ("standard_keep", "better"), ("mc", "better"))
ALPHA, MARGIN = 0.05, 1.0   # MARGIN points: the least mean gain called better, and the loss that "no worse" rules out
FEWEST = 5   # people behind any number that repeat gives, so that no number is about one or a few of them
MIN_TRUTH, MIN_PEOPLE = 20, 15   # truth records a person needs in a region, and such people a region needs


def must(ok, why):
    if not ok:
        raise SystemExit(f"region_score: {why}")


# ---------------------------------------------------------------- t distribution
def t_power(tc, df, shift, extra=0, least=-math.inf):
    """P(Z + shift > tc * sqrt(S^2 + extra), and > least), by Simpson's rule over S, the root of a chi-square over its df degrees
    of freedom. Without extra and least it is the power of a t test with noncentrality shift."""
    log_c = math.log(2) + df / 2 * math.log(df / 2) - math.lgamma(df / 2)
    top, n = 1 + 12 / math.sqrt(df), 2000
    total = 0.0
    for i in range(1, n + 1):
        s = top * i / n
        dens = math.exp(log_c + (df - 1) * math.log(s) - df * s * s / 2)
        total += dens * 0.5 * math.erfc((max(tc * math.sqrt(s * s + extra), least) - shift) / math.sqrt(2)) * (4 if i % 2 else 2 if i < n else 1)
    return total * top / n / 3


def solve(f, lo, hi):
    """The x in lo..hi where the rising function f crosses zero."""
    for _ in range(50):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if f(mid) >= 0 else (mid, hi)
    return hi


@functools.lru_cache(None)
def t_quantile(p, df):
    return solve(lambda x: 1 - t_power(x, df, 0) - p, 0, 200)


# ---------------------------------------------------------------- scoring
def f1(tp_truth, fn, tp_call, fp):
    recall = tp_truth / (tp_truth + fn) if tp_truth + fn else 0
    precision = tp_call / (tp_call + fp) if tp_call + fp else 0
    return 200 * recall * precision / (recall + precision) if recall + precision else 0.0


def read_table(path, names=ARMS):
    """{region: {person: {arm: F1 in points}}}; people with too few truth records in a region are left out of it."""
    cells, records = defaultdict(lambda: defaultdict(dict)), defaultdict(set)
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            c = [int(r[k]) for k in ("tp_truth", "fn", "tp_call", "fp")]
            must(r["arm"] in names and r["status"] in ("called", "failed", "not_built") and min(c) >= 0, f"bad row {r}")
            must(r["status"] != "not_built" or r["arm"] == MAY_LACK and not any(c), f"only {MAY_LACK} may be missing, and without counts: {r}")
            must(r["arm"] not in cells[r["region"]][r["person"]], f"two rows for {r['region']} {r['person']} {r['arm']}")
            must(r["status"] == "called" or c[0] == c[2] == c[3] == 0, f"a failed run with calls: {r}")
            records[r["region"], r["person"]].add(int(r["truth_records"]))
            cells[r["region"]][r["person"]][r["arm"]] = None if r["status"] == "not_built" else (c[0] + c[1], f1(*c))
    out = {}
    for region, people in cells.items():
        for person, arms in people.items():
            must(set(arms) == set(names), f"{region} {person}: an arm is missing; a failed run needs a row")
        lacks = {arms.get(MAY_LACK, 0) is None for arms in people.values()}
        must(len(lacks) == 1, f"{region}: {MAY_LACK} is not built for some people only")
        for person, arms in people.items():
            if lacks == {True}:
                del arms[MAY_LACK]
            must(len(records[region, person]) == len({n for n, _ in arms.values()}) == 1, f"{region} {person}: the arms were scored on different truth records")
        out[region] = {p: {a: v for a, (_, v) in arms.items()} for p, arms in people.items() if min(records[region, p]) >= MIN_TRUTH}
    return out


def verdict(gain, low, high):
    if low > 0 and gain >= MARGIN:
        return "better"
    if high < 0 and gain <= -MARGIN:
        return "worse"
    if low > -MARGIN:
        return "same within the margin" if high < MARGIN else "no worse"
    return "not settled"


def contrast(table, groups, sizes, first, second):
    """Mean gain of first over second in the drawn-from regions, every region of a group with equal weight, and its interval.

    The variance adds the spread of the region means within their group and the spread of the people's own means over the
    regions. The noise of single cells is in both, so the interval is a little too wide and not too narrow.
    """
    by_group, per_person = defaultdict(list), defaultdict(list)
    total = sum(sizes.values())
    for region, people in table.items():
        d = [arms[first] - arms[second] for arms in people.values()]
        by_group[groups[region]].append(statistics.mean(d))
        for p, arms in people.items():
            per_person[p].append(arms[first] - arms[second])
    must(set(by_group) == set(sizes) and all(len(v) > 1 for v in by_group.values()), "every group needs two regions or more")
    weight = {g: sizes[g] / total for g in sizes}
    mean = sum(weight[g] * statistics.mean(v) for g, v in by_group.items())
    df = sum(len(v) - 1 for v in by_group.values())
    var = sum(statistics.variance(v) * (len(v) - 1) for v in by_group.values()) / df
    people = [statistics.mean(v) for v in per_person.values()]
    se = math.sqrt(var * sum(weight[g] ** 2 / len(v) for g, v in by_group.items()) + statistics.variance(people) / len(people))
    half = t_quantile(1 - ALPHA / 2, df) * se
    means = [m for v in by_group.values() for m in v]
    return {"gain": round(mean, 2), "interval": [round(mean - half, 2), round(mean + half, 2)], "df": df,
            "sd_between_regions": round(math.sqrt(var), 2), "regions": len(means), "people": len(people),
            "regions_ahead": sum(m > 0 for m in means), "regions_behind": sum(m < 0 for m in means),
            "by_group": {g: round(statistics.mean(v), 2) for g, v in sorted(by_group.items())},
            "verdict": verdict(mean, mean - half, mean + half)}


def score(table, screen):
    draw = screen["draw"]
    groups = {r: g for g, rs in draw.items() for r in rs}
    sizes = {g: len(rs) for g, rs in draw.items()}
    must(set(table) <= set(groups), "a region outside the draw")
    few = sorted(r for r, people in table.items() if len(people) < MIN_PEOPLE)
    must(not few, f"fewer than {MIN_PEOPLE} people: {few}. Take the group's next region before any call is made")
    steps, going = [], True
    used = Counter(groups[r] for r in table)
    for other, claim in STEPS:
        has = {r: people for r, people in table.items() if all(other in arms for arms in people.values())}
        built = Counter(groups[r] for r in has)
        if len(has) < len(table) and any(built[g] < max(2, LEAST_BUILT * n) for g, n in used.items()):
            going = False
            steps.append({"against": other, "claim": claim, "tested": False, "shown": False, "regions": len(has),
                          "regions_without_this_panel": len(table) - len(has), "why_not": "too few regions have this panel"})
            continue
        c = contrast(has, groups, sizes, FIRST, other)
        if len(has) < len(table):
            c["regions_without_this_panel"] = len(table) - len(has)
            c["against_standard_in_the_same_regions"] = {k: v for k, v in contrast(has, groups, sizes, FIRST, "standard").items()
                                                         if k in ("gain", "interval")}
        shows = c["verdict"] == "better" or claim == "no worse" and c["verdict"] in ("no worse", "same within the margin")
        c.update({"against": other, "claim": claim, "tested": going, "shown": going and shows})
        going = c["shown"]
        steps.append(c)
    rows = {r: {"people": len(p), "group": groups[r],
                "f1": {a: round(statistics.mean(x[a] for x in p.values()), 2) for a in ARMS if a in next(iter(p.values()))}} for r, p in sorted(table.items())}
    # drawn before a region that was used, and not used itself: the development regions, and any that needs a written reason
    passed_over = [r for rs in draw.values() for i, r in enumerate(rs) if r not in table and any(x in table for x in rs[i + 1:])]
    return {"unit": "F1 in points; totals over people, nobody is named", "steps": steps, "passed_over": passed_over,
            "regions": rows}


def alone(table):
    out, gains = {}, defaultdict(list)
    for region, people in sorted(table.items()):
        must(len(people) >= MIN_PEOPLE, f"fewer than {MIN_PEOPLE} people: {region}")
        has = [a for a in ARMS if a in next(iter(people.values()))]
        out[region] = {"people": len(people), "f1": {a: round(statistics.mean(x[a] for x in people.values()), 2) for a in has}, "gain_over": {}}
        for a in has:
            if a != FIRST:
                d = [x[FIRST] - x[a] for x in people.values()]
                mean, half = statistics.mean(d), t_quantile(1 - ALPHA / 2, len(d) - 1) * statistics.stdev(d) / math.sqrt(len(d))
                out[region]["gain_over"][a] = {"gain": round(mean, 2), "interval": [round(mean - half, 2), round(mean + half, 2)]}
                gains[a].append(mean)
    return {"unit": "F1 in points; totals over people, nobody is named", "regions": out,
            "mean_over_the_regions": {a: {"gain": round(statistics.mean(v), 2), "regions": len(v)} for a, v in gains.items()}}


def repeat(flagged, same, screen, pairs=None):
    """pairs: {name in the output: (first panel, second panel)}; without it, FIRST against every panel of STEPS."""
    pairs = pairs or {a: (FIRST, a) for a, _ in STEPS}
    groups = {r: g for g, rs in screen["draw"].items() for r in rs}
    sizes = {g: len(rs) for g, rs in screen["draw"].items()}
    both = {r: set(flagged[r]) & set(same[r]) for r in set(flagged) & set(same) & set(groups)}
    both = {r: people for r, people in both.items() if len(people) >= FEWEST}
    out = {}
    for other, two in pairs.items():
        cut = [{r: {p: t[r][p] for p in people} for r, people in both.items() if all(set(two) <= set(t[r][p]) for t in (flagged, same) for p in people)}
               for t in (flagged, same)]
        if {g: sum(groups[r] == g for r in cut[0]) >= 2 for g in sizes} != dict.fromkeys(sizes, True):
            out[other] = {"why_not": f"a group has fewer than two regions with {FEWEST} people", "regions": len(cut[0])}
            continue
        a, b = (contrast(t, groups, sizes, *two) for t in cut)
        out[other] = {"regions": a["regions"], "people": a["people"], "people_in_a_region": [f(map(len, cut[0].values())) for f in (min, max)],
                      "without_marked_stretches": {k: a[k] for k in ("gain", "interval")},
                      "with_them": {k: b[k] for k in ("gain", "interval")}, "sign_changes": a["gain"] * b["gain"] < 0}
    return {"unit": "F1 in points; totals over people, nobody is named", "tested": False, "against": out}


# ---------------------------------------------------------------- study size
def expected_error(regions, people, between, within, sizes):
    """(standard error of the mean gain, t for the interval, degrees of freedom, what the people's spread adds to the interval's
    variance in contrast(), as a share of the true variance); regions are split evenly over the groups."""
    df = regions - len(sizes)
    share = sum((s / sum(sizes)) ** 2 for s in sizes) / (regions // len(sizes))
    var = (between ** 2 + within ** 2 / people) * share
    return math.sqrt(var), t_quantile(1 - ALPHA / 2, df), df, within ** 2 / (people * regions) / var


def smallest(regions, people, between, within, sizes, power=0.9):
    """Smallest true mean gain that verdict() calls better with the given power."""
    se, tc, df, extra = expected_error(regions, people, between, within, sizes)
    return se * solve(lambda x: t_power(tc, df, x, extra, MARGIN / se) - power, 0, 60)


def chance_no_worse(regions, people, between, within, sizes, true):
    """Chance that the interval lies above -MARGIN when the true mean gain is `true`."""
    se, tc, df, extra = expected_error(regions, people, between, within, sizes)
    return t_power(tc, df, (true + MARGIN) / se, extra)


def study_size(sizes):
    return {"what": f"Smallest true mean F1 gain, in points, called better with 90% power (two-sided 5%, interval above zero and a mean of at least {MARGIN:g})",
            "sd_between_people_in_one_region": [3.7, 8.0, 12.0], "regions_in_the_draw": sizes,
            "table": [{"regions": r, "people": p, "sd_between_regions": b,
                       "smallest_gain": [round(smallest(r, p, b, w, sizes), 1) for w in (3.7, 8.0, 12.0)]}
                      for p in (25, 50) for r in (9, 18, 30, 45) for b in (0, 2, 4, 6, 8, 10)],
            "no_worse": {"what": f"Chance of showing that path-walk is no worse than HPRC's route (interval above -{MARGIN:g}), 50 people",
                         "true_difference": [0.5, 0.0, -0.5, -1.0], "sd_between_people_in_one_region": 3.7,
                         "table": [{"regions": r, "sd_between_regions": b,
                                    "chance": [round(chance_no_worse(r, 50, b, 3.7, sizes, d), 3) for d in (0.5, 0.0, -0.5, -1.0)]}
                                   for r in (18, 30, 45) for b in (0, 0.5, 1, 1.5, 2, 3, 4)]}}


def main(argv):
    must(argv and argv[0] in ("score", "alone", "repeat", "power") and len(argv) == {"score": 4, "alone": 3, "repeat": 5, "power": 2}[argv[0]], __doc__)
    if argv[0] == "score":
        out = score(read_table(argv[1]), json.load(open(argv[2])))
    elif argv[0] == "alone":
        out = alone(read_table(argv[1]))
    elif argv[0] == "repeat":
        out = repeat(read_table(argv[1]), read_table(argv[2]), json.load(open(argv[3])))
    else:
        out = study_size([35, 44, 63])
    with open(argv[-1], "w") as fh:
        json.dump(out, fh, indent=1)
        fh.write("\n")


if __name__ == "__main__":
    main(sys.argv[1:])
