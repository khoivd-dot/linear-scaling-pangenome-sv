#!/usr/bin/env python3
"""Regions and chances for a test on unused people and regions (docs/frontier/FRONTIER_DUPLICATED_REGIONS_NEW_TEST.md).

    region_new_test_size.py [RESULTS_DIR] > docs/results/region_new_test_size.json

Regions left: those that pass the check of the panel people, without the main test's, the first of each group (development) and the ones that
failed on the truth. Chances: old regions are drawn again inside their group, with the values of version B where the trial has them, or regions
follow a normal distribution. Both use the interval of region_score.py. Reads the published result files only.
"""
import json
import math
import os
import random
import statistics
import sys

import region_score

HARD, *TESTED = ("20 to 40%", "40 to 60%", "60% or more")
SIZES = ((25, 40), (30, 45), (30, 55))
PEOPLE, WITHIN, DRAWS = 25, 3.7, 4000   # WITHIN: points between people inside a region, measured in the main test


def left(first, further, screen, main):
    """{group: [regions left in the first draw, further regions that pass]}"""
    used = {x for v in main["random"].values() for x in v} | set(main["with_a_disease_gene"]) | {v[0] for v in screen["draw"].values()}
    used |= {x for x, v in main["judged"].items() if not v["passes"]}
    return {g: [[x for x in v if first["regions"][x]["passes"] and x not in used],
                [x for x in further["draw"][g] if further["checked"][x]["passes"]]] for g, v in screen["draw"].items()}


def answer(m, h):
    return {"no worse": m - h > -region_score.MARGIN, "better": m - h > 0 and m >= region_score.MARGIN,
            "worse by over 1 point": m + h < -region_score.MARGIN}


def half(variance, w, n, t):
    return t * math.sqrt(variance * sum(w[g] ** 2 / k for g, k in n.items()) + WITHIN ** 2 / PEOPLE / sum(n.values()))


def percent(rows):
    return {k: round(100 * statistics.mean(x[k] for x in rows)) for k in rows[0]}


def as_the_old(by, w, n, rng, shift=0.0):
    """How often each answer comes if new regions are like the old ones, moved by `shift` points."""
    t, rows, noise = region_score.t_quantile(0.975, sum(n.values()) - len(n)), [], WITHIN / math.sqrt(PEOPLE * sum(n.values()))
    for _ in range(DRAWS):
        s = {g: rng.choices(by[g], k=k) for g, k in n.items()}
        m = shift + sum(w[g] * statistics.mean(v) for g, v in s.items()) + rng.gauss(0, noise)
        var = sum((len(v) - 1) * statistics.variance(v) for v in s.values()) / (sum(n.values()) - len(n))
        h = half(var, w, n, t)
        rows.append({**answer(m, h), "above zero": m - h > 0})
    return percent(rows)


def normal(spread, true, w, n, rng):
    df = sum(n.values()) - len(n)
    t, rows, se = region_score.t_quantile(0.975, df), [], half(spread ** 2, w, n, 1)
    for _ in range(5 * DRAWS):
        rows.append(answer(true + rng.gauss(0, se), half(spread ** 2 * rng.gammavariate(df / 2, 2 / df), w, n, t)))
    return percent(rows)


def main(results):
    def load(name):
        with open(os.path.join(results, name + ".json")) as fh:
            return json.load(fh)
    main_regions, scores, trial = load("region_main_regions"), load("region_scores_main")["score"]["regions"], load("region_cut_development")
    further = {"draw": load("region_further_regions")["draw"], "checked": load("region_people_further")["regions"]}
    there = left(load("region_people_all"), further, load("region_screen"), main_regions)
    pool = {g: len(a) + len(b) for g, (a, b) in there.items()}
    w = {g: pool[g] / sum(pool[x] for x in TESTED) for g in TESTED}
    old = {x: scores[x]["f1"] for v in main_regions["random"].values() for x in v}
    b, c, f = trial["new"]["cut10000"]["f1"], trial["new"]["mc_cut10000"]["f1"], trial["f1"]
    gains = {"path-walk minus HPRC's route, both with the step": {x: b[x] - c[x] if x in b else v["pathwalk_exact"] - v["mc"] for x, v in old.items()},
             "path-walk with the step minus without": {x: b[x] - f["pathwalk_exact"][x] if x in b else 0 for x in old},
             "HPRC's route with the step minus without": {x: c[x] - f["mc"][x] if x in b else 0 for x in old}}
    out, rng = {"schema_version": "1", "regions_left": {g: {"first draw": len(a), "further": len(b), "together": pool[g]} for g, (a, b) in there.items()},
                "weights": {g: round(v, 3) for g, v in w.items()}, "percent_if_new_regions_are_like_the_old": {}, "percent_if_normal_30_and_45_regions": {},
                "percent_above_zero_when_the_truth_is_zero_30_and_45_regions": {}}, random.Random(42)
    for q, d in gains.items():
        by = {g: [d[x] for x in old if scores[x]["group"] == g] for g in pool}
        out["percent_if_new_regions_are_like_the_old"][q] = {
            "by_group": {g: {"mean": round(statistics.mean(v), 2), "sd": round(statistics.stdev(v), 2)} for g, v in by.items()},
            **{f"{n[0]} and {n[1]} regions": as_the_old(by, w, dict(zip(TESTED, n)), rng) for n in SIZES}}
        # the same shape and its mirror image, moved to a true mean of zero
        for name, side in (("few large gains", 1), ("few large losses", -1)):
            shape = {g: [side * x for x in by[g]] for g in TESTED}
            zero = -sum(w[g] * statistics.mean(v) for g, v in shape.items())
            out["percent_above_zero_when_the_truth_is_zero_30_and_45_regions"].setdefault(q, {})[name] = as_the_old(
                shape, w, dict(zip(TESTED, SIZES[1])), rng, zero)["above zero"]
    for spread in (2, 3, 4):
        out["percent_if_normal_30_and_45_regions"][f"spread {spread}"] = {
            f"true difference {true}": normal(spread, true, w, dict(zip(TESTED, SIZES[1])), rng) for true in (-1.5, -1, -0.5, 0, 0.5)}
    json.dump(out, sys.stdout, indent=1)
    print()


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../docs/results"))
