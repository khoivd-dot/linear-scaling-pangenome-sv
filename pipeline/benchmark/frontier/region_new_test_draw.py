#!/usr/bin/env python3
"""The regions of the test on unused people and regions, in the order in which they are taken (FRONTIER_DUPLICATED_REGIONS_NEW_TEST.md).

    region_new_test_draw.py [RESULTS_DIR] > docs/results/region_new_test_regions.json

Inside each group the names are sorted and shuffled once with seed 42, the project's usual one; no other was tried. The first 30 and 45 are drawn, the
rest are spares in this order. Reads the published result files only: no panel, person, truth or score.
"""
import json
import os
import random
import sys

from region_new_test_size import HARD, left

SEED, WANTED = 42, {"40 to 60%": 30, "60% or more": 45}
PAIR = {"chr10:36840102-37202237", "chr10:37389295-37721721"}   # their windows share 10.6 kb: the later one in the order is left out


def draw(pool, wanted=WANTED, pair=PAIR):
    """{group: {pool, drawn, spares, left_out}} from {group: names}"""
    out = {}
    for g, k in wanted.items():
        order = sorted(pool[g])
        random.Random(SEED).shuffle(order)
        out_of = [x for x in order if x in pair][1:]
        order = [x for x in order if x not in out_of]
        out[g] = {"pool": len(pool[g]), "drawn": order[:k], "spares": order[k:], "left_out": out_of}
    return out


def main(results):
    def load(name):
        with open(os.path.join(results, name + ".json")) as fh:
            return json.load(fh)
    further = {"draw": load("region_further_regions")["draw"], "checked": load("region_people_further")["regions"]}
    there = left(load("region_people_all"), further, load("region_screen"), load("region_main_regions"))
    pool = {g: a + b for g, (a, b) in there.items()}
    json.dump({"status": "Drawn on 27 December 2026. The test was approved on 28 December 2026, before anything was built, read or scored for it.", "seed": SEED,
               "tested": draw(pool), "described_only": {HARD: sorted(pool[HARD])}}, sys.stdout, indent=1)
    print()


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../docs/results"))
