#!/usr/bin/env python3
"""The answer of the test on unused people and regions (docs/frontier/FRONTIER_DUPLICATED_REGIONS_NEW_TEST.md).

    region_new_test_score.py TABLE.tsv OUT.json --regions region_new_test_regions.json --screen region_screen.json --list FINAL.txt
                             [--same SAME.tsv] [--left-out REGION=REASON...] [--flagged FLAGGED.tsv SAME_PEOPLE.tsv]
                             [--large REGION=LARGE.json...]
        TABLE.tsv: the rows of `region_calls.py score` for all regions, one run with the four panels of ARMS.
        --screen: its draw says which regions belong to the first draw. FINAL.txt: the final list, regions tested and described.
        SAME.tsv: region and panel (cut10000 or mc_cut10000) where the step changes nothing. Such a panel has no rows of its own and gets
        those of the panel without the step. Every region of the list needs rows or a reason to be left out.
        Described only: the two tables of `region_score.py repeat`, and the files of `region_cut_score.py large`.
        OUT.json holds totals and nobody's name.
"""
import argparse
import csv
import json
import os
import statistics
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "region_screen")]
import region_cut_score as rcs  # noqa: E402
from region_score import FEWEST, MIN_PEOPLE, contrast, must, read_table, repeat  # noqa: E402

ARMS = ("pathwalk_exact", "cut10000", "mc", "mc_cut10000")
WITHOUT = {"cut10000": "pathwalk_exact", "mc_cut10000": "mc"}     # the same panel without the step
# tested in this order; the first one that is not shown ends the testing
STEPS = (("cut10000", "mc_cut10000", "no worse"), ("cut10000", "pathwalk_exact", "better"), ("mc_cut10000", "mc", "better"),
         ("cut10000", "mc_cut10000", "better"))
LOSS, MOST_LEFT_OUT = 1.0, 0.1     # points of F1 from which a region that loses is named; the share of tested regions that may have no score


def filled(path, same):
    """The table with the rows of every panel that is the same file as the one without the step."""
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    there = {(r["region"], r["arm"]) for r in rows}
    must(not same & there, f"rows of a panel that is said to be the same file: {sorted(same & there)}")
    rows += [{**r, "arm": new} for r in rows for new, old in WITHOUT.items() if r["arm"] == old and (r["region"], new) in same]
    with tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False) as fh:
        w = csv.DictWriter(fh, rows[0], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    try:
        return read_table(fh.name, ARMS)
    finally:
        os.unlink(fh.name)


def means(people):
    return {a: round(statistics.mean(x[a] for x in people.values()), 2) for a in ARMS}


def drawn_from(listed):
    return {g: x["drawn"] + x["spares"] + x["left_out"] for g, x in listed["tested"].items()}


def score(table, listed, first, final, left_out):
    """first: the regions of the first draw, all of which have a protein-coding gene."""
    draw = drawn_from(listed)
    groups, sizes = {r: g for g, rs in draw.items() for r in rs}, {g: len(rs) for g, rs in draw.items()}
    hard = {r: g for g, rs in listed["described_only"].items() for r in rs}
    must(sizes == {g: x["pool"] for g, x in listed["tested"].items()}, "the list does not hold every region of the pool")
    must(len(final) == len(set(final)) and set(final) <= set(groups) | set(hard), "the final list has a region twice, or one that was not drawn")
    must(not set(table) & set(left_out) and set(table) | set(left_out) == set(final), "every region of the final list needs rows or a reason, and no other has any")
    tested = {r: people for r, people in table.items() if r in groups}
    n = sum(r in groups for r in final)
    must(n - len(tested) <= MOST_LEFT_OUT * n, "more than one tested region in ten has no score: nothing is scored, and Khoa hears first")
    few = sorted(r for r, people in tested.items() if len(people) < MIN_PEOPLE)
    must(not few, f"fewer than {MIN_PEOPLE} people: {few}")
    steps, going = [], True
    for a, b, claim in STEPS:
        c = contrast(tested, groups, sizes, a, b)
        gains = {r: statistics.mean(x[a] - x[b] for x in people.values()) for r, people in tested.items()}
        shows = c["verdict"] == "better" or claim == "no worse" and c["verdict"] in ("no worse", "same within the margin")
        kinds = {}
        for kind, rs in (("first draw", first & set(tested)), ("further regions", set(tested) - first)):
            if all(sum(groups[r] == g for r in rs) > 1 for g in sizes):
                x = contrast({r: tested[r] for r in rs}, groups, sizes, a, b)
                kinds[kind] = {k: x[k] for k in ("gain", "interval", "regions")}
        steps.append({"panel": a, "against": b, "claim": claim, "tested": going, "shown": going and shows, **c,
                      "median_region": round(statistics.median(gains.values()), 2),
                      "regions_that_lose_more_than_1_point": {r: round(v, 2) for r, v in sorted(gains.items(), key=lambda x: x[1]) if v < -LOSS},
                      "described_by_kind": kinds})
        going = steps[-1]["shown"]
    return {"unit": "F1 in points; totals over people, nobody is named", "steps": steps, "left_out": left_out,
            "regions": {r: {"people": len(p), "group": groups[r], "f1": means(p)} for r, p in sorted(tested.items())},
            "described_only": {r: {"people": len(p), "group": hard[r], "f1": means(p)} if len(p) >= FEWEST else
                               {"people": f"fewer than {FEWEST}"} for r, p in sorted(table.items()) if r in hard}}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    pair = lambda x: x.split("=", 1)  # noqa: E731
    ap.add_argument("table"); ap.add_argument("out"); ap.add_argument("--regions", required=True); ap.add_argument("--list", required=True)
    ap.add_argument("--screen", required=True)
    ap.add_argument("--same"); ap.add_argument("--left-out", nargs="+", default=[], type=pair)
    ap.add_argument("--flagged", nargs=2); ap.add_argument("--large", nargs="+", default=[], type=pair)
    a = ap.parse_args(argv)
    with open(a.regions) as fh:
        listed = json.load(fh)
    with open(a.screen) as fh:
        first = {r for rs in json.load(fh)["draw"].values() for r in rs}
    with open(a.list) as fh:
        final = fh.read().split()
    same = set()
    if a.same:
        with open(a.same) as fh:
            same = {tuple(x.split()) for x in fh}
    must({arm for _, arm in same} <= set(WITHOUT), "only a panel with the step can be the same file as another")
    out = score(filled(a.table, same), listed, first, final, dict(a.left_out))
    if a.flagged:
        pairs = {f"{x} against {y}": (x, y) for x, y, _ in STEPS}
        tables = []
        for path in a.flagged:
            with open(path) as fh:
                there = {r["region"] for r in csv.DictReader(fh, delimiter="\t")}
            tables.append(filled(path, {(r, arm) for r, arm in same if r in there}))
        out["without_marked_stretches"] = repeat(*tables, {"draw": drawn_from(listed)}, pairs)
    if a.large:
        files = dict(a.large)
        must(set(files) == set(out["regions"]), "the large changes are counted for every tested region and no other")
        out["large_changes"] = {k: v for k, v in rcs.add_up(files.values())[0].items() if k.removesuffix(rcs.WITH) in ARMS}
    with open(a.out, "w") as fh:
        json.dump(out, fh, indent=1)
        fh.write("\n")


if __name__ == "__main__":
    main()
