"""Duplicated-regions study: the pre-written comparison and its study size, on invented numbers."""
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "pipeline/benchmark/frontier"))
import region_score as rs  # noqa: E402

SIZES = {"a": 1, "b": 1}
SCREEN = {"draw": {"a": ["a0", "a1", "a2"], "b": ["b0", "b1", "b2"]}}


def table(gains, people=20):
    """{region: gain of path-walk over (standard, without the limit, mc)}, the same for everyone."""
    return {r: {p: dict(zip(rs.ARMS, (50, 50 + g[0] - g[1], 50 + g[0], 50 + g[0] - g[2]))) for p in range(people)}
            for r, g in gains.items()}


def test_t_distribution_against_printed_tables():
    assert [round(rs.t_quantile(0.975, df), 3) for df in (2, 6, 27)] == [4.303, 2.447, 2.052]
    assert rs.t_power(1.96, 10_000, 1.96) == pytest.approx(0.5, abs=0.001)


def test_the_region_is_the_unit_and_not_the_person():
    gains = {"a1": (4, 4, 4), "a2": (6, 6, 6), "b1": (8, 8, 8), "b2": (10, 10, 10)}
    c = [rs.contrast(table(gains, n), dict(a1="a", a2="a", b1="b", b2="b"), SIZES, "pathwalk", "standard") for n in (20, 2000)]
    assert c[0]["interval"] == c[1]["interval"]          # more people do not narrow it when the regions differ
    # variance 2 in both groups, weights 1/2, two regions each: se = sqrt(2 * (1/4/2 + 1/4/2)), t(2) = 4.303
    assert (c[0]["gain"], c[0]["interval"], c[0]["df"]) == (7, [round(7 - 4.303 * 0.5 ** 0.5, 2), round(7 + 4.303 * 0.5 ** 0.5, 2)], 2)


def test_a_group_counts_by_its_size_in_the_draw():
    gains = {"a1": (0, 0, 0), "a2": (0, 0, 0), "b1": (4, 4, 4), "b2": (4, 4, 4)}
    assert rs.contrast(table(gains), dict(a1="a", a2="a", b1="b", b2="b"), {"a": 1, "b": 3}, "pathwalk", "standard")["gain"] == 3


def test_testing_stops_at_the_first_step_that_is_not_shown():
    gains = {"a1": (5, 0, 5), "a2": (5.1, 0, 5), "b1": (5, 0, 5), "b2": (5.1, 0, 5)}
    out = rs.score(table(gains), SCREEN)
    assert [(s["against"], s["tested"], s["shown"]) for s in out["steps"]] == [
        ("standard", True, True), ("standard_keep", True, False), ("mc", False, False)]
    assert out["passed_over"] == ["a0", "b0"]


def test_a_gain_below_one_point_is_not_shown():
    gains = {r: (0.9, 0.9, 0.9) for r in ("a1", "a2", "b1", "b2")}
    first = rs.score(table(gains), SCREEN)["steps"][0]
    assert first["interval"][0] > 0 and not first["shown"]


def write(path, rows):
    path.write_text("region\tperson\tarm\tstatus\ttp_truth\tfn\ttp_call\tfp\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))
    return path


def test_a_failed_run_counts_as_no_calls_and_a_missing_one_stops(tmp_path):
    good = [("a1", "p", a, "called", 80, 20, 80, 20) for a in rs.ARMS[1:]]
    failed = ("a1", "p", "standard", "failed", 0, 100, 0, 0)
    assert rs.read_table(write(tmp_path / "t", [*good, failed]))["a1"]["p"] == {
        "standard": 0, "standard_keep": pytest.approx(80), "pathwalk": pytest.approx(80), "mc": pytest.approx(80)}
    for bad in ([], [("a1", "p", "standard", "called", 80, 10, 80, 20)], [failed, failed]):
        with pytest.raises(SystemExit):
            rs.read_table(write(tmp_path / "t", good + bad))
    few = [("a1", "p", a, "called", 10, 5, 10, 5) for a in rs.ARMS]
    assert rs.read_table(write(tmp_path / "t", few))["a1"] == {}


def test_too_few_people_in_a_region_stops_the_scoring():
    with pytest.raises(SystemExit, match="fewer than 20"):
        rs.score(table({r: (1, 1, 1) for r in ("a1", "a2", "b1", "b2")}, 19), SCREEN)


def test_the_committed_study_size_is_what_the_code_gives():
    saved = json.loads((ROOT / "docs/results/region_study_size.json").read_text())
    row = next(r for r in saved["table"] if (r["regions"], r["people"], r["sd_between_regions"]) == (9, 50, 4))
    sizes = saved["regions_in_the_draw"]
    assert row["smallest_gain"][0] == round(rs.smallest(9, 50, 4, 3.7, sizes), 1)
    draw = json.loads((ROOT / "docs/results/region_screen.json").read_text())["draw"]
    assert sizes == [len(v) for v in draw.values()]
