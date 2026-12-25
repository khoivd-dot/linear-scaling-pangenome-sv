"""Duplicated-regions study: the pre-written comparison and its study size, on invented numbers."""
import json
import random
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
    c = [rs.contrast(table(gains, n), dict(a1="a", a2="a", b1="b", b2="b"), SIZES, rs.FIRST, "standard") for n in (20, 2000)]
    assert c[0]["interval"] == c[1]["interval"]          # more people do not narrow it when the regions differ
    # variance 2 in both groups, weights 1/2, two regions each: se = sqrt(2 * (1/4/2 + 1/4/2)), t(2) = 4.303
    assert (c[0]["gain"], c[0]["interval"], c[0]["df"]) == (7, [round(7 - 4.303 * 0.5 ** 0.5, 2), round(7 + 4.303 * 0.5 ** 0.5, 2)], 2)


def test_a_group_counts_by_its_size_in_the_draw():
    gains = {"a1": (0, 0, 0), "a2": (0, 0, 0), "b1": (4, 4, 4), "b2": (4, 4, 4)}
    assert rs.contrast(table(gains), dict(a1="a", a2="a", b1="b", b2="b"), {"a": 1, "b": 3}, rs.FIRST, "standard")["gain"] == 3


def test_no_worse_than_hprcs_route_comes_first_and_testing_stops_at_the_first_step_not_shown():
    gains = {"a1": (5, 0, 0.1), "a2": (5.1, 0, 0), "b1": (5, 0, 0), "b2": (5.1, 0, 0.1)}
    out = rs.score(table(gains), SCREEN)
    assert [(s["against"], s["claim"], s["tested"], s["shown"]) for s in out["steps"]] == [
        ("mc", "no worse", True, True), ("standard", "better", True, True), ("standard_keep", "better", True, False),
        ("mc", "better", False, False)]
    assert out["passed_over"] == ["a0", "b0"]
    behind = rs.score(table({r: (5, 5, -2 - i / 10) for i, r in enumerate(gains)}), SCREEN)["steps"]
    assert behind[0]["verdict"] == "worse" and not any(s["shown"] for s in behind)   # nothing is claimed over the standard then


@pytest.mark.parametrize("gain, low, high, says", [
    (3, 1, 5, "better"), (0.9, 0.5, 1.3, "no worse"), (0.1, -0.8, 1.0, "no worse"), (0, -0.9, 0.9, "same within the margin"),
    (0, -1, 1, "not settled"), (-0.5, -1.5, 0.5, "not settled"), (-0.5, -0.9, -0.1, "same within the margin"),
    (-3, -5, -1, "worse"), (5, -2, 12, "not settled")])
def test_what_an_interval_says(gain, low, high, says):
    assert rs.verdict(gain, low, high) == says


def test_a_gain_below_one_point_is_not_called_better():
    gains = {r: (0.9, 0.9, 0.9) for r in ("a1", "a2", "b1", "b2")}
    step = rs.score(table(gains), SCREEN)["steps"][1]
    assert step["interval"][0] > 0 and step["tested"] and not step["shown"]


def test_a_true_loss_of_the_whole_margin_passes_as_no_worse_in_one_of_40_studies_at_most():
    assert 0.02 < rs.chance_no_worse(30, 50, 2, 3.7, [35, 44, 63], -1.0) < 0.025   # under 2.5%, as contrast() widens the interval
    assert rs.chance_no_worse(30, 50, 2, 0.001, [35, 44, 63], -1.0) == pytest.approx(0.025, abs=0.0005)
    se, tc, df, extra = rs.expected_error(30, 50, 0, 8, [35, 44, 63])   # all variance from people: 8 / sqrt(50) times the weights
    assert (df, round(tc, 3)) == (27, 2.052) and se == pytest.approx(8 / 50 ** 0.5 * (7130 / 142 ** 2 / 10) ** 0.5)
    assert extra == pytest.approx(142 ** 2 * 10 / 7130 / 30)


@pytest.mark.parametrize("between, within, gain", [(0, 8, None), (0.5, 3.7, -0.5)])
def test_the_study_size_is_what_simulated_studies_give(between, within, gain):
    """Studies of 30 regions and 50 people through contrast(): the smallest gain has to come out as better in 90%, and a small
    loss as no worse as often as the table says."""
    sizes, rnd, n = {"a": 35, "b": 44, "c": 63}, random.Random(4), 300
    groups = {f"{g}{i}": g for g in sizes for i in range(10)}
    args = (30, 50, between, within, list(sizes.values()))
    true, chance = (rs.smallest(*args), 0.9) if gain is None else (gain, rs.chance_no_worse(*args, gain))
    says = []
    for _ in range(n):
        t = {}
        for r in groups:
            m = rnd.gauss(true, between)
            t[r] = {p: {"pathwalk": rnd.gauss(m, within), "mc": 0.0} for p in range(50)}
        says.append(rs.contrast(t, groups, sizes, "pathwalk", "mc")["verdict"])
    share = sum(v == "better" if gain is None else v in ("better", "no worse", "same within the margin") for v in says) / n
    assert share == pytest.approx(chance, abs=0.06)


def write(path, rows, records=100):
    rows = [(*r[:4], records, *r[4:]) for r in rows]
    path.write_text("region\tperson\tarm\tstatus\ttruth_records\ttp_truth\tfn\ttp_call\tfp\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))
    return path


def test_a_failed_run_counts_as_no_calls_and_a_missing_one_stops(tmp_path):
    good = [("a1", "p", a, "called", 80, 20, 80, 20) for a in rs.ARMS[1:]]
    failed = ("a1", "p", "standard", "failed", 0, 100, 0, 0)
    assert rs.read_table(write(tmp_path / "t", [*good, failed]))["a1"]["p"] == {
        "standard": 0, "standard_keep": pytest.approx(80), "pathwalk_exact": pytest.approx(80), "mc": pytest.approx(80)}
    for bad in ([], [("a1", "p", "standard", "called", 80, 10, 80, 20)], [failed, failed]):
        with pytest.raises(SystemExit):
            rs.read_table(write(tmp_path / "t", good + bad))
    few = [("a1", "p", a, "called", 10, 5, 10, 5) for a in rs.ARMS]
    assert rs.read_table(write(tmp_path / "t", few, 15))["a1"] == {}
    # the count made without any call decides, also where vcfeval gave up on a stretch in one arm's calls
    assert set(rs.read_table(write(tmp_path / "t", few, 20))["a1"]) == {"p"}


def test_only_the_panel_without_the_limit_may_be_missing_and_only_for_a_whole_region(tmp_path):
    def rows(person, lacks):
        return [("a1", person, a, *(("not_built", 0, 0, 0, 0) if a == lacks else ("called", 80, 20, 80, 20))) for a in rs.ARMS]
    got = rs.read_table(write(tmp_path / "t", rows("p", "standard_keep") + rows("q", "standard_keep")))["a1"]
    assert {frozenset(x) for x in got.values()} == {frozenset({"standard", "pathwalk_exact", "mc"})}
    for bad in (rows("p", "mc"), rows("p", "standard_keep") + rows("q", None), [*rows("p", None)[:-1], ("a1", "p", "standard_keep", "not_built", 0, 5, 0, 0)]):
        with pytest.raises(SystemExit):
            rs.read_table(write(tmp_path / "t", bad))


def test_a_region_without_the_panel_leaves_that_comparison_alone():
    def study(*lacking):
        t = table({"a0": (3, 1, 3), "a1": (3, 2, 3), "a2": (3, 30, 3), "b0": (3, 2, 3), "b1": (3, 1, 3), "b2": (3, 2, 3)})
        t["a0"] = {p: {**x, "standard": 47.0} for p, x in t["a0"].items()}   # 6 ahead there instead of 3
        for r in lacking:
            for x in t[r].values():
                del x["standard_keep"]
        return rs.score(t, SCREEN)
    full, one, two = (study(*x)["steps"] for x in ((), ("a2",), ("a1", "a2")))
    assert [s["regions"] for s in one] == [6, 6, 5, 6] and [one[i] == full[i] for i in (0, 1)] == [True, True]
    assert one[2]["gain"] == pytest.approx((1.5 + 5 / 3) / 2, abs=0.01) and one[2]["regions_without_this_panel"] == 1
    assert one[2]["against_standard_in_the_same_regions"]["gain"] == pytest.approx((4.5 + 3) / 2)
    assert one[2]["tested"] and "regions_without_this_panel" not in full[2]
    # one of group a's three regions is too few to speak for the group: the testing ends there
    assert [s["tested"] for s in two] == [True, True, False, False] and "too few" in two[2]["why_not"] and two[3]["regions"] == 6


def test_a_region_alone_gets_an_interval_over_its_people(tmp_path):
    # 16 people, gains of 1 and 3 in turn over mc: mean 2, SD 1.0328, t(15) 2.1314, so 2 -+ 0.55
    t = {"x": {p: {"standard": 50, "standard_keep": 50, "pathwalk_exact": 60, "mc": 57 + 2 * (p % 2)} for p in range(16)},
         "y": {p: {"standard": 56, "pathwalk_exact": 60, "mc": 60} for p in range(16)}}
    got = rs.alone(t)
    assert got["regions"]["x"]["gain_over"]["mc"] == {"gain": 2, "interval": [1.45, 2.55]}
    assert "standard_keep" not in got["regions"]["y"]["gain_over"] and got["mean_over_the_regions"]["standard_keep"] == {"gain": 10, "regions": 1}
    assert got["mean_over_the_regions"]["standard"] == {"gain": 7, "regions": 2}
    with pytest.raises(SystemExit, match="fewer than 15"):
        rs.alone({"x": dict(list(t["x"].items())[:14])})
    rows = [("x", f"p{i}", a, "called", 80, 20, 80, 20) for i in range(15) for a in rs.ARMS]
    rs.main(["alone", str(write(tmp_path / "t", rows)), str(tmp_path / "o")])
    out = (tmp_path / "o").read_text()
    assert json.loads(out)["regions"]["x"]["people"] == 15 and "p3" not in out


def test_the_repeat_without_marked_stretches_takes_the_same_people_and_regions():
    gains = {"a1": (3, 3, 1), "a2": (3, 3, 1), "b1": (3, 3, 1), "b2": (3, 3, 1)}
    same, flagged = table(gains, 8), table({r: (3, 3, -2) for r in gains}, 7)            # one person is missing in the second truth
    same["b0"], flagged["b0"] = table({"b0": (50, 50, 50)}, 8)["b0"], table({"b0": (50, 50, 50)}, 4)["b0"]   # too few people: left out
    same["not drawn"] = flagged["not drawn"] = same["b0"]
    got = rs.repeat(flagged, same, SCREEN)["against"]
    assert got["mc"] == {"regions": 4, "people": 7, "people_in_a_region": [7, 7], "without_marked_stretches": {"gain": -2, "interval": [-2, -2]},
                         "with_them": {"gain": 1, "interval": [1, 1]}, "sign_changes": True}
    assert got["standard"]["without_marked_stretches"]["gain"] == 3 and not got["standard"]["sign_changes"]
    for x in flagged["a1"].values():
        del x["standard_keep"]
    assert rs.repeat(flagged, same, SCREEN)["against"]["standard_keep"]["regions"] == 3 and "why_not" in rs.repeat(flagged, same, SCREEN)["against"]["standard_keep"]


def test_too_few_people_in_a_region_stops_the_scoring():
    with pytest.raises(SystemExit, match="fewer than 15"):
        rs.score(table({r: (1, 1, 1) for r in ("a1", "a2", "b1", "b2")}, 14), SCREEN)


def test_the_committed_study_size_is_what_the_code_gives():
    saved = json.loads((ROOT / "docs/results/region_study_size.json").read_text())
    row = next(r for r in saved["table"] if (r["regions"], r["people"], r["sd_between_regions"]) == (9, 50, 4))
    sizes = saved["regions_in_the_draw"]
    assert row["smallest_gain"][0] == round(rs.smallest(9, 50, 4, 3.7, sizes), 1)
    draw = json.loads((ROOT / "docs/results/region_screen.json").read_text())["draw"]
    assert sizes == [len(v) for v in draw.values()]
