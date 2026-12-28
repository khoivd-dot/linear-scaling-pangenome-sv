"""The answer of the test on unused people and regions, on invented numbers."""
import csv
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "pipeline/benchmark/frontier"))
import region_new_test_score as ns  # noqa: E402

RESULTS = ROOT / "docs/results"
LISTED = json.loads((RESULTS / "region_new_test_regions.json").read_text())
FINAL = [r for x in LISTED["tested"].values() for r in x["drawn"]] + [r for rs in LISTED["described_only"].values() for r in rs]
HEAD = ("region", "person", "arm", "status", "truth_records", "tp_truth", "fn", "tp_call", "fp")


def table(path, right, regions=FINAL, people=20):
    """1000 true changes for everyone, of which right(region number, panel) are found, and nothing wrong is reported."""
    with open(path, "w") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(HEAD)
        for i, r in enumerate(regions):
            for p in range(people):
                for a in ns.ARMS:
                    n = right(i, a)
                    if n is not None:
                        w.writerow((r, f"p{p}", a, "called", 1000, n, 1000 - n, n, 0))


def run(tmp_path, *more, final=FINAL):
    (tmp_path / "final.txt").write_text("\n".join(final))
    ns.main([str(tmp_path / "t.tsv"), str(tmp_path / "out.json"), "--regions", str(RESULTS / "region_new_test_regions.json"),
             "--screen", str(RESULTS / "region_screen.json"), "--list", str(tmp_path / "final.txt"), *map(str, more)])
    return json.loads((tmp_path / "out.json").read_text())


def test_the_four_steps_in_their_order_and_the_five_hard_regions_apart(tmp_path):
    # path-walk 80% found, 90% with the step; HPRC's route 90% and with the step a hair more in every other region
    found = {"pathwalk_exact": 800, "cut10000": 900, "mc": 900, "mc_cut10000": 900}
    table(tmp_path / "t.tsv", lambda i, a: found[a] + (i % 2 if a.endswith("cut10000") else 0) if i < 75 else 0 if a == "cut10000" else 500)
    out = run(tmp_path)
    assert [(s["panel"], s["against"], s["claim"], s["tested"], s["shown"]) for s in out["steps"]] == [
        ("cut10000", "mc_cut10000", "no worse", True, True), ("cut10000", "pathwalk_exact", "better", True, True),
        ("mc_cut10000", "mc", "better", True, False), ("cut10000", "mc_cut10000", "better", False, False)]
    # F1 of 800 of 1000 without a wrong call: 2 * 0.8 / 1.8 = 88.89; of 900: 94.74
    assert 5.8 < out["steps"][1]["gain"] < 6 and out["steps"][1]["regions"] == 75 and len(out["regions"]) == 75
    assert {k: v["regions"] for k, v in out["steps"][0]["described_by_kind"].items()} == {
        "first draw": sum(r in FIRST for r in FINAL[:75]), "further regions": sum(r not in FIRST for r in FINAL[:75])}
    assert set(out["described_only"]) == set(FINAL[75:]) and out["described_only"][FINAL[75]]["f1"]["cut10000"] == 0


FIRST = {r for rs in json.loads((RESULTS / "region_screen.json").read_text())["draw"].values() for r in rs}


def test_groups_weigh_what_they_were_drawn_from_and_losers_are_named(tmp_path):
    # only the first 30 regions, the middle group, gain: 31 of 89
    table(tmp_path / "t.tsv", lambda i, a: 1000 if a == "cut10000" and i < 30 else 900 if i != 40 or a != "cut10000" else 800)
    out = run(tmp_path)["steps"][0]
    gain, loss = 100 - 180 / 1.9, 160 / 1.8 - 180 / 1.9
    assert out["gain"] == pytest.approx(gain * 31 / 89 + loss / 45 * 58 / 89, abs=0.01)
    assert out["regions_that_lose_more_than_1_point"] == {FINAL[40]: round(loss, 2)} and out["median_region"] == 0


def test_a_panel_that_is_the_same_file_gets_the_rows_of_the_other(tmp_path):
    table(tmp_path / "t.tsv", lambda i, a: None if a == "mc_cut10000" and i == 3 else 700 if a == "mc" and i == 3 else 900)
    (tmp_path / "same.tsv").write_text(f"{FINAL[3]}\tmc_cut10000\n")
    with pytest.raises(SystemExit, match="an arm is missing"):
        run(tmp_path)
    out = run(tmp_path, "--same", tmp_path / "same.tsv")
    assert out["regions"][FINAL[3]]["f1"]["mc_cut10000"] == out["regions"][FINAL[3]]["f1"]["mc"] < 90
    (tmp_path / "same.tsv").write_text(f"{FINAL[4]}\tmc_cut10000\n{FINAL[3]}\tmc_cut10000\n")
    with pytest.raises(SystemExit, match="said to be the same file"):
        run(tmp_path, "--same", tmp_path / "same.tsv")


def test_every_region_needs_rows_or_a_reason_and_not_too_many_reasons(tmp_path):
    table(tmp_path / "t.tsv", lambda i, a: 900, FINAL[1:])
    with pytest.raises(SystemExit, match="rows or a reason"):
        run(tmp_path)
    assert run(tmp_path, "--left-out", f"{FINAL[0]}=the check failed")["steps"][0]["regions"] == 74
    table(tmp_path / "t.tsv", lambda i, a: 900, FINAL[8:])
    with pytest.raises(SystemExit, match="one tested region in ten"):
        run(tmp_path, "--left-out", *(f"{r}=the check failed" for r in FINAL[:8]))
    table(tmp_path / "t.tsv", lambda i, a: 900, people=14)
    with pytest.raises(SystemExit, match="fewer than 15 people"):
        run(tmp_path)


def test_what_is_only_described(tmp_path):
    table(tmp_path / "t.tsv", lambda i, a: 900 + 10 * (a == "cut10000"))
    table(tmp_path / "flagged.tsv", lambda i, a: 900, FINAL[:60], people=6)
    table(tmp_path / "same_people.tsv", lambda i, a: 900 + 10 * (a == "cut10000"), FINAL[:60], people=6)
    size = {s: {x: {"all": 2, "matched": 1} for x in ("1 to 10 kb", "over 10 kb")} for s in ("truth", "calls")}
    (tmp_path / "large.json").write_text(json.dumps({"pathwalk_exact": size, "mc": size}))
    out = run(tmp_path, "--flagged", tmp_path / "flagged.tsv", tmp_path / "same_people.tsv",
              "--large", *(f"{r}={tmp_path / 'large.json'}" for r in FINAL[:75]))
    x = out["without_marked_stretches"]
    assert x["tested"] is False and x["against"]["cut10000 against mc_cut10000"]["without_marked_stretches"]["gain"] == 0
    assert x["against"]["cut10000 against mc_cut10000"]["with_them"]["gain"] > 0
    assert out["large_changes"]["mc_cut10000 with the second file"]["truth"]["over 10 kb"] == {"all": 150, "matched": 75}
    assert set(out["large_changes"]) == {a + b for a in ns.ARMS for b in ("", " with the second file") if a in ns.WITHOUT or not b}
