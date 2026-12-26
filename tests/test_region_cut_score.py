"""The answer of the trial of smaller sites (region_cut_score.py), on invented counts and sequence."""
import json
import random
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "pipeline/benchmark/frontier/region_screen"), str(ROOT / "pipeline/benchmark/frontier")]
import region_cut_score as rcs  # noqa: E402

REGIONS = [f"chr1:{i}-{i + 1}" for i in range(6)]
PEOPLE = [f"P{i}" for i in range(6)]
FULL = 100   # truth records of a person


def table(path, found, regions=REGIONS, records=FULL):
    """found: {arm: function of (region number, person number) -> truth records found}; no wrong calls."""
    with open(path, "w") as fh:
        fh.write("region\tperson\tarm\tstatus\ttruth_records\ttp_truth\tfn\ttp_call\tfp\n")
        for r in regions:
            for i, p in enumerate(PEOPLE):
                for a, f in found.items():
                    n = f(REGIONS.index(r), i)
                    fh.write(f"{r}\t{p}\t{a}\tcalled\t{FULL}\t{n}\t{records - n}\t{n}\t0\n")
    return str(path)


def panels(same_for_a=()):
    return {r: {"pathwalk_exact": {"longer_than_100000": {"same_file": r in same_for_a}, "longer_than_10000": {"same_file": False}},
                "mc": {"longer_than_10000": {"same_file": False}}} for r in REGIONS}


MAIN = {r: {"f1": {"pathwalk_exact": 60.0, "mc": 80.0 if i < 3 else 60.0}} for i, r in enumerate(REGIONS)}
OLD = {"pathwalk_exact": lambda r, p: 50 + p, "mc": lambda r, p: 60 + p if r < 3 else 50 + p}


def test_a_better_version_and_the_one_that_is_taken(tmp_path):
    base = [table(tmp_path / "base.tsv", OLD)]
    a = [table(tmp_path / "a.tsv", dict(OLD, cut100000=lambda r, p: 58 + p + r % 2), REGIONS[:5])]
    b = [table(tmp_path / "b.tsv", dict(OLD, cut10000=lambda r, p: 58 + p + r % 2))]
    x = rcs.verdict(MAIN, panels(REGIONS[5:]), base, {"cut100000": a, "cut10000": b})
    assert x["rule_1"]["regions"] == REGIONS[:3] and x["rule_1"]["the_loss_is_there_again"] and x["regions"] == 6
    assert x["new"]["cut100000"]["same_panel"] == REGIONS[5:] and x["new"]["cut100000"]["same_run"]["by_region"][REGIONS[5]] == 0
    assert x["new"]["cut100000"]["better"] and x["new"]["cut10000"]["better"]
    assert x["taken"] == "cut10000"                                    # region 5 gains with B only, more than half a point on average
    x = rcs.verdict(MAIN, panels(), base, {"cut100000": [table(tmp_path / "a.tsv", dict(OLD, cut100000=lambda r, p: 58 + p + r % 2))], "cut10000": b})
    assert x["taken"] == "cut100000"                                   # as good as B, and it sets fewer calls aside


def test_no_answer_if_the_loss_is_not_there_again(tmp_path):
    old = dict(OLD, mc=OLD["pathwalk_exact"])
    b = [table(tmp_path / "b.tsv", dict(old, cut10000=lambda r, p: 58 + p + r % 2))]
    x = rcs.verdict(MAIN, panels(), [table(tmp_path / "base.tsv", old)], {"cut10000": b})
    assert not x["rule_1"]["the_loss_is_there_again"] and x["new"]["cut10000"]["better"] and x["taken"] is None


def test_a_region_that_is_clearly_worse_or_people_who_disagree_make_it_not_better(tmp_path):
    base = [table(tmp_path / "base.tsv", OLD)]
    x = rcs.verdict(MAIN, panels(), base, {"cut10000": [table(tmp_path / "b.tsv", dict(OLD, cut10000=lambda r, p: 62 + p if r else 45 + p))]})
    n = x["new"]["cut10000"]["same_run"]
    assert n["clearly_worse"] == [REGIONS[0]] and n["mean"] > 1 and n["interval_over_people"][0] > 0 and not x["new"]["cut10000"]["better"]
    x = rcs.verdict(MAIN, panels(), base, {"cut10000": [table(tmp_path / "b.tsv", dict(OLD, cut10000=lambda r, p: 50 + p if r else 90 + p))]})
    n = x["new"]["cut10000"]["same_run"]                               # one region carries the gain: better, and said so
    assert n["interval_over_regions"][0] < 0 and n["regions_with_a_gain_over_1_point"] == 1 and n["median_region"] == 0
    assert x["new"]["cut10000"]["better"]
    x = rcs.verdict(MAIN, panels(), base, {"cut10000": [table(tmp_path / "b.tsv", dict(OLD, cut10000=lambda r, p: 50 + p if p else 90))]})
    n = x["new"]["cut10000"]["same_run"]                               # one person carries it
    assert n["mean"] > 1 and n["interval_over_people"][0] < 0 and not x["new"]["cut10000"]["better"]


def test_truth_records_that_disappear_count_as_missed(tmp_path):
    base = [table(tmp_path / "base.tsv", OLD)]
    lost = {"pathwalk_exact": lambda r, p: 30 + p, "mc": lambda r, p: 30 + p, "cut10000": lambda r, p: 38 + p + r % 2}   # of 60 records, not 100
    n = rcs.verdict(MAIN, panels(), base, {"cut10000": [table(tmp_path / "b.tsv", lost, records=60)]})["new"]["cut10000"]
    assert n["truth_records_gone"][REGIONS[0]] == 40 * len(PEOPLE) and n["same_run"]["mean"] > 1
    assert n["with_records_gone_as_missed"]["mean"] < 0 and not n["better"]


def test_a_table_must_be_there_exactly_where_the_panel_changed(tmp_path):
    base, b = [table(tmp_path / "base.tsv", OLD)], [table(tmp_path / "b.tsv", dict(OLD, cut100000=OLD["mc"]), REGIONS[:5])]
    with pytest.raises(SystemExit, match="has no table"):
        rcs.verdict(MAIN, panels(), base, {"cut100000": b})
    with pytest.raises(SystemExit, match="although the panel is the same"):
        rcs.verdict(MAIN, panels(REGIONS[:1]), base, {"cut100000": b})


def test_the_second_file_gives_back_a_large_deletion_and_nothing_else(tmp_path, monkeypatch):
    rng = random.Random(4)
    R = "".join(rng.choice("ACGT") for _ in range(40_000))
    monkeypatch.setattr(rcs.region_calls, "spell", lambda ref, edits, n: {(s, ref[s:e], b) for s, e, b in edits})
    cut = lambda s, e: (s, R[s:e], R[s])   # noqa: E731
    (tmp_path / "region.fa").write_text(f">GRCh38#0#chr1:1000-{1000 + len(R)}\n{R}\n")
    (tmp_path / "geno").mkdir(); (tmp_path / "truth").mkdir()
    head = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP\n"
    line = lambda x, g: f"chr1\t{1000 + x[0] + 1}\t.\t{x[1]}\t{x[2]}\t60\tPASS\t.\tGT\t{g}\n"   # noqa: E731
    long, middle, other = cut(5_000, 20_000), cut(25_000, 27_000), cut(30_000, 33_000)
    for h, rows in ((1, [long, middle]), (2, [])):
        (tmp_path / "truth" / f"r_P_{h}.vcf").write_text(head + "".join(line(x, "1") for x in rows))
        (tmp_path / "truth" / f"r_P_{h}.bed").write_text(f"chr1\t1000\t{1000 + len(R)}\n")
    (tmp_path / "geno" / "P_pathwalk_exact.vcf").write_text(head + line(long, "0/1") + line(other, "0/1"))
    (tmp_path / "geno" / "P_cut10000.vcf").write_text(head + line(middle, "0/1"))
    (tmp_path / "second.vcf").write_text(head + line(long, "1|0"))
    (tmp_path / "sd.bed").write_text(f"chr1\t1000\t{1000 + len(R)}\n")
    x = rcs.large(str(tmp_path), str(tmp_path / "sd.bed"), {"cut10000": str(tmp_path / "second.vcf")}, 1)
    found = {a: tuple(v[side][size][k] for size in ("1 to 10 kb", "over 10 kb") for side, k in (("truth", "matched"), ("calls", "all"))) for a, v in x.items()}
    assert found == {"pathwalk_exact": (0, 1, 1, 1), "cut10000": (1, 1, 0, 0), "cut10000 with the second file": (1, 1, 1, 1)}
    assert x["cut10000"]["truth"]["over 10 kb"] == {"all": 1, "matched": 0}
    (tmp_path / "x.json").write_text(json.dumps(x))
    total, trade = rcs.add_up([tmp_path / "x.json"] * 2)
    assert total["pathwalk_exact"]["truth"]["over 10 kb"] == {"all": 2, "matched": 2} and trade == []
    assert total["cut100000"] == total["pathwalk_exact"]               # no panel of its own here
    x["cut10000 with the second file"]["truth"]["over 10 kb"]["matched"] = 0
    (tmp_path / "x.json").write_text(json.dumps(x))
    assert rcs.add_up([tmp_path / "x.json"])[1] == ["cut10000"]
