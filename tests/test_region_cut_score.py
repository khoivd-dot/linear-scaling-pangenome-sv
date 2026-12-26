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


def table(path, found, regions=REGIONS, records=FULL, alone=FULL):
    """found: {arm: function of (region number, person number) -> truth records found}; no wrong calls. alone: records without any call."""
    with open(path, "w") as fh:
        fh.write("region\tperson\tarm\tstatus\ttruth_records\ttp_truth\tfn\ttp_call\tfp\n")
        for r in regions:
            for i, p in enumerate(PEOPLE):
                for a, f in found.items():
                    n = f(REGIONS.index(r), i)
                    fh.write(f"{r}\t{p}\t{a}\tcalled\t{alone}\t{n}\t{records - n}\t{n}\t0\n")
    return str(path)


def panels(same_for_a=()):
    return {r: {"pathwalk_exact": {"longer_than_100000": {"same_file": r in same_for_a}, "longer_than_10000": {"same_file": False}},
                "mc": {"longer_than_10000": {"same_file": False}}} for r in REGIONS}


MAIN = {r: {"f1": {"pathwalk_exact": 60.0, "mc": 80.0 if i < 3 else 60.0}} for i, r in enumerate(REGIONS)}
OLD = {"pathwalk_exact": lambda r, p: 50 + p, "mc": lambda r, p: 60 + p if r < 3 else 50 + p}


def large(tmp_path, same_for_a=(), **found):
    """The files of `large`, with rows where panels(same_for_a) has a panel that changed: 4 of 5 changes are found, or as many as
    `found` says for a version with its second file."""
    one = lambda n: {side: {size: {"all": 5, "matched": n} for size in ("1 to 10 kb", "over 10 kb")} for side in ("truth", "calls")}   # noqa: E731
    here, out = tmp_path / f"large{len(list(tmp_path.glob('large*')))}", {}
    here.mkdir()
    for i, r in enumerate(REGIONS):
        rows = {"pathwalk_exact": one(4), "mc": one(4)}
        for v in rcs.VERSIONS:
            if v == "cut10000" or r not in same_for_a:
                rows |= {v: one(2), v + rcs.WITH: one(found.get(v, 4))}
        out[r] = here / f"{i}.json"
        out[r].write_text(json.dumps(rows))
    return out


def test_a_better_version_and_the_one_that_is_taken(tmp_path):
    base = [table(tmp_path / "base.tsv", OLD)]
    a = [table(tmp_path / "a.tsv", dict(OLD, cut100000=lambda r, p: 58 + p + r % 2), REGIONS[:5])]
    b = [table(tmp_path / "b.tsv", dict(OLD, cut10000=lambda r, p: 58 + p + r % 2))]
    x = rcs.verdict(REGIONS, MAIN, panels(REGIONS[5:]), base, {"cut100000": a, "cut10000": b})
    assert x["rule_1"]["regions"] == REGIONS[:3] and x["rule_1"]["the_loss_is_there_again"] and x["regions"] == 6
    assert x["new"]["cut100000"]["same_panel"] == REGIONS[5:] and x["new"]["cut100000"]["same_run"]["by_region"][REGIONS[5]] == 0
    assert x["new"]["cut100000"]["better"] and x["new"]["cut10000"]["better"]
    assert x["taken"] == "undecided: the large changes were not counted"
    x = rcs.verdict(REGIONS, MAIN, panels(REGIONS[5:]), base, {"cut100000": a, "cut10000": b}, large_files=large(tmp_path, REGIONS[5:]))
    assert x["taken"] == "cut10000"                                    # region 5 gains with B only, more than half a point on average
    x = rcs.verdict(REGIONS, MAIN, panels(), base, {"cut100000": [table(tmp_path / "a.tsv", dict(OLD, cut100000=lambda r, p: 58 + p + r % 2))], "cut10000": b},
                    large_files=large(tmp_path))
    assert x["taken"] == "cut100000"                                   # as good as B, and it sets fewer calls aside
    x = rcs.verdict(REGIONS, MAIN, panels(), base, {"cut100000": a, "cut10000": b}, large_files=large(tmp_path, cut10000=3))
    assert x["trade_and_no_improvement"] == ["cut10000"] and x["taken"] == "cut100000"   # a trade is not taken, the other one still can be
    x = rcs.verdict(REGIONS, MAIN, panels(), base, {"cut100000": a, "cut10000": b}, large_files=large(tmp_path, cut10000=3, cut100000=3))
    assert x["taken"] == "none"


def test_large_changes_of_a_changed_panel_cannot_be_missing(tmp_path):
    """Without its rows a version would get pathwalk_exact's counts, and a trade would stay hidden."""
    base, b = [table(tmp_path / "base.tsv", OLD)], [table(tmp_path / "b.tsv", dict(OLD, cut10000=lambda r, p: 58 + p))]
    a = [table(tmp_path / "a.tsv", dict(OLD, cut100000=lambda r, p: 58 + p), REGIONS[:5])]
    run = lambda files: rcs.verdict(REGIONS, MAIN, panels(REGIONS[5:]), base, {"cut100000": a, "cut10000": b}, large_files=files)   # noqa: E731
    for row in ("cut10000", "cut10000" + rcs.WITH):
        files = large(tmp_path, REGIONS[5:])
        rows = json.loads(files[REGIONS[2]].read_text()); del rows[row]
        files[REGIONS[2]].write_text(json.dumps(rows))
        with pytest.raises(SystemExit, match=f"chr1:2-3: the large changes must have a row '{row}'"):
            run(files)
    with pytest.raises(SystemExit, match="chr1:5-6: the large changes must have a row 'cut100000'"):
        run(large(tmp_path))                                           # rows for a panel that is the same file


def test_no_answer_if_the_loss_is_not_there_again(tmp_path):
    old = dict(OLD, mc=OLD["pathwalk_exact"])
    b = [table(tmp_path / "b.tsv", dict(old, cut10000=lambda r, p: 58 + p + r % 2))]
    x = rcs.verdict(REGIONS, MAIN, panels(), [table(tmp_path / "base.tsv", old)], {"cut10000": b})
    assert not x["rule_1"]["the_loss_is_there_again"] and x["new"]["cut10000"]["better"] and x["taken"].startswith("no answer")


def test_a_region_that_is_clearly_worse_or_people_who_disagree_make_it_not_better(tmp_path):
    base = [table(tmp_path / "base.tsv", OLD)]
    x = rcs.verdict(REGIONS, MAIN, panels(), base, {"cut10000": [table(tmp_path / "b.tsv", dict(OLD, cut10000=lambda r, p: 62 + p if r else 45 + p))]})
    n = x["new"]["cut10000"]["same_run"]
    assert n["clearly_worse"] == [REGIONS[0]] and n["mean"] > 1 and n["interval_over_people"][0] > 0 and not x["new"]["cut10000"]["better"]
    x = rcs.verdict(REGIONS, MAIN, panels(), base, {"cut10000": [table(tmp_path / "b.tsv", dict(OLD, cut10000=lambda r, p: 50 + p if r else 90 + p))]})
    n = x["new"]["cut10000"]["same_run"]                               # one region carries the gain: better, and said so
    assert n["interval_over_regions"][0] < 0 and n["regions_with_a_gain_over_1_point"] == 1 and n["median_region"] == 0
    assert x["new"]["cut10000"]["better"]
    x = rcs.verdict(REGIONS, MAIN, panels(), base, {"cut10000": [table(tmp_path / "b.tsv", dict(OLD, cut10000=lambda r, p: 50 + p if p else 90))]})
    n = x["new"]["cut10000"]["same_run"]                               # one person carries it
    assert n["mean"] > 1 and n["interval_over_people"][0] < 0 and not x["new"]["cut10000"]["better"]


def test_truth_records_that_disappear_count_as_missed(tmp_path):
    base = [table(tmp_path / "base.tsv", OLD)]
    lost = {"pathwalk_exact": lambda r, p: 30 + p, "mc": lambda r, p: 30 + p, "cut10000": lambda r, p: 38 + p + r % 2}   # of 60 records, not 100
    n = rcs.verdict(REGIONS, MAIN, panels(), base, {"cut10000": [table(tmp_path / "b.tsv", lost, records=60)]})["new"]["cut10000"]
    assert n["truth_records_gone"][REGIONS[0]] == 40 * len(PEOPLE) and n["same_run"]["mean"] > 1
    assert n["with_records_gone_as_missed"]["mean"] < 0 and not n["better"]


def test_a_table_must_be_there_exactly_where_the_panel_changed(tmp_path):
    base, b = [table(tmp_path / "base.tsv", OLD)], [table(tmp_path / "b.tsv", dict(OLD, cut100000=OLD["mc"]), REGIONS[:5])]
    with pytest.raises(SystemExit, match="has no table"):
        rcs.verdict(REGIONS, MAIN, panels(), base, {"cut100000": b})
    with pytest.raises(SystemExit, match="no table and no reason for chr1:5-6"):
        rcs.verdict(REGIONS, MAIN, panels(), [table(tmp_path / "base5.tsv", OLD, REGIONS[:5])], {})
    x = rcs.verdict(REGIONS, MAIN, panels(), [table(tmp_path / "base5.tsv", OLD, REGIONS[:5])], {}, {REGIONS[5]: "nobody has a truth there"})
    assert x["left_out"] == {REGIONS[5]: "nobody has a truth there"} and x["regions"] == 5
    x = rcs.verdict(REGIONS, MAIN, panels(), [table(tmp_path / "few.tsv", OLD, REGIONS[:5]), table(tmp_path / "six.tsv", OLD, REGIONS[5:], alone=19)], {})
    assert x["left_out"] == {REGIONS[5]: "fewer than 5 people who count"} and x["regions"] == 5   # counted without any call
    with pytest.raises(SystemExit, match="although the panel is the same"):
        rcs.verdict(REGIONS, MAIN, panels(REGIONS[:1]), base, {"cut100000": b})


HEAD = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP\n"


def world(tmp_path, R, truth, genotypes, second):
    """One person P. truth: the changes of haplotype 1; genotypes: {panel: heterozygous changes}; second: the changes of a second file."""
    line = lambda x, g: f"chr1\t{1000 + x[0] + 1}\t.\t{x[1]}\t{x[2]}\t60\tPASS\t.\tGT\t{g}\n"   # noqa: E731
    (tmp_path / "region.fa").write_text(f">GRCh38#0#chr1:1000-{1000 + len(R)}\n{R}\n")
    (tmp_path / "geno").mkdir(); (tmp_path / "truth").mkdir()
    for h, rows in ((1, truth), (2, [])):
        (tmp_path / "truth" / f"r_P_{h}.vcf").write_text(HEAD + "".join(line(x, "1") for x in rows))
        (tmp_path / "truth" / f"r_P_{h}.bed").write_text(f"chr1\t1000\t{1000 + len(R)}\n")
    for a, rows in genotypes.items():
        (tmp_path / "geno" / f"P_{a}.vcf").write_text(HEAD + "".join(line(x, "0/1") for x in rows))
    (tmp_path / "second.vcf").write_text(HEAD + "".join(line(x, "1|0") for x in second))
    (tmp_path / "sd.bed").write_text(f"chr1\t1000\t{1000 + len(R)}\n")
    return str(tmp_path), str(tmp_path / "sd.bed")


def found(x):
    return {a: tuple(v[side][size][k] for size in ("1 to 10 kb", "over 10 kb") for side, k in (("truth", "matched"), ("calls", "all"))) for a, v in x.items()}


def test_the_second_file_gives_back_a_large_deletion_and_nothing_else(tmp_path, monkeypatch):
    rng = random.Random(4)
    R = "".join(rng.choice("ACGT") for _ in range(40_000))
    monkeypatch.setattr(rcs.region_calls, "spell", lambda ref, edits, n: {(s, ref[s:e], b) for s, e, b in edits})
    cut = lambda s, e: (s, R[s:e], R[s])   # noqa: E731
    long, middle, other = cut(5_000, 20_000), cut(25_000, 27_000), cut(30_000, 33_000)
    w = world(tmp_path, R, [long, middle], {"pathwalk_exact": [long, other], "mc": [long], "cut10000": [middle], "mc_cut10000": []}, [long])
    x = rcs.large(*w, {a: str(tmp_path / "second.vcf") for a in ("cut10000", "mc_cut10000")}, 1)
    assert found(x) == {"pathwalk_exact": (0, 1, 1, 1), "cut10000": (1, 1, 0, 0), "cut10000 with the second file": (1, 1, 1, 1),
                        "mc": (0, 0, 1, 1), "mc_cut10000": (0, 0, 0, 0), "mc_cut10000 with the second file": (0, 0, 1, 1)}
    assert x["cut10000"]["truth"]["over 10 kb"] == {"all": 1, "matched": 0}
    x["cut10000 with the second file"]["truth"]["over 10 kb"]["matched"] = 0
    (tmp_path / "x.json").write_text(json.dumps(x))
    total, trade = rcs.add_up([tmp_path / "x.json"] * 2)
    assert total["pathwalk_exact"]["truth"]["over 10 kb"] == {"all": 2, "matched": 2} and trade == ["cut10000"]
    assert total["cut100000"] == total["pathwalk_exact"]               # no panel of its own here


def test_a_change_that_the_cut_panel_found_itself_is_not_added_again():
    e = lambda s, n: rcs.region_calls.Event(s, s + n, "deletion", n, "A" * n)   # noqa: E731
    assert rcs.with_second([e(100, 2_000)], [e(110, 2_000)], [e(100, 2_000)]) == [e(100, 2_000)]
    assert rcs.with_second([e(100, 2_000)], [e(110, 2_000), e(110, 2_000)], [e(100, 2_000)]) == [e(100, 2_000), e(110, 2_000)]   # on both chromosomes
    assert rcs.with_second([], [e(110, 2_000), e(9_000, 3_000)], [e(100, 2_000)]) == [e(110, 2_000)]


def test_a_call_of_the_second_file_is_placed_like_a_genotype(tmp_path):
    """One of four equal copies is missing. The panel says the second, and the aligner puts it at the first, 3,000 bases away."""
    pytest.importorskip("mappy"); pytest.importorskip("pysam")
    rng = random.Random(5)
    seq = lambda n: "".join(rng.choice("ACGT") for _ in range(n))   # noqa: E731
    left, copy, right = seq(60_000), seq(3_000), seq(60_000)
    R, at = left + 4 * copy + right, 60_000 + 3_000 - 1
    one = at, R[at:at + 3_001], R[at]
    w = world(tmp_path, R, [], {"pathwalk_exact": [one], "mc": [], "cut10000": []}, [one])
    as_written, placed = rcs.second_events(R, 1000, str(tmp_path / "second.vcf"), 800)
    assert as_written.start - placed.start == 3_000                    # further than two events may be apart
    assert found(rcs.large(*w, {"cut10000": str(tmp_path / "second.vcf")}, 1))["cut10000 with the second file"] == (0, 1, 0, 0)
