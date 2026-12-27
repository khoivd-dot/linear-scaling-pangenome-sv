"""The trial without the limit on missing genotypes (region_missing.py), on invented sequence and counts."""
import json
import random
import sys
import types
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "pipeline/benchmark/frontier/region_screen"), str(ROOT / "pipeline/benchmark/frontier")]
import heldout  # noqa: E402
import region_missing as rm  # noqa: E402

SEQ = "ACGTTGCAAC" * 100
SAMPLE, EXTRA = [f"chr1:{i}-{i + 1}" for i in range(6)], "chr2:1-2"
LISTS = {"sample": SAMPLE, "mc_changes": [SAMPLE[0], EXTRA]}
PEOPLE = [f"P{i}" for i in range(6)]


@pytest.fixture
def export(tmp_path, monkeypatch):
    """Ten haplotypes and three sites; the second has three haplotypes without a genotype, the third only one."""
    class Fasta:
        def __init__(self, path):
            pass

        def fetch(self, chrom):
            return SEQ
    monkeypatch.setitem(sys.modules, "pysam", types.SimpleNamespace(FastaFile=Fasta))
    path = tmp_path / "in.vcf"
    with open(path, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n" + "\t".join("#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT A B C D E".split()) + "\n")
        for p0, gt in ((100, "1|0 0|0 0|0 0|0 0|0"), (300, "1|0 0|1 .|. .|0 0|0"), (500, "1|0 0|0 .|0 0|0 0|1")):
            fh.write("\t".join(["chr1", str(p0 + 1), ".", SEQ[p0], "ACGT"[("ACGT".index(SEQ[p0]) + 1) % 4], "60", "PASS", ".", "GT", *gt.split()]) + "\n")
    old = tmp_path / "old.vcf"
    heldout.bubbles(str(path), "ref.fa", str(old), str(tmp_path / "old.tsv"))
    return str(path), str(old), tmp_path


def test_only_the_dropped_sites_come_back(export):
    vcf, old, tmp = export
    x = rm.panel(vcf, "ref.fa", old, str(tmp / "new.vcf"), str(tmp / "new.tsv"))
    assert (x["sites"], x["sites_that_come_back"], x["haplotypes"], x["haplotypes_missing_there_percent"]) == (2, 1, 10, 30.0)
    assert (x["alternative_alleles_in_haplotypes"], x["alternative_alleles_in_haplotypes_that_come_back"]) == (3, 2)
    assert set(rm.sites(old)) < set(rm.sites(tmp / "new.vcf")) and "\t.|.\t" in "".join(rm.sites(tmp / "new.vcf"))


def test_a_changed_line_stops_it(export):
    vcf, old, tmp = export
    lines = Path(old).read_text().splitlines(keepends=True)
    for text in ("".join(lines[:-1]) + lines[-1].replace("1|0", "0|1", 1), "".join(lines[:-1])):   # changed; or a site that the limit did not drop
        Path(old).write_text(text)
        with pytest.raises(SystemExit, match="old panel|by the limit"):
            rm.panel(vcf, "ref.fa", old, str(tmp / "new.vcf"), str(tmp / "new.tsv"))


def table(path, found, regions, records=100, alone=100, wrong=0):
    """found: {arm: function of (region number, person number) -> truth records found}. wrong: false calls of the arms without the limit."""
    with open(path, "w") as fh:
        fh.write("region\tperson\tarm\tstatus\ttruth_records\ttp_truth\tfn\ttp_call\tfp\n")
        for r in regions:
            for i, p in enumerate(PEOPLE):
                for a, f in found.items():
                    n = f(regions.index(r), i)
                    fh.write(f"{r}\t{p}\t{a}\tcalled\t{alone}\t{n}\t{records - n}\t{n}\t{wrong * a.endswith('_all')}\n")
    return [str(path)]


OLD = {"standard": lambda r, p: 50 + p, "mc": lambda r, p: 60 + p, "pathwalk_exact": lambda r, p: 60 + p}


def runs(tmp, new, **kw):
    """The three scoring runs. new: truth records that the standard export finds without the limit."""
    base = table(tmp / "b1.tsv", OLD, SAMPLE) + table(tmp / "b2.tsv", {a: OLD[a] for a in ("mc", "pathwalk_exact")}, [EXTRA])
    return (base, table(tmp / "s.tsv", OLD | {"standard_all": new}, SAMPLE, **kw),
            table(tmp / "m.tsv", {"mc": OLD["mc"], "mc_all": lambda r, p: 63 + p}, [SAMPLE[0], EXTRA]))


def test_the_limit_costs(tmp_path):
    x = rm.verdict(LISTS, *runs(tmp_path, lambda r, p: 54 + p + r % 2, wrong=1))
    s = x["standard_without_the_limit"]
    assert s["answer"] == "the limit costs F1" and s["same_run"]["mean"] > 1 and s["same_run"] == s["with_records_gone_as_missed"]
    assert s["comes_back"][SAMPLE[1]] == {"truth_records": 600, "more_true_changes_found": 30, "more_false_calls": 6}
    assert s["comes_back_in_all"]["more_true_changes_found"] == 6 * (24 + 30) / 2
    assert 30 < x["pathwalk_minus_standard"]["part_of_the_lead_that_the_limit_explains_percent"] < 60
    m = x["mc_without_the_limit"]
    assert set(m) == {SAMPLE[0], EXTRA} and m[EXTRA]["same_run"]["mean"] > 1 and "answer" not in m[EXTRA]
    assert set(x["f1"]["standard_all"]) == set(SAMPLE) and x["regions_of_the_sample"] == 6 and x["people"][EXTRA] == 6


def test_the_other_answers():
    assert rm.answer(-2, -3, -1) == "the limit helps" and rm.answer(0.1, -0.9, 0.9) == "little either way"
    assert rm.answer(0.5, -1.2, 0.9) == rm.answer(2, -0.1, 4) == rm.answer(0.9, 0.1, 1.7) == rm.answer(-2, -4, 0.1) == "open"


def test_both_ways_have_to_agree(tmp_path):
    """A new panel must not gain because truth records are gone: 20 of 100 are gone here, and the old panel had found 5 of them."""
    base, _, m = runs(tmp_path, lambda r, p: 0)
    there = OLD | {"standard": lambda r, p: 45 + p, "standard_all": lambda r, p: 49 + p + r % 2}
    x = rm.verdict(LISTS, base, table(tmp_path / "s.tsv", there, SAMPLE, records=80), m)["standard_without_the_limit"]
    assert x["truth_records"][SAMPLE[0]] == {"gone": 120, "gained": 0}
    assert x["same_run"]["answer"] == "the limit costs F1" and x["with_records_gone_as_missed"]["mean"] < 0 and x["answer"] == "open"


def test_a_small_lead_is_not_explained(tmp_path):
    base, s, m = runs(tmp_path, lambda r, p: 50 + p)
    level = OLD | {"pathwalk_exact": OLD["standard"]}
    base[0] = table(tmp_path / "b1.tsv", level, SAMPLE)[0]
    x = rm.verdict(LISTS, base, table(tmp_path / "s.tsv", level | {"standard_all": lambda r, p: 40 + p + r % 2}, SAMPLE), m)
    assert str(x["pathwalk_minus_standard"]["part_of_the_lead_that_the_limit_explains_percent"]).startswith("not said")
    s = x["standard_without_the_limit"]
    assert s["answer"] == "the limit helps" and s["same_run"]["regions_that_lose_more_than_1_point"] == SAMPLE


def test_every_region_is_scored_or_named(tmp_path):
    base, s, m = runs(tmp_path, lambda r, p: 54 + p)
    with pytest.raises(SystemExit, match="no table and no reason"):
        rm.verdict(LISTS, base[1:], s, m)
    with pytest.raises(SystemExit, match="no table without the limit for chr1"):
        rm.verdict(LISTS, base, table(tmp_path / "t.tsv", OLD | {"standard_all": lambda r, p: 54}, SAMPLE[1:]), m)
    with pytest.raises(SystemExit, match="HPRC's route in chr2"):
        rm.verdict(LISTS, base, s, table(tmp_path / "n.tsv", {"mc": OLD["mc"], "mc_all": OLD["mc"]}, SAMPLE[:1]))
    one = table(tmp_path / "b3.tsv", OLD, SAMPLE[1:]) + base[1:]
    x = rm.verdict(LISTS, one, s, m, {SAMPLE[0]: "its scoring check did not pass"})
    assert x["regions_of_the_sample"] == 5 and x["left_out"] == {SAMPLE[0]: "its scoring check did not pass"} and set(x["mc_without_the_limit"]) == {EXTRA}
    few = table(tmp_path / "b4.tsv", OLD, SAMPLE[:1], alone=19) + one
    assert rm.verdict(LISTS, few, s, m)["left_out"] == {SAMPLE[0]: "fewer than 5 people who count"}


def test_nobody_is_named(tmp_path):
    random.seed(1)
    x = json.dumps(rm.verdict(LISTS, *runs(tmp_path, lambda r, p: 54 + p + random.randint(0, 3))))
    assert not any(p in x for p in PEOPLE)
