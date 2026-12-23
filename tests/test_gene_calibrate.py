"""B06/B09 calibration on invented people: rows are read right, one constant moves at a time, and the simulation is honest."""
import json
import os
import random
import sys

import pytest

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
from gene_benchmark import calibrate, match  # noqa: E402

rng = random.Random(5)
SEQ = "".join(rng.choice("ACGT") for _ in range(40_000))
SEQ = SEQ[:5000] + "GCAAAAAATC" + SEQ[5010:]      # a run of six A at 5002
OTHER = {"A": "C", "C": "G", "G": "T", "T": "A"}
HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"


def snv(p):
    return p + 1, SEQ[p], OTHER[SEQ[p]]


def vcf(path, rows):
    path.write_text(HEAD + "".join(f"c\t{p}\t.\t{r}\t{a}\t60\tPASS\t.\tGT\t{g}\n" for p, r, a, g in rows))


@pytest.fixture
def person(tmp_path):
    (tmp_path / "ref.fa").write_text(f">c\n{SEQ}\n")
    # haplotype 1: the A deletion written at its right end, a het SNV, a pair of SNVs 30 bp apart
    vcf(tmp_path / "t_1.vcf", [(5007, "AA", "A", 1), (*snv(9000), 1), (*snv(20000), 1), (*snv(20030), 1), (*snv(38000), 1)])
    vcf(tmp_path / "t_2.vcf", [(5002, "CA", "C", 1), (*snv(20000), 1)])
    for h in (1, 2):
        (tmp_path / f"t_{h}.bed").write_text("c\t1000\t30000\n")
    (tmp_path / "sd.bed").write_text("c\t19000\t21000\n")
    block = SEQ[20000:20031]
    vcf(tmp_path / "x.vcf", [(5002, "CA", "C", "1/1"), (*snv(9000), "0/1"), (*snv(20000), "1/1"), (*snv(20030), "0/1"),
                             (*snv(25000), "0/1"), (*snv(35000), "0/1")])
    vcf(tmp_path / "y.vcf", [(20001, block, OTHER[block[0]] + block[1:-1] + OTHER[block[-1]], "0/1"),
                             (10001, SEQ[10000], SEQ[10000] + "ACGT" * 20, "0/1")])
    return tmp_path


def test_rows_are_read_as_changes_with_dose_and_haplotypes(person):
    truth, again = calibrate.read_truth(str(person / "t"), "c", SEQ, [("c", 1000, 30000)])
    assert again == 0 and [(t["variant"]["start"], t["dose"], t["haplotypes"]) for t in truth] == [
        (5002, 2, [1, 2]), (9000, 1, [1]), (20000, 2, [1, 2]), (20030, 1, [1])]   # 38000 is outside the mask
    calls = calibrate.read_calls(str(person / "x.vcf"), "c", SEQ)
    assert [(c["dose"], c["haplotypes"]) for c in calls[:2]] == [(2, ["*"]), (1, None)]
    assert len(calibrate.read_calls(str(person / "y.vcf"), "c", SEQ)) == 1        # the 80 bp insertion is an SV


def test_constants_change_one_at_a_time_and_are_restored(person):
    out = calibrate.constants(str(person / "ref.fa"), "c", [
        (str(person / "t"), str(person / "sd.bed"), {"x": str(person / "x.vcf"), "y": str(person / "y.vcf")})])
    assert {k: getattr(match, k) for k in calibrate.GRID} == out["base"] == \
        {"CLUSTER_GAP": 50, "MAX_ITEMS": 10, "JOIN_GAP": 10}
    base, narrow = out["settings"][0]["arms"], out["settings"][1]
    assert base["x"] == {"sd": {"correct_copy": 2},
                         "other": {"correct_copy": 2, "false_call": 1, "unverified_call": 1}}   # 35000 is outside the mask
    assert base["y"]["sd"] == {"correct_copy": 2} and base["y"]["other"] == {"missed.no_record": 2}
    assert (narrow["changed"], narrow["CLUSTER_GAP"]) == ("CLUSTER_GAP", 10)
    assert len(out["settings"]) == 1 + 4 + 3 + 3


def test_choice_follows_the_written_rule():
    def setting(name, value, **classes):
        return {**base, **({name: value} if name else {}), "changed": name, "arms": {"x": {"sd": classes, "other": {}}}}
    base = {"CLUSTER_GAP": 50, "MAX_ITEMS": 10, "JOIN_GAP": 10}
    out = {"truth_units": 1000, "base": base, "settings": [
        setting(None, None, correct_copy=900), setting("CLUSTER_GAP", 10, correct_copy=898),
        setting("CLUSTER_GAP", 20, correct_copy=899), setting("CLUSTER_GAP", 200, correct_copy=890),
        setting("MAX_ITEMS", 6, **{"missed.search_limit": 6}), setting("MAX_ITEMS", 8, **{"missed.search_limit": 5})]}
    assert calibrate.choose(out, "CLUSTER_GAP") == 20
    assert calibrate.choose(out, "MAX_ITEMS") == 8


def test_family_simulation_covers_more_with_more_families(tmp_path):
    donors = [{"family": i, "a": [50 + i, 100], "b": [60 + 2 * i, 100]} for i in range(8)]
    out = calibrate.families(donors, (None, 2), studies=150, reps=200, sizes=(5, 30))
    assert out["true_mean"] == pytest.approx(0.5 * (0.10 + 0.035))
    cell = {(c["events"], c["families"]): c for c in out["cells"]}
    assert cell[None, 30]["coverage"] >= 0.88 and cell[None, 30]["power"] > cell[None, 5]["power"]
    assert cell[2, 30]["power"] < cell[None, 30]["power"]      # two events per donor say less than a hundred
    (tmp_path / "d.json").write_text(json.dumps(donors[:3]))
    calibrate.main(["families", str(tmp_path / "d.json"), str(tmp_path / "o.json"), "--studies", "3", "--reps", "20"])
    assert len(json.loads((tmp_path / "o.json").read_text())["cells"]) == len(calibrate.FAMILIES)
    with pytest.raises(ValueError, match="one donor per family"):
        calibrate.families([donors[0]] * 2)
