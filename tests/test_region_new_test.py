"""The jobs of the test on unused regions (region_new_test.py): the list, the panels with the step and the two counts, on invented sequence."""
import json
import random
import sys
import types
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "pipeline/benchmark/frontier/region_screen"), str(ROOT / "pipeline/benchmark/frontier")]
import heldout  # noqa: E402
import region_new_test as nt  # noqa: E402

RESULTS = str(ROOT / "docs/results")
DRAW = json.loads((ROOT / "docs/results/region_new_test_regions.json").read_text())
MIDDLE, EASY, HARD = "40 to 60%", "60% or more", "20 to 40%"
SEQ = "".join(random.Random(3).choices("ACGT", k=40_000))
NAMES = [f"P{i}" for i in range(10)]   # twenty haplotypes


def everybody(**no):
    return {r: r not in no.get("fails", ()) for g in DRAW["tested"].values() for r in g["drawn"] + g["spares"]} \
        | {r: r not in no.get("fails", ()) for r in DRAW["described_only"][HARD]}


def test_the_drawn_regions_and_their_spares():
    first = nt.regions(DRAW)
    assert {g: len(v) for g, v in first.items()} == {MIDDLE: 30, EASY: 45, HARD: 5} and nt.regions(DRAW, everybody()) == first
    m, e = DRAW["tested"][MIDDLE], DRAW["tested"][EASY]
    got = nt.regions(DRAW, everybody(fails=(m["drawn"][3], e["spares"][0])), without=[m["drawn"][5], e["drawn"][0], DRAW["described_only"][HARD][0]])
    assert len(got[MIDDLE]) == 29 and m["spares"][0] in got[MIDDLE]            # one spare for two, and no other group helps out
    assert len(got[EASY]) == 45 and got[EASY][-1] == e["spares"][1] and len(got[HARD]) == 4
    with pytest.raises(SystemExit, match="not judged"):
        nt.regions(DRAW, {r: True for r in m["drawn"]})


def test_every_drawn_region_has_a_window_and_its_folder(tmp_path, capsys):
    nt.main(["windows", RESULTS, str(tmp_path / "w.json")])
    w = json.loads((tmp_path / "w.json").read_text())
    assert len(w["windows"]) == 93 and set(w["from"].values()) == {"people2", "people3"}
    assert all(c == r.split(":")[0] and a <= nt.place(r)[1] - 45_000 and nt.place(r)[2] + 45_000 <= b for r, (c, a, b) in w["windows"].items())
    nt.main(["regions", RESULTS])
    got = capsys.readouterr().out.split()
    size = [w["windows"][r][2] - w["windows"][r][1] for r in got]
    assert len(got) == len(set(got)) == 80 and size == sorted(size, reverse=True)


def swap(base):
    return "ACGT"[("ACGT".index(base) + 1) % 4]


def export(path, rows):
    """rows: (start0, reference length, {haplotype number: "1" or "."})"""
    with open(path, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n" + "\t".join("#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split() + NAMES) + "\n")
        for p0, n, who in rows:
            ref = SEQ[p0:p0 + n]
            gt = [str(who.get(i, 0)) for i in range(20)]
            fh.write("\t".join(["chr1", str(p0 + 1), ".", ref, ref[0] if n > 1 else swap(ref), "60", "PASS", ".", "GT",
                                *("|".join(gt[i:i + 2]) for i in range(0, 20, 2))]) + "\n")


@pytest.fixture
def work(tmp_path, monkeypatch):
    """Path-walk: small changes under a 12 kb deletion of one haplotype. HPRC's route: no long call, and one site with five missing."""
    monkeypatch.setitem(sys.modules, "pysam", types.SimpleNamespace(FastaFile=lambda path: types.SimpleNamespace(fetch=lambda chrom: SEQ)))
    for x in ("D", "panels"):
        (tmp_path / x).mkdir()
    export(tmp_path / "D/D.vcf", [(5000, 1, {1: 1}), (12_000, 12_001, {0: 1}), (15_000, 1, {2: 1, 3: 1}), (18_000, 1, {4: 1}), (30_000, 1, {5: 1})])
    export(tmp_path / "cactus.vcf", [(5000, 1, {1: 1}), (15_000, 1, {2: 1, 3: 1, **{i: "." for i in range(10, 15)}}), (30_000, 1, {5: 1})])
    with open(tmp_path / "D/D.covered.tsv", "w") as fh:   # five haplotypes were compared from 16,000 on only, one of them in two pieces
        for i in range(20):
            for x, y in ([(16_000, 20_000), (20_000, 40_000)] if i == 10 else [(16_000 if 10 < i < 15 else 0, 40_000)]):
                fh.write(f"chr1\t{x}\t{y}\tP{i // 2}\t{i % 2 + 1}\n")
    for arm, (vcf, _) in nt.ARMS.items():
        heldout.bubbles(str(tmp_path / vcf), "ref.fa", str(tmp_path / f"panels/{arm}.vcf"), str(tmp_path / f"panels/{arm}.alleles.tsv"))
    return tmp_path


def test_the_step_and_the_two_counts(work):
    nt.main(["panels", "chr1:10000-35000", str(work), str(work / "out.json")])
    x = json.loads((work / "out.json").read_text())
    walk, hprc = x["panels"]["pathwalk_exact"], x["panels"]["mc"]
    assert (walk["without"]["sites"], walk["with_the_step"]["sites"], walk["with_the_step"]["set_aside"], walk["with_the_step"]["same_file"]) == (3, 4, 1, False)
    assert hprc["with_the_step"]["same_file"] and hprc["limit"] == hprc["limit_with_the_step"]
    assert hprc["limit"]["window"] == {"sites": 3, "sites_dropped": 1, "changes": 4, "changes_dropped": 2}
    assert hprc["limit"]["region"] == {"sites": 2, "sites_dropped": 1, "changes": 3, "changes_dropped": 2}
    assert walk["limit"]["window"]["sites_dropped"] == 0
    # only the panel that differs is written once more, with its second file
    assert sorted(p.name for p in (work / "panels").iterdir()) == sorted(
        ["pathwalk_exact.vcf", "pathwalk_exact.alleles.tsv", "mc.vcf", "mc.alleles.tsv", "cut10000.vcf", "cut10000.alleles.tsv", "cut10000.second"])
    seen = x["written_as_grch38_but_not_compared"]
    # 5 haplotypes x 6 kb of the region's 25 kb; at 5,000, 12,000 and 15,000 each has a 0 that means "not looked at"
    assert (seen["haplotypes_with_such_a_stretch"], seen["haplotypes"], seen["bases"], seen["percent_of_the_region"]) == (5, 20, 30_000, 6.0)
    assert seen["genotypes"] == {"window": 15, "region": 10} and seen["sites_the_limit_would_drop"] == {"window": 2, "region": 1}


def test_another_panel_than_the_built_one_stops_it(work):
    (work / "panels/mc.vcf").write_text((work / "panels/mc.vcf").read_text().replace("0|1", "1|0", 1))
    with pytest.raises(SystemExit, match="not the mc panel"):
        nt.panels("chr1:10000-35000", str(work))
