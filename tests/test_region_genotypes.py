"""Which path-walk goes on, and what the run cost (pipeline/benchmark/frontier/region_screen/region_genotypes.py)."""
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "pipeline/benchmark/frontier/region_screen"))
import region_genotypes as rg  # noqa: E402
import region_panels as rp  # noqa: E402

HEAD = "region person arm status tp_truth fn tp_call fp".split()


def table(tmp_path, ahead, truth=1000, extra=()):
    """Three regions, two people. The defaults find `ahead` more of 1,000 changes than --exact, per region; nothing is wrong."""
    rows = [HEAD]
    for r, d in enumerate(ahead):
        for p in "ab":
            for arm, tp in ((rg.EXACT, truth * 9 // 10), (rg.DEFAULT, truth * 9 // 10 + d), ("mc", truth)):
                rows.append([f"r{r}", p, arm, "called", tp, truth - tp, tp, 0])
    path = tmp_path / "t.tsv"
    path.write_text("".join("\t".join(map(str, r)) + "\n" for r in rows + list(extra)))
    return str(path)


@pytest.mark.parametrize("ahead, arm", [
    ((0, 0, 0), rg.EXACT),
    ((5, 5, 5), rg.EXACT),         # better everywhere, by about 0.3 points
    ((20, 20, -5), rg.DEFAULT),    # about 0.6 points on average, better in two of three
    ((90, -5, -5), rg.EXACT),      # more than 0.5 points on average, but from one region
])
def test_exact_goes_on_unless_the_defaults_are_clearly_better(tmp_path, ahead, arm):
    assert rg.choose(table(tmp_path, ahead))["arm"] == arm


def test_a_failed_run_counts_as_nothing_found(tmp_path):
    path = Path(table(tmp_path, (0, 0, 0)))
    lines = path.read_text().replace(f"r0\ta\t{rg.EXACT}\tcalled\t900\t100\t900\t0", f"r0\ta\t{rg.EXACT}\tfailed\t0\t1000\t0\t0")
    path.write_text(lines)
    got = rg.choose(str(path))
    assert got["by_region"]["r0"] > 40 and got["by_region"]["r1"] == 0
    assert got["arm"] == rg.EXACT   # ahead in one region only


def test_people_with_few_changes_do_not_count(tmp_path):
    few = [["r0", "c", arm, "called", tp, 10 - tp, tp, 0] for arm, tp in ((rg.EXACT, 0), (rg.DEFAULT, 10))]
    got = rg.choose(table(tmp_path, (0, 0, 0), extra=few))
    assert got["people"]["r0"] == 2 and got["by_region"]["r0"] == 0


@pytest.mark.parametrize("extra", [
    [["r0", "c", rg.EXACT, "called", 50, 0, 50, 0]],                                                          # one version only
    [["r0", "c", rg.EXACT, "called", 50, 0, 50, 0], ["r0", "c", rg.DEFAULT, "called", 50, 9, 50, 0]],         # different truth
    [["r3", "a", rg.EXACT, "called", 50, 0, 50, 0], ["r3", "a", rg.DEFAULT, "called", 50, 0, 50, 0]],         # a fourth region
])
def test_an_incomplete_table_decides_nothing(tmp_path, extra):
    with pytest.raises(SystemExit):
        rg.choose(table(tmp_path, (0, 0, 0), extra=extra))


def test_costs_are_kept_apart_and_name_nobody(tmp_path):
    (tmp_path / "steps.tsv").write_text("count_words\t60\t200\t5\nindex.chr1_1-9\t10\t30\t7\nextract.HG1\t100\t700\t9\nextract.HG2\t200\t900\t4\n"
                                        "genotype.chr1_1-9.HG1\t5\t20\t1\ngenotype.chr1_1-9.HG2\t7\t40\t3\n")
    got = rg.costs(str(tmp_path / "steps.tsv"))
    assert got["extract"] == {"": {"runs": 2, "seconds": 150, "processor_seconds": 800, "most_mb": 9}}
    assert got["genotype"] == {"chr1_1-9": {"runs": 2, "seconds": 6, "processor_seconds": 30, "most_mb": 3}}
    assert got["index"]["chr1_1-9"]["runs"] == 1 and "HG" not in str(got)


def test_words_come_from_the_window_and_every_panel(tmp_path):
    pysam = pytest.importorskip("pysam")
    window = "ACGTTGCATCGGATTACAGATTTACCGATCATAGGCTTACGG"
    here = tmp_path / "regions" / "chr7_100-142"
    (here / "panels").mkdir(parents=True); (tmp_path / "words").mkdir()
    (here / "region.fa").write_text(f">GRCh38#0#chr7:100-142\n{window}\n>S1#1#c:0-9\nACGT\n")
    rp.reference(str(here / "region.fa"), str(here / "ref.fa")); pysam.faidx(str(here / "ref.fa"))
    for i, arm in enumerate(rg.ARMS):
        (here / "panels" / f"{arm}.vcf").write_text(f"#CHROM\nchr7\t111\t.\tG\tGA{'T' * i}\t.\tPASS\t.\tGT\t0|1\n")
    (tmp_path / "genome.fa").write_text(">chr1\n" + "ACGGT" * 20 + "\n"); pysam.faidx(str(tmp_path / "genome.fa"))
    (tmp_path / "others.bed").write_text("chr1\t5\t50\tchr1_5-50\n")
    rg.candidates(str(tmp_path))
    got = (tmp_path / "words" / "chr7_100-142.cand.fa").read_text().split()
    assert got[1] == window and len(got) == 2 + 2 * len(rg.ARMS)
    assert got[-1] == "N" * 20 + window[:10] + "GATTTT" + window[11:41]
    assert (tmp_path / "words" / "chr1_5-50.window.fa").read_text() == ">region\n" + ("ACGGT" * 20)[5:50] + "\n"
