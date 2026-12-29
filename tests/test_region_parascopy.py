"""What Parascopy analyses and its calls as the gene table reads them, on invented data (pipeline/benchmark/frontier/region_screen/region_parascopy.py)."""
import gzip
import json
import random
import sys
from collections import Counter
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "pipeline/benchmark/frontier/region_screen"), str(ROOT / "pipeline/benchmark/frontier")]
import region_genes as rg  # noqa: E402
import region_parascopy as rp  # noqa: E402

rnd = random.Random(5)
SEQ = "".join(rnd.choice("ACGT") for _ in range(1_000))   # GRCh38 from 100 to 1,100
KEYS = "GT:PGT:PGQ:DP:GQ:FILT"


def line(pos, ref_len, alt, sample, keys=KEYS):
    return f"chr1\t{pos + 1}\t.\t{SEQ[pos - 100:pos - 100 + ref_len]}\t{alt}\t0\tPASS\tpos2=chr1:9:+\t{keys}\t{sample}\n"


def person(folder, lines, stretches):
    folder.mkdir(parents=True)
    with gzip.open(folder / "variants.vcf.gz", "wt") as fh:
        fh.write("#header\n" + "".join(lines))
    with gzip.open(folder / "res.samples.bed.gz", "wt") as fh:
        fh.write("#header\n" + "".join(f"chr1\t{s}\t{e}\tL\tP\tPASS\t{total}\t9\tPASS\t{each}\t9\ti\t{copies}\n" for s, e, total, each, copies in stretches))


def test_the_genes_of_a_region_are_analysed_as_far_as_they_lie_in_its_window(tmp_path, capsys):
    (tmp_path / "w.json").write_text(json.dumps({"regions": {"chr1:101-200": {"window": "chr1:50-300"}}}))
    (tmp_path / "s.json").write_text(json.dumps({"regions": [{"region": "chr1:101-200", "genes": [["IN", 1], ["OUT", 1]]}]}))
    with gzip.open(tmp_path / "g.gtf.gz", "wt") as fh:
        for g, a, b in (("IN", 91, 150), ("OUT", 180, 301), ("NOT_LISTED", 60, 250)):
            fh.write(f'1\tx\tgene\t{a}\t{b}\t.\t+\t.\tgene_name "{g}"; gene_biotype "protein_coding";\n')
    rp.places(*(str(tmp_path / x) for x in ("w.json", "g.gtf.gz", "s.json", "o.json")), ["chr1:101-200"])
    assert capsys.readouterr().out == "chr1\t90\t200\tchr1_101-200\n"
    assert json.loads((tmp_path / "o.json").read_text())["chr1:101-200"] == {
        "window": ["chr1", 50, 300], "analysed": ["chr1", 90, 200], "genes": ["IN"], "genes_beyond_the_window": ["OUT"]}


def test_calls_become_lines_that_the_gene_table_reads(tmp_path):
    ref = SEQ[100]
    alt = "ACGT".replace(ref, "")[0]
    person(tmp_path / "P", [
        line(200, 1, alt, "0/1:0/0/0/1:40:60:33:"),
        line(300, 2, "N", "0/0/1/1:7:60:UnknownPsCN", "PGT:PGQ:DP:FILT"),   # only the genotype of all copies
        line(320, 1, "N", "0/1:0/0/0/1:40:60:0:LowReadDepth,StrandBias"),
        line(400, 5, "N", "0/1:0/0/0/1:40:60:5:"), line(402, 1, "N", "1/1:1/1:40:60:50:"),   # they overlap: the surer one stays
        line(90, 1, "N", "0/1:0/1:1:1:1:"), line(1_099, 1, "N", "0/1:0/1:1:1:1:").replace(f"\t{SEQ[-1]}\t", f"\t{SEQ[-1]}A\t")],          # outside the window
        [(100, 500, 4, "2,2", "chr1:601-900:+,chr2:1-9:+"), (500, 600, "*", "*", "*")])
    n = Counter()
    rows, gaps = rp.one(str(tmp_path / "P"), "chr1", 100, 1_100, SEQ, n)
    assert gaps == [(500, 600), (900, 1_100)]
    got = [(int(f[1]) - 1, len(f[3]), f[9]) for f in (r.split("\t") for r in rows)]
    assert got == [(200, 1, "0/1:33:0/0/0/1:40:."), (300, 2, "./.:0:0/0/1/1:7:UnknownPsCN"), (320, 1, "0/1:0:0/0/0/1:0:LowReadDepth,StrandBias"),
                   (402, 1, "1/1:50:1/1:40:."),
                   (500, 100, "./.:0:.:0:."), (900, 200, "./.:0:.:0:.")]
    assert n["overlapping_lines_left_out"] == 1 and n["genotype_names_a_copy"] == 3 and n["copy_left_open"] == 1
    (tmp_path / "p.vcf").write_text("\n".join([rp.HEAD + "\tP", *rows]) + "\n")
    haps, silent, spans = rg.answers(str(tmp_path / "p.vcf"), 100, 0)[:3]
    assert haps == ([(302, 303, "N")], [(100, 101, alt), (220, 221, "N"), (302, 303, "N")])
    assert (400, 500) in silent and (800, 1_000) in silent and (100, 101) not in silent


def test_a_region_without_calls_is_one_stretch_without_an_answer(tmp_path):
    rows, gaps = rp.one(str(tmp_path / "nobody"), "chr1", 100, 1_100, SEQ, Counter())
    assert gaps == [(100, 1_100)] and len(rows) == 1 and rows[0].split("\t")[3] == SEQ


def test_a_line_that_does_not_fit_the_reference_stops_the_run(tmp_path):
    person(tmp_path / "P", [line(200, 1, "N", "0/1:0/1:1:1:1:").replace(f"\t{SEQ[100]}\t", "\tNN\t")], [])
    with pytest.raises(SystemExit, match="does not fit"):
        rp.one(str(tmp_path / "P"), "chr1", 100, 1_100, SEQ, Counter())


def test_what_most_people_have():
    assert rp.most([(10, 20), (15, 30), (12, 18)], 3, 0, 40) == [[0, 12], [20, 40]]
    assert rp.most([(10, 20), (0, 40)], 2, 0, 40) == [[0, 10], [20, 40]]


def test_stretches_that_another_limit_would_have_skipped(tmp_path):
    (tmp_path / "em_use_psv_sample.csv").write_text("# If PSV has less than 30\n" + "".join(
        f"# Group 02-0{i}:\n" + "#    P: 1-2   agCN 4\n" * k for i, k in enumerate((60, 35, 9))) + "# Too few samples (9 < 30).\n")
    (tmp_path / "em_f_values.csv").write_text("region_group\tpsv\tn_samples\tuse_in_em\tinfo_content\tcopy1\tcopy2\tcopy3\n"
                                              "a\tb\t60\tT\t1\t0.97\t0.96\na\tb\t60\tT\t1\t0.97\t0.5\na\tb\t9\tF\t*\t*\t*\n")
    assert rp.fitted(str(tmp_path)) == {"stretches": 3, "people_with_the_usual_number": {"lowest": 9, "median": 35},
                                        "stretches_with_fewer_people_than": {10: 1, 20: 1, 30: 1, 40: 2, 50: 2}, "markers": 3, "markers_that_can_be_trusted": 1}
    assert rp.fitted(str(tmp_path / "none")) is None


def results(folder, genotype="0/1", clock="0:01", marks="FewReliable;NoReliable", few="LowReadDepth,StrandBias", more=()):
    person(folder / "chr1_1-9", [line(110, 1, "T", f"{genotype}:.:.:9:9:{few}")], [(100, 200, 4, "2,2", "chr1:9-9:+")])
    (folder / "chr1_1-9/took.tsv").write_text(clock)
    with gzip.open(folder / "chr1_1-9/r.bed.gz", "wt") as fh:
        fh.write(f"## command at {clock}\nchr1\t1\t{marks}\t2,2\n")
    for f in more:
        (folder / f).write_text("x")
    return str(folder)


def test_same_results_may_differ_in_commands_times_and_the_order_of_marks(tmp_path, capsys):
    a = results(tmp_path / "a")
    for b, moved in ((results(tmp_path / "b", clock="9:59"), 0), (results(tmp_path / "c", marks="NoReliable;FewReliable", few="StrandBias,LowReadDepth"), 2)):
        rp.main(["same", a, b])
        assert json.loads(capsys.readouterr().out) == {"files": 3, "lines": 5, "different": 0, "lines_with_marks_in_another_order": moved}


@pytest.mark.parametrize("other", [{"genotype": "1/1"}, {"marks": "NoReliable"}, {"marks": "NoReliable;HighCN"}, {"marks": "NoReliable,FewReliable"},
                                   {"marks": "NoReliable;FewReliable", "genotype": "1/0"}, {"more": ["one_file_more"]}])
def test_any_other_difference_in_the_results_is_an_error(tmp_path, other):
    with pytest.raises(SystemExit, match="DIFFERENT"):
        rp.main(["same", results(tmp_path / "a"), results(tmp_path / "b", **other)])


def test_only_known_marks_change_places():
    for x in ("T,C", "2,1", "NAME_B;NAME_A", "FewReliableX;AnyMark", "x=NoReliable;b=FewReliable"):
        assert rp.one_order(x) == x
    assert rp.one_order("4 PASS 1.0 2,2 NoReliable;FewReliable 1,1") == "4 PASS 1.0 2,2 FewReliable;NoReliable 1,1"


def test_the_faster_sum_gives_scipys_bits():
    pytest.importorskip("scipy")
    import quick_logsumexp as q
    assert q.differs(q.rows(20_000)) is None
    np = q.np
    assert q.fast(np.array([-np.inf, -np.inf])) == -np.inf and np.isnan(q.fast(np.array([np.nan, 1.0])))
    x = np.arange(6.0).reshape(2, 3)
    assert (q.fast(x, axis=1) == q.slow(x, axis=1)).all() and q.fast((0.0, -1.0), b=(1, -1)) == q.slow((0.0, -1.0), b=(1, -1))
