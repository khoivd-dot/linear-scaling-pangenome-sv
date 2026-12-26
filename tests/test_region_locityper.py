"""Locityper's loci and its answers as changes on GRCh38, on invented sequence (pipeline/benchmark/frontier/region_screen/region_locityper.py)."""
import gzip
import json
import random
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "pipeline/benchmark/frontier/region_screen"), str(ROOT / "pipeline/benchmark/frontier")]
import region_genes as rg  # noqa: E402
import region_locityper as rl  # noqa: E402

rnd = random.Random(3)
R = "".join(rnd.choice("ACGT") for _ in range(60_000))
GENES = {"B": (20_500, 24_000), "A": (15_000, 21_000), "C": (30_000, 33_000)}


def test_genes_that_touch_are_one_locus_and_loci_meet_in_the_middle():
    assert rl.zones(GENES, len(R)) == [(["A", "B"], (0, 15_000, 5_000), (24_000, 27_000, 27_000)),
                                       (["C"], (27_000, 30_000, 27_000), (33_000, 60_000, 43_000))]


def test_a_locus_is_cut_at_words_that_most_haplotypes_have_once():
    spots = rl.zones(GENES, len(R))[1:]
    new = "ACGT".replace(R[27_009], "")[:1] * 5
    haps = {"P1.1": R, "P1.2": R[:27_010] + new + R[27_010:],             # a change at the wished cut moves it for everyone
            "P2.1": R[:26_000] + R[29_990:],                                # the whole left zone is gone
            "P2.2": R + R[26_000:45_000],                                   # the locus is there twice
            "P3.1": R[:31_000] + "N" * 10 + R[31_010:]}
    haps["P3.2"] = R[:31_000] + "".join(rnd.choice("ACGT") for _ in range(20_000)) + R[31_000:]
    ((_, s, e, got, lost),) = rl.cut(R, haps, spots)
    assert (s, e) == (27_010, 43_000)
    assert got == {"P1.1": R[s:e], "P1.2": R[s:e]}
    assert lost == {"an end is missing or there twice": 2, "unknown bases": 1, "under half or over twice as long as GRCh38": 1}


def test_a_locus_that_loses_haplotypes_is_joined_with_its_neighbour(monkeypatch):
    spots = rl.zones(GENES, len(R))
    haps = {"P1.1": R, "P1.2": R[:24_000] + R[30_000:], "P2.1": R[:24_000] + R[30_000:], "P2.2": R}   # half have nothing between B and C
    ((names, s, e, got, lost),) = rl.cut(R, haps, spots)
    assert (names, s, e, lost) == (["A", "B", "C"], 5_000, 43_000, {})
    assert got == {n: h[5_000:len(h) - 17_000] for n, h in haps.items()}
    assert [x[0] for x in rl.cut(R, {"P1.1": R}, spots)] == [["A", "B"], ["C"]]
    monkeypatch.setattr(rl, "LONGEST", 37_000)   # too long together: they stay apart and say what they lost
    assert [(x[0], len(x[3])) for x in rl.cut(R, haps, spots)] == [(["A", "B"], 2), (["C"], 2)]


def test_a_locus_never_holds_unknown_bases_of_grch38():
    haps = {"P1.1": R, "P1.2": R[:24_000] + R[30_000:], "P2.1": R[:24_000] + R[30_000:], "P2.2": R}   # as above, where B and C are joined
    gap = R[:25_000] + "N" * 1_000 + R[26_000:]
    spots = rl.zones(GENES, len(R), [(25_000, 26_000)])
    assert [(x[1][0], x[2][1]) for x in spots] == [(0, 25_000), (27_000, 60_000)]
    assert [(x[0], x[2] <= 25_000 or x[1] >= 26_000, len(x[3])) for x in rl.cut(gap, haps, spots)] == [(["A", "B"], True, 2), (["C"], True, 2)]
    inside = R[:31_000] + "N" * 1_000 + R[32_000:]          # in the gene itself: no locus, and the reason
    assert rl.cut(inside, {"P1.1": R}, rl.zones({"C": GENES["C"]}, len(R), [(31_000, 32_000)]))[0][3:] == ({}, {rl.UNKNOWN: 1})


def test_a_join_that_leaves_nothing_is_undone():
    gap = R[:33_010] + "N" * 1_000 + R[34_010:]             # C has no room for a word before the unknown bases, so no join can help it
    spots = rl.zones(GENES, len(R), [(33_010, 34_010)])
    assert [(x[0], len(x[3])) for x in rl.cut(gap, {"P1.1": R, "P1.2": R}, spots)] == [(["A", "B"], 2), (["C"], 0)]


def test_a_gene_without_a_locus_is_left_out_and_named(tmp_path):
    (tmp_path / "p").mkdir()
    (tmp_path / "s.json").write_text(json.dumps({"regions": [{"region": f"chr{c}:1-2", "genes": [[g, 1] for g in genes]}
                                                             for c, genes in ((1, ["A", "LONG"]), (2, ["GONE"]))]}))
    for c, hap in ((1, R), (2, R[40_000:])):
        (tmp_path / f"p/chr{c}_1-2.fa").write_text(f">GRCh38#0#chr{c}:100-{100 + len(R)}\n{R}\n>P1#1#x\n{hap}\n")
    with gzip.open(tmp_path / "g.gtf.gz", "wt") as fh:
        for c, g, a, b in ((1, "A", 15_000, 21_000), (1, "LONG", 50_000, 70_000), (2, "GONE", 15_000, 21_000)):
            fh.write(f'{c}\tx\tgene\t{a + 101}\t{b + 100}\t.\t+\t.\tgene_name "{g}"; gene_biotype "protein_coding";\n')
    rl.loci(*(str(tmp_path / x) for x in ("p", "g.gtf.gz", "s.json", "o")), ["chr1:1-2", "chr2:1-2"])
    assert list(json.loads((tmp_path / "o/loci.json").read_text())) == ["A"]
    assert json.loads((tmp_path / "o/left_out.json").read_text()) == {"chr1:1-2": {"LONG": "reaches beyond the window"},
                                                                     "chr2:1-2": {"GONE": "no panel haplotype could be cut out"}}


def test_a_place_counts_as_a_copy_from_1_kb_and_90_percent(tmp_path):
    (tmp_path / "loci.bed").write_text("chr1\t100\t5000\tA\tseqs/A.fa\n")
    hit = lambda c, s, e, same: f"A\t4900\t0\t{e - s}\t+\t{c}\t9999999\t{s}\t{e}\t{same}\t{e - s}\t0\n"  # noqa: E731
    (tmp_path / "hits.paf").write_text(hit("chr1", 4000, 6000, 1900) + hit("chr2", 0, 999, 999) + hit("chr2", 50_000, 52_000, 1799)
                                       + hit("chr3", 10, 2010, 1800))
    rl.copies(str(tmp_path), str(tmp_path / "hits.paf"))
    assert (tmp_path / "copies.bed").read_text() == "chr1\t100\t6000\nchr3\t10\t2010\n"


def answers(tmp_path, person, **res):
    """One locus with two records; donor P1's first haplotype is not known in the second."""
    for x in ("panels", "loci", "db/loci/A", f"geno/{person}/loci/A"):
        (tmp_path / x).mkdir(parents=True)
    (tmp_path / "panels/c_100-200.fa").write_text(f">GRCh38#0#c:100-200\n{R[:100]}\n>P1#1#x\n{R[:100]}\n>P1#2#y\n{R[:100]}\n")
    (tmp_path / "loci/loci.json").write_text(json.dumps({"A": {"region": "c:100-200"}}))
    (tmp_path / "loci/loci.bed").write_text("c\t105\t190\tA\tseqs/A.fa\n")
    with gzip.open(tmp_path / "db/loci/A/haplotypes.vcf.gz", "wt") as fh:
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1\nc\t111\t.\tA\tC,G\t60\t.\t.\tGT\t2|1\nc\t121\t.\tA\tAT\t60\t.\t.\tGT\t.|1\n")
    with gzip.open(tmp_path / f"geno/{person}/loci/A/res.json.gz", "wt") as fh:
        json.dump(res, fh)
    rl.calls(*(str(tmp_path / x) for x in ("panels", "loci", "db", "geno", "work")))
    return tmp_path / "work/regions/c_100-200"


def test_the_chosen_haplotypes_become_genotypes_that_the_gene_table_reads(tmp_path):
    here = answers(tmp_path, "X", genotype="P1.1,P1.2", quality=33.33)
    edits, silent, *_ = rg.answers(str(here / "geno/X_locityper.vcf"), 100, 0)
    assert edits == ([(10, 11, "G")], [(10, 11, "C"), (20, 21, "AT")]) and silent == [(20, 21)]   # the known allele counts
    assert rg.answers(str(here / "geno/X_locityper.vcf"), 100, 40)[1] == [(10, 11), (20, 21)]
    assert [x.split("\t")[9] for x in (here / "panels/locityper.vcf").read_text().splitlines()[2:]] == ["2|1", ".|1"]


def test_the_reference_is_a_haplotype_too(tmp_path):
    here = answers(tmp_path, "X", genotype="GRCh38,P1.2", quality=5)
    assert rg.answers(str(here / "geno/X_locityper.vcf"), 100, 0)[:2] == (([], [(10, 11, "C"), (20, 21, "AT")]), [])


def test_no_choice_is_no_answer(tmp_path):
    here = answers(tmp_path, "X", total_reads=0, quality=0, warnings=["NoReads"])
    assert rg.answers(str(here / "geno/X_locityper.vcf"), 100, 0)[:2] == (([], []), [(10, 11), (20, 21)])


def test_a_locus_that_failed_is_no_answer_and_is_counted(tmp_path):
    here = answers(tmp_path, "X", genotype="P1.1,P1.2", quality=33)
    (tmp_path / "geno/X/loci/A/res.json.gz").unlink()
    rl.calls(*(str(tmp_path / x) for x in ("panels", "loci", "db", "geno", "work")))
    assert rg.answers(str(here / "geno/X_locityper.vcf"), 100, 0)[:2] == (([], []), [(10, 11), (20, 21)])
    (tmp_path / "loci/left_out.json").write_text("{}")
    (tmp_path / "loci/copies.bed").write_text("c\t105\t190\n")
    (tmp_path / "steps.tsv").write_text("loci\t1\t1\t1\n")
    rl.summary(*(str(tmp_path / x) for x in ("loci", "work", "geno", "steps.tsv", "s.json")))
    x = json.loads((tmp_path / "s.json").read_text())["loci"]["A"]
    assert (x["people"], x["answered"], x["failed"], x["quality"]) == (1, 0, 1, None)


def test_a_person_of_the_panel_stops_the_run(tmp_path):
    with pytest.raises(SystemExit, match="in the panel"):
        answers(tmp_path, "P1", genotype="P1.1,P1.2", quality=1)
