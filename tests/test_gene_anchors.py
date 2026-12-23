"""Gene benchmark B02: which assembled haplotypes could name their copies by place. Invented contigs only."""
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier"))
from gene_benchmark import anchors as a  # noqa: E402

ONE, TWO = ("c1", 400, 430), ("c1", 600, 630)


def data(**kw):
    return {"lengths": {"c1": 1000, "c2": 1000}, "segdups": {"c1": [(300, 500, ""), (450, 700, "")]}, "gaps": {},
            "flagger_hifi": {}, "flagger_ont": {}, "nucflag": {}, "mappable_hifi": {}, "mappable_ont": {}, **kw}


def test_a_haplotype_passes_only_with_a_clean_contig_across_the_block():
    assert a.judge([ONE, TWO], data(), 100) == "passes"
    assert a.judge([], data(), 100) == "gene_not_annotated"
    assert a.judge([ONE, ("c2", 0, 30)], data(), 100) == "copies_on_several_contigs"
    assert a.judge([ONE, TWO], data(), 301) == "unique_sequence_not_reached"
    assert a.judge([ONE, TWO], data(gaps={"c1": [(750, 751, "")]}), 100) == "gap"
    assert a.judge([ONE, TWO], data(gaps={"c1": [(800, 801, "")]}), 100) == "passes"   # past the anchor
    assert a.judge([ONE, TWO], data(flagger_ont={"c1": [(500, 510, "Col")]}), 100) == "flagger_ont"
    assert a.judge([ONE, TWO], data(nucflag={"c1": [(500, 510, "COLLAPSE_VAR")]}), 100) == "nucflag"
    assert a.judge([ONE, TWO], data(nucflag={"c1": [(500, 510, "HET")]}), 100) == "passes"


def test_a_short_unique_island_does_not_end_the_block():
    islands = data(segdups={"c1": [(300, 700, ""), (740, 950, "")]})
    assert a.judge([ONE, TWO], islands, 40) == "passes"
    assert a.judge([ONE, TWO], islands, 41) == "passes"
    assert a.judge([ONE, TWO], islands, 60) == "unique_sequence_not_reached"


def test_readers_and_mappable_share():
    genes = a.read_genes(["##gff\n", "c1\tCAT\tgene\t401\t430\t.\t+\t.\tID=x;gene_name=SMN1;level=2\n",
                          "c1\tCAT\tgene\t1\t9\t.\t+\t.\tID=y;gene_name=SMN1P1\n",
                          "c1\tCAT\texon\t401\t410\t.\t+\t.\tgene_name=SMN1\n"])
    assert genes == {"SMN1": [ONE]}
    assert a.read_bed(["track name=x\n", "#chr\tstart\tend\n", "c1\t1\t5\n"]) == {"c1": [(1, 5, "")]}
    assert a.mappable_share([ONE], {"c1": [(0, 415, "")]}) == 0.5 and a.mappable_share([ONE], {}) == 0


def test_file_choice_and_summary():
    names = ["d/X.conservative.canonical.no_Hap.hap1.bed", "d/X.conservative.canonical.no_Hap.hap1.bed.1",
             "d/X.canonical.no_Hap.hap1.bed", "d/X_mat_hprc_r2_v1.0.1.gaps.bed"]
    assert a.pick(names, a.FILES["flagger_ont"][1], 1) == names[0]
    assert a.pick(names, a.FILES["gaps"][1], 2) == names[3] and a.pick(names, a.FILES["gaps"][1], 1) is None
    with pytest.raises(ValueError):
        a.pick(["a/" + names[0], "b/" + names[0]], a.FILES["flagger_ont"][1], 1)
    good = data(genes={"SMN1": [TWO], "SMN2": [ONE]})
    rows = a.rows_for("p", 1, good, [100]) + a.rows_for("p", 2, good, [100]) + a.rows_for("q", 1, None, [100])
    s = a.summary(rows)["SMN", 100]
    assert (s["passes"], s["missing_file"], s["donors"], s["donors_both_pass"]) == (2, 1, 2, 1)
    assert a.summary(rows)["CYP2D6", 100]["gene_not_annotated"] == 2
