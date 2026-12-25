"""Sites of a Minigraph-Cactus graph as records on GRCh38 (pipeline/benchmark/frontier/region_screen/region_panels.py)."""
import gzip
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "pipeline/benchmark/frontier/region_screen"))
import region_panels as rp  # noqa: E402

#        1:0      2:10  3:12     4:20   5:23      6:31
NODES = {"1": "ACGTTGCATC", "2": "GG", "3": "TTACCGAT", "4": "CAT", "5": "AGGCTTAC", "6": "GATTACAGAT", "7": "C", "8": "TTTTT"}
REF = "".join(NODES[n] for n in "123456")


def build(tmp_path, alt, walk, gt="0|1"):
    """GRCh38 and one person; one site from node 1 to node 6 whose second allele is alt."""
    (tmp_path / "in.fa").write_text(f">GRCh38#0#chr7:1000-{1000 + len(REF)}\n{REF}\n>S1#1#c1:0-9\n{REF}\n>S1#2#c2:0-9\n{REF}\n")
    with gzip.open(tmp_path / "g.gfa.gz", "wt") as fh:
        fh.write("H\tVN:Z:1.1\n" + "".join(f"S\t{k}\t{v}\n" for k, v in NODES.items()))
    with gzip.open(tmp_path / "v.vcf.gz", "wt") as fh:
        fh.write("##x\n" + "\t".join("#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT S1".split()) + "\n")
        fh.write("\t".join(["chr7", "11", ">1>6", REF[10:31], alt, "60", ".", f"AC=1;AT=>1>2>3>4>5>6,{walk};LV=0", "GT", gt]) + "\n")
    got = rp.sites(str(tmp_path / "in.fa"), str(tmp_path / "v.vcf.gz"), str(tmp_path / "g.gfa.gz"), str(tmp_path / "o.vcf"))
    return got, [x.split("\t") for x in (tmp_path / "o.vcf").read_text().splitlines() if x[0] != "#"]


def test_a_site_is_taken_apart_at_the_nodes_it_shares_with_grch38(tmp_path):
    # GG replaced by C, node 4 (CAT) deleted: two records and not one of 21 bases
    got, rows = build(tmp_path, "C" + NODES["3"] + NODES["5"], ">1>7>3>5>6")
    assert got == {"sites": 1, "alleles": 1, "records": 2}
    assert [(int(r[1]), r[3], r[4], r[9]) for r in rows] == [(1011, "GG", "C", "0|1"), (1020, "TCAT", "T", "0|1")]


def test_an_insertion_gets_the_base_before_it_and_a_missing_haplotype_stays_missing(tmp_path):
    _, rows = build(tmp_path, "GG" + "TTTTT" + REF[12:31], ">1>2>8>3>4>5>6", gt=".|1")
    assert [(int(r[1]), r[3], r[4], r[9]) for r in rows] == [(1012, "G", "GTTTTT", ".|1")]


def test_a_stretch_walked_backwards_is_not_taken_for_the_same_stretch(tmp_path):
    back = rp.revcomp(NODES["3"])
    _, rows = build(tmp_path, "GG" + back + REF[20:31], ">1>2<3>4>5>6")
    assert [(int(r[1]), r[3], r[4]) for r in rows] == [(1013, NODES["3"], back)]


def test_a_walk_that_does_not_spell_its_allele_stops(tmp_path):
    with pytest.raises(SystemExit, match="do not give back"):
        build(tmp_path, "A" * 21, ">1>7>3>5>6")


def test_shared_nodes_keep_the_most_bases():
    walk = lambda names: [(">" + n, NODES[n]) for n in names]
    assert rp.shared(walk("234"), walk("342")) == [(1, 0), (2, 1)]      # node 3 and 4, not the short node 2
    assert rp.shared(walk("2323"), walk("23")) == []                    # met twice in GRCh38: no way to say which


def test_the_seqfile_starts_with_grch38_and_refuses_a_split_haplotype(tmp_path):
    fa = tmp_path / "in.fa"
    fa.write_text(">GRCh38#0#chr7:5-9\nACGT\n>S1#1#c1_rc:0-4\nACGA\n>S1#2#c2:0-4\nACGG\n")
    rp.seqfile(str(fa), str(tmp_path / "d"))
    lines = (tmp_path / "d/seqfile").read_text().split()
    assert lines[::2] == ["GRCh38", "S1#1", "S1#2"]
    assert [Path(p).read_text().splitlines()[0] for p in lines[1::2]] == [">chr7", ">c1_rc", ">c2"]
    fa.write_text(fa.read_text() + ">S1#2#c3:0-4\nACGG\n")
    with pytest.raises(SystemExit, match="two sequences"):
        rp.seqfile(str(fa), str(tmp_path / "d"))


def test_the_summary_names_panels_and_nobody(tmp_path):
    (tmp_path / "steps.tsv").write_text("graph_pggb\t58\t103\t381\n")
    (tmp_path / "panel_mc.json").write_text(json.dumps({"records": 3, "samples": ["S1"]}))
    arms = lambda *x: json.dumps({"totals": {"segments_source_differs": 4}, "arms": {k: {"segments": {"matches_source": 3}} for k in x}})
    (tmp_path / "reconstruct.json").write_text(arms("A", "B", "C", "D"))
    (tmp_path / "reconstruct_keep.json").write_text(arms("A"))
    rp.main(["collect", str(tmp_path / "s.json"), str(tmp_path)])
    got = json.loads((tmp_path / "s.json").read_text())[tmp_path.name]
    assert got["steps"] == {"graph_pggb": {"seconds": 58, "cpu_seconds": 103, "peak_memory_mb": 381}}
    assert set(got["panels"]) == {"standard", "standard_keep", "pathwalk", "pathwalk_exact", "mc"}
    assert got["panels"]["mc"]["changed_pieces"] == {"all": 4, "recovered": 3}
    assert "S1" not in json.dumps(got)
    assert got["not_built"] == []
    (tmp_path / "reconstruct_keep.json").unlink(); (tmp_path / "no_panel_standard_keep").write_text("x")
    got = rp.summary(str(tmp_path))
    assert got["not_built"] == ["standard_keep"] and "standard_keep" not in got["panels"] and "mc" in got["panels"]
