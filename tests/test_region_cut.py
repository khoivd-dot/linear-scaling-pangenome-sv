import sys
import types
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "pipeline" / "benchmark" / "frontier" / "region_screen"))
import region_cut  # noqa: E402

SEQ = "ACGTTGCAAC" * 200
PEOPLE = ["P1", "P2", "P3", "P4", "P5"]


def snv(pos0, carriers):
    ref = SEQ[pos0]
    return pos0, ref, "ACGT"[("ACGT".index(ref) + 1) % 4], carriers


def deletion(a, b, carriers):
    return a, SEQ[a:b], SEQ[a], carriers


def write(path, records):
    """records: (start0, ref, alt, haplotypes 0 to 9 that carry it)"""
    with open(path, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n" + "\t".join("#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split() + PEOPLE) + "\n")
        for p0, ref, alt, car in sorted(records, key=lambda r: r[:3]):
            gt = [f"{int(2 * i in car)}|{int(2 * i + 1 in car)}" for i in range(5)]
            fh.write("\t".join(["chr1", str(p0 + 1), ".", ref, alt, "60", "PASS", ".", "GT"] + gt) + "\n")
    return str(path)


@pytest.fixture
def ref(monkeypatch):
    class Fasta:
        def __init__(self, path):
            pass

        def fetch(self, chrom):
            return SEQ
    monkeypatch.setitem(sys.modules, "pysam", types.SimpleNamespace(FastaFile=Fasta))
    return "ref.fa"


def rows(path):
    return [line.rstrip("\n").split("\t") for line in open(path) if line[0] != "#"]


def test_one_long_deletion_no_longer_joins_the_sites_under_it(tmp_path, ref):
    small = [snv(p, {1, 2}) for p in (300, 500, 700)] + [snv(1500, {0, 3})]
    vcf = write(tmp_path / "in.vcf", small + [deletion(200, 900, {0})])
    x = region_cut.compare(vcf, ref, str(tmp_path / "w"), [500, 5000])
    assert x["uncut"]["sites"] == 2 and x["uncut"]["longest_site"] >= 700
    c = x["longer_than_500"]
    assert (c["sites"], c["set_aside"], c["bases_under_them"], c["longest_site"], c["same_file"]) == (4, 1, 700, 2, False)
    assert c["changes"] == {"in_the_panel": 8, "set_aside": 1, "beside_them": 0, "new": 0} and x["uncut"]["changes"] == 9
    got = {r[1]: r[9:] for r in rows(tmp_path / "w" / "cut500.vcf")}
    assert got["300"] == [".|1", "1|0", "0|0", "0|0", "0|0"] and got["1500"] == ["1|0", "0|1", "0|0", "0|0", "0|0"]
    aside = rows(tmp_path / "w" / "cut500.aside.vcf")
    assert len(aside) == 1 and aside[0][9:] == ["1|0", "0|0", "0|0", "0|0", "0|0"]
    assert x["longer_than_5000"]["same_file"] and x["longer_than_5000"]["set_aside"] == 0


def test_nothing_long_gives_the_same_bytes(tmp_path):
    vcf = write(tmp_path / "in.vcf", [snv(300, {1}), deletion(400, 500, {2})])
    region_cut.cut(vcf, str(tmp_path / "out.vcf"), str(tmp_path / "aside.vcf"), 100)   # 100 bases are not more than 100
    assert region_cut.same(vcf, tmp_path / "out.vcf") and not rows(tmp_path / "aside.vcf")


def test_the_limit_on_missing_haplotypes_counts_calls_that_overlap(tmp_path):
    def aside(*dels):
        vcf = write(tmp_path / "in.vcf", [snv(300, {9})] + [deletion(*d) for d in dels])
        region_cut.cut(vcf, str(tmp_path / "out.vcf"), str(tmp_path / "aside.vcf"), 100)
        return [int(r[1]) - 1 for r in rows(tmp_path / "aside.vcf")]
    assert aside((200, 900, {0, 1})) == [200]                       # 2 of 10 haplotypes
    assert aside((200, 900, {0, 1, 2})) == []                       # a common deletion stays an allele
    assert aside((200, 900, {0, 1}), (250, 700, {2})) == [200]      # the longest first, then there is no room
    assert aside((200, 900, {0, 1}), (1000, 1300, {2, 3})) == [200, 1000]


def test_a_call_that_shares_a_site_with_the_edge_of_its_own_deletion_goes_to_the_second_file(tmp_path, ref):
    vcf = write(tmp_path / "in.vcf", [snv(190, {0}), snv(210, {4}), deletion(200, 900, {0})])
    c = region_cut.compare(vcf, ref, str(tmp_path / "w"), [500])["longer_than_500"]["changes"]
    assert c == {"in_the_panel": 1, "set_aside": 1, "beside_them": 1, "new": 0}
    assert [(int(r[1]) - 1, r[9]) for r in rows(tmp_path / "w" / "cut500.second.vcf")] == [(190, "1|0"), (200, "1|0")]


def test_several_alleles_in_one_record(tmp_path):
    r = SEQ[200:900]
    p = tmp_path / "in.vcf"
    p.write_text("\t".join("#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split() + PEOPLE) + "\n"
                 + "\t".join(["chr1", "201", ".", r, "A,AC", "60", "PASS", ".", "GT", "1|0", "2|2", "2|2", "0|.", "0|0"]) + "\n")
    region_cut.cut(str(p), str(tmp_path / "out.vcf"), str(tmp_path / "aside.vcf"), 100)
    assert rows(tmp_path / "out.vcf")[0][9:] == [".|0", "2|2", "2|2", "0|.", "0|0"]
    assert [(x[4], x[9:]) for x in rows(tmp_path / "aside.vcf")] == [("A", ["1|0", "0|0", "0|0", "0|0", "0|0"])]
