import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier", "region_screen"))
import region_words as w  # noqa: E402


def write(path, *rows):
    path.write_text("#head\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))
    return str(path)


def test_counts_of_one_person(tmp_path):
    table = {10: {"T": [("10", "A", "T")]}, 20: {"G": [("20", "C", "G")], "CTT": [("20", "C", "CTT")]}, 30: {"A": [("30", "G", "A")]}}
    panel = write(tmp_path / "p.vcf", ("c", 10, ".", "A", "T", 0, "", "", "GT", "0|1", ".|0"), ("c", 20, ".", "C", "G,CTT", 0, "", "", "GT", "1|1", "2|0"),
                  ("c", 30, ".", "G", "A", 0, "", "", "GT", "0|0", "0|1"))
    have, n = w.carriers(panel, table)
    assert n == 4 and have == {(10, "A", "T"): {1}, (20, "C", "G"): {0, 1}, (30, "G", "A"): {3}}
    geno = write(tmp_path / "g.vcf", ("c", 10, ".", "A", "T", 0, "", "UK=0;MA=0", "GT:GQ", "0/0:3"), ("c", 20, ".", "C", "G,CTT", 0, "", "UK=7;MA=0", "GT:GQ", "0/1:9"),
                 ("c", 30, ".", "G", "A", 0, "", "UK=40;MA=0", "GT:GQ", "1/1:9"))
    sites, called = w.genotyped(geno, table)
    bed = [(0, 100)]
    two = [(bed, {(10, "A", "T"), (20, "C", "G"), (50, "T", "C")}), (bed, {(20, "C", "G")})]
    c = w.person(have, n, sites, called, two, 0, 100, {2: [{0, 1}, {2, 3}]})
    assert c["true", "all"] == 3 and c["true", "in no panel haplotype"] == 1
    assert c["missed", "0"] == 1 and c["wrong copies", "6 to 30"] == 1 and c["wrong calls", "over 30"] == 1
    assert c["not in", 2] == 2                       # half of the two small panels lack each of the two, both lack the third
    outside = w.person(have, n, sites, called, [([(0, 15)], two[0][1]), two[1]], 0, 100, {})
    assert outside["true", "all"] == 1 and outside["wrong calls", "over 30"] == 0
