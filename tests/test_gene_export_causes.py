"""export_causes.py on made-up sequence: two genes that differ in one base, one haplotype that lost a gene, and one with a gene
turned round, written as a deletion and an insertion elsewhere."""
import json
import os
import random
import sys

import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
pytest.importorskip("mappy")
from gene_benchmark import export_causes  # noqa: E402
from pathwalk_call import revcomp  # noqa: E402


def test_causes_on_invented_sequence(tmp_path):
    rnd = random.Random(1)
    seq = lambda n: "".join(rnd.choice("ACGT") for _ in range(n))  # noqa: E731
    flip = lambda s, i: s[:i] + ("A" if s[i] != "A" else "C") + s[i + 1:]  # noqa: E731
    g1 = seq(6000); g2 = flip(g1, 3000)
    a, b, c = seq(15000), seq(20000), seq(15000)
    R = a + g1 + b + g2 + c
    s1, s2 = len(a), len(a + g1 + b)
    lo, hi = s2 - 1000, s2 + 7000
    H = {"1": flip(R, s1 + 2900),                                    # one change in gene 1
         "2": R[:lo] + R[hi:],                                       # gene 2 deleted
         "3": R[:5000] + revcomp(R[lo:hi]) + R[5000:lo] + R[hi:]}    # gene 2 turned round and at another place
    (tmp_path / "in.fa").write_text(f">GRCh38#0#chr5:1000-{1000 + len(R)}\n{R}\n" + "".join(f">{'pq'[int(h) > 2]}#{(int(h) - 1) % 2 + 1}#c\n{s}\n" for h, s in H.items())
                                    + f">q#2#c\n{R}\n")
    head = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tp\tq\n"
    rec = lambda p, r, x, g: f"chr5\t{1000 + p + 1}\t.\t{r}\t{x}\t.\t.\t.\tGT\t{g}\n"  # noqa: E731
    ins = rec(4999, R[4999], R[4999] + revcomp(R[lo:hi]), "0|0\t1|0")
    snp = rec(s1 + 2900, R[s1 + 2900], H["1"][s1 + 2900], "1|0\t0|0")
    (tmp_path / "A.vcf").write_text(head)   # says GRCh38 everywhere
    (tmp_path / "B.vcf").write_text(head + ins + snp + rec(lo - 1, R[lo - 1:hi], R[lo - 1], "0|1\t1|0"))
    (tmp_path / "exports.json").write_text(json.dumps({"arms": {x: {"vcf": x + ".vcf", "covered": None} for x in "AB"}}))
    (tmp_path / "genes.tsv").write_text(f"G1\tchr5\t{1000 + s1}\t{1000 + s1 + 6000}\t+\nG2\tchr5\t{1000 + s2}\t{1000 + s2 + 6000}\t+\n")
    at = 1000 + s1 + 2890
    (tmp_path / "rows.tsv").write_text("arm\tsample\thap\tstart0\tend0\treason\n" + "".join(
        f"{x}\tp\t1\t{at}\t{at + 25}\t{why}\n" for x, why in (("A", "variant_omitted"), ("B", "altered"))))
    (tmp_path / "g.gfa").write_text(f"S\t1\t{a}\nS\t2\t{g1}\nS\t3\t{b}\nS\t4\t{c}\nP\tGRCh38#0#chr5\t1+,2+,3+,2+,4+\t*\n")
    export_causes.main([str(tmp_path / x) for x in ("in.fa", "", "rows.tsv", "o.json")] + ["--genes", str(tmp_path / "genes.tsv"), "--gfa", str(tmp_path / "g.gfa")])
    # A leaves out a change of gene 1 that lies 100 bases from the only base telling the genes apart: a mixture of both copies
    r = json.loads((tmp_path / "o.json").read_text())
    assert r["local"]["A"][""]["variant_omitted pieces_joined_on_one_strand"] == 1 and r["local"]["B"][""]["altered exact_piece_of_the_haplotype"] == 1
    assert r["naming"]["control_GRCh38"] == {"copy at G1": "G1", "copy at G2": "G2"}
    assert r["naming"]["haplotypes_by_names"] == {"G1 + G2": 2, "G1": 1, "G1 + unclear": 1}
    assert r["assemblies"] == {"copies": 7, "haplotypes_by_copies": {"2": 3, "1": 1}, "haplotypes_with_copies_on_both_strands": 1}
    w = r["windows"]
    assert w["A"]["G1"]["sum"] == 1 and w["A"]["copies_per_haplotype"] == {
        "assembly has 2, windows give 2, inserted sequence holds 0": 3, "assembly has 1, windows give 2, inserted sequence holds 0": 1}
    assert w["B"]["G1"]["exact"] == 4 and w["B"]["copies_in_inserted_sequence_by_strand"] == {"-": 1}
    assert w["B"]["dropped_windows"] == {"a_record_deletes_it, assembly has 1, inserted sequence holds 0": 1,
                                         "a_record_deletes_it, assembly has 2, inserted sequence holds 1": 1}
    assert w["A"]["assembled_copies_lost"] == 0 and w["B"]["assembled_copies_lost"] == 1   # the one turned round
    assert r["graph"]["G1"] == {"bp_walked_more_than_once": 6000}


def test_joined_tells_a_junction_from_a_wrong_base():
    rnd = random.Random(2)
    t = "".join(rnd.choice("ACGT") for _ in range(5000))
    assert export_causes.joined(t[:400] + t[3000:3500], [t])
    assert not export_causes.joined(t[:400] + ("A" if t[400] != "A" else "C") + t[401:900], [t])
    assert not export_causes.joined(t[:900], [t])   # one piece is no junction
