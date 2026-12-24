"""marker_limits.py on made-up sequence: two genes that differ at three places, with one copy that took a place from the other."""
import json
import os
import random
import sys

import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
pytest.importorskip("mappy")
from gene_benchmark import arms, marker_limits  # noqa: E402
from pathwalk_call import revcomp  # noqa: E402

FLIP = {"A": "C", "C": "A", "G": "T", "T": "G"}


def change(s, *places):
    for i in places:
        s = s[:i] + FLIP[s[i]] + s[i + 1:]
    return s


@pytest.fixture(scope="module")
def result(tmp_path_factory):
    tmp, rnd = tmp_path_factory.mktemp("limits"), random.Random(7)
    seq = lambda n: "".join(rnd.choice("ACGT") for _ in range(n))  # noqa: E731
    g1 = seq(6000); g2 = change(g1, 600, 3000, 5400)
    left, between, after1, end = seq(12000), seq(4000), seq(10000), seq(3000)
    after2 = change(after1, *range(125, 10000, 250))
    build = lambda a, b: left + a + after1 + between + b + after2 + end  # noqa: E731
    R = build(g1, g2)
    s1, s2 = len(left), len(left + g1 + after1 + between)
    mixed = change(g2, 3000)                      # an SMN2 copy with SMN1's base in the middle
    H = [R, R, R, build(g1, mixed), revcomp(R)]   # and one assembly written on the other strand
    names = [f"{s}#{h}#c" for s in "pqr" for h in (1, 2)]
    (tmp / "in.fa").write_text(f">GRCh38#0#chr5:1000-{1000 + len(R)}\n{R}\n" + "".join(f">{n}\n{s}\n" for n, s in zip(names, H)))
    (tmp / "A.vcf").write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tp\tq\tr\n"
                               f"chr5\t{1000 + s2 + 3001}\t.\t{R[s2 + 3000]}\t{mixed[3000]}\t.\t.\t.\tGT\t0|0\t0|1\t0|0\n"
                               f"chr5\t{1000 + s1 + 101}\t.\t{R[s1 + 100]}\t{FLIP[R[s1 + 100]]}\t.\t.\t.\tGT\t.|0\t0|0\t0|0\n")
    tools = arms.PRESETS["D"]["tools"]
    (tmp / "exports.json").write_text(json.dumps({"source_sha256": arms.sha256(tmp / "in.fa"), "arms": {"D": {
        "vcf": "A.vcf", "vcf_sha256": arms.sha256(tmp / "A.vcf"), "covered": None, "covered_sha256": None, "tools": tools, "graph_sha256": "g"}}}))
    (tmp / "genes.tsv").write_text("".join(f"{n}\tchr5\t{1000 + s}\t{1000 + s + 6000}\t+\n" for n, s in (("SMN1", s1), ("SMN2", s2))))
    base = f"middle:{1000 + s1 + 3000}:{g1[3000]}:{g2[3000]}"
    marker_limits.main([str(tmp / x) for x in ("in.fa", "exports.json", "genes.tsv", "o.json")] + ["--base", base, "--k", "31", "--fragment", "200"])
    return json.loads((tmp / "o.json").read_text())["sources"]


def test_assemblies_show_which_condition_fails(result):
    x = result["assemblies"]
    assert x["copies"] == 10 and x["name_and_middle"] == {
        "name SMN1, base of SMN1": 5, "name SMN2, base of SMN1": 1, "name SMN2, base of SMN2": 4}
    r = x["named_by_the_rule"]["k31"]
    assert r["copies"] == {"SMN1": 5, "SMN2": 5, "no name": 0}
    one, two = r["SMN1"], r["SMN2"]
    assert one["marks"] == 62 and one["most_copies_have"] == 6000 - 30           # the two outer places, 31 k-mers each
    assert one["if_other_may_reach"]["0.2"][0] == 93                             # the middle one is in 1 of 5 SMN2 copies
    assert two["marks"] == 62 and two["best"] == [[1.0, 0.0, 62]] and two["if_other_may_reach"]["0.5"][0] == 62   # 4 of 5 have the middle
    assert one["tenths"] == {"0": 30, "1": 1, "8": 30, "9": 1}
    assert one["if_other_may_reach"]["0.1"][1] == round(2 * (61 + 400) / 6000, 4)   # 200 bases on both sides of 61


def test_naming_by_the_base_moves_the_mixed_copy(result):
    r = result["assemblies"]["named_by_middle"]["k31"]
    assert r["copies"] == {"SMN1": 6, "SMN2": 4, "no name": 0}
    assert r["SMN1"]["marks"] == 31 and r["SMN2"]["marks"] == 31   # the base itself; the mixed copy spoils the other two


def test_an_export_leaves_out_open_copies(result):
    x = result["D"]
    assert x["left_out_for_an_unknown_stretch"] == 1 and x["copies"] == 11   # r's second haplotype is not in the input
    assert x["named_by_window"]["k31"]["copies"] == {"SMN1": 5, "SMN2": 6, "no name": 0}
