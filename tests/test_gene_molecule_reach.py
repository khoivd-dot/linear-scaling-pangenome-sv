"""molecule_reach.py on made-up sequence: when a molecule names its gene, what links it to the flank, and what a panel adds."""
import json
import os
import random
import sys

import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
pytest.importorskip("mappy")
np = pytest.importorskip("numpy")
from gene_benchmark import arms, molecule_reach as mr  # noqa: E402
from pathwalk_call import revcomp  # noqa: E402

FLIP = {"A": "C", "C": "A", "G": "T", "T": "G"}


def change(s, *places):
    for i in places:
        s = s[:i] + FLIP[s[i]] + s[i + 1:]
    return s


def copy(person, gene, places, gaps=()):
    return mr.Copy(person, gene, {p: ("A", "C") for p in places}, list(gaps))


def test_linking_stops_at_a_gap_as_long_as_the_molecule():
    x, y, z = copy("p", "SMN1", [100]), copy("p", "SMN2", [2100, 9000]), copy("p", "SMN1", [100, 9000])
    sites = mr.Sites([x, y, z])
    named = {id(c): 9000 for c in (x, y, z)}
    # from 100 the next difference between x and y is at 2100, then at 9000 where the flank names them
    assert mr.linked(sites, [x, y], x, 100, 7000, named) and not mr.linked(sites, [x, y], x, 100, 6900, named)
    # a second copy of the same gene is no danger by itself, but the path may go on from it to the other gene
    assert mr.linked(sites, [x, z], x, 100, 1000, named)
    assert not mr.linked(sites, [x, y, z], x, 100, 5000, named)
    assert mr.linked(sites, [x], x, 100, 10, named)


def test_a_panel_copy_counts_only_where_it_is_known():
    copies = [copy("p", "SMN1", [10, 20]), copy("q", "SMN2", [30]), copy("r", "SMN2", [10, 20, 30], [(15, 35)])]
    sites = mr.Sites(copies)
    assert sites.rows.tolist() == [[1, 1, 0], [0, 0, 1], [1, -1, -1]]
    both = {"t": (np.array([0]), np.array([1, 2]))}
    assert mr.by_panels(np.array([1, 1, 0]), sites.rows, both) == {"t": (0, 3)}        # r is known at one place of three
    assert mr.by_panels(np.array([1, 1, 0]), sites.rows, {"t": (np.array([0]), np.array([2]))}) == {"t": None}
    rng = np.random.default_rng(0)
    assert mr.read(sites.rows[0], sites.many, 0, rng).tolist() == [1, 1, 0] and mr.read(sites.rows[2], sites.many, 0, rng).tolist() == [1, -2, -2]
    shown = mr.read(np.zeros(30000, int), np.full(30000, 2), 0.3, rng)
    assert abs((shown == 1).mean() - 0.1) < 0.01 and abs((shown == mr.NOTHING).mean() - 0.2) < 0.01


@pytest.mark.parametrize("length, spread", [(20000, 0), (30000, 0.7)])
def test_depth_and_n50_are_what_was_asked_for(length, spread):
    m = [x for s in range(200) for x in mr.molecules(length, spread, 15, 28000, np.random.default_rng(s))]
    assert abs(sum(a <= 14000 < b for a, b in m) / 200 - 15) < 1
    if spread:   # lengths of all molecules that start in the gene, so that long ones are not favoured
        long = sorted((b - a for a, b in m if a >= 0), reverse=True)
        assert abs(long[int(np.searchsorted(np.cumsum(long), sum(long) / 2))] / length - 1) < 0.05


def test_reach_on_two_genes(tmp_path):
    rnd = random.Random(5)
    seq = lambda n: "".join(rnd.choice("ACGT") for _ in range(n))  # noqa: E731
    gene = seq(9000)
    left, between, after1, end = seq(3000), seq(4000), seq(10000), seq(3000)
    after2 = change(after1, *range(125, 10000, 250))
    build = lambda a, b: left + a + after1 + between + b + after2 + end  # noqa: E731
    R = build(gene, gene)
    s1, s2 = len(left), len(left + gene + after1 + between)
    # SMN2 of p and q is known by a change at 700, which p's and q's panel copies share; r's SMN1 has a change of its own
    two, own = change(gene, 700), change(gene, 8900)
    H = {"p#1": build(gene, two), "p#2": R, "q#1": revcomp(build(gene, two)), "q#2": R, "r#1": build(own, gene), "r#2": R}
    (tmp_path / "in.fa").write_text(f">GRCh38#0#chr5:1000-{1000 + len(R)}\n{R}\n" + "".join(f">{n}#c\n{s}\n" for n, s in H.items()))
    row = lambda p, alt, g: f"chr5\t{1001 + p}\t.\t{R[p]}\t{alt}\t.\t.\t.\tGT\t{g}\n"  # noqa: E731
    head = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tp\tq\tr\n"
    here = row(s1 + 8900, own[8900], "0|0\t0|0\t1|0")
    (tmp_path / "B.vcf").write_text(head + here + row(s2 + 700, two[700], "1|0\t1|0\t0|0"))
    (tmp_path / "A.vcf").write_text(head + row(s1 + 700, two[700], "1|0\t1|0\t0|0") + here)   # A has it on the wrong gene
    (tmp_path / "e.json").write_text(json.dumps({"source_sha256": arms.sha256(tmp_path / "in.fa"), "arms": {a: {
        "vcf": f"{a}.vcf", "vcf_sha256": arms.sha256(tmp_path / f"{a}.vcf"), "covered": None, "covered_sha256": None,
        "tools": arms.PRESETS[a]["tools"], "graph_sha256": "g"} for a in "AB"}}))
    (tmp_path / "genes.tsv").write_text("".join(f"{n}\tchr5\t{1000 + s}\t{1000 + s + 9000}\t+\n" for n, s in (("SMN1", s1), ("SMN2", s2))))
    mr.main([str(tmp_path / x) for x in ("in.fa", "genes.tsv", "o.json")] + ["--exports", str(tmp_path / "e.json"), "--kb", "5", "30", "--mix",
            "--errors", "0", "--sets", "4"])
    d = json.loads((tmp_path / "o.json").read_text())
    assert d["copies_used"] == {"SMN1": 6, "SMN2": 6} and d["variants"] == {"SMN1": 1, "SMN2": 2} and d["places_that_tell_the_genes_apart"] == 40
    assert set(d["bases_after_the_gene_until_it_is_named"]) == {125 + 9 * 250}
    # 5 kb: only the change 100 bases before the end of r's SMN1 can lie on a molecule with ten telling places
    short, long = d["read_sets"]["5 kb, errors 0"], d["read_sets"]["30 kb, errors 0"]
    assert short["ways"]["flank"]["right"] == pytest.approx(1 / 3, abs=1e-4) and long["ways"]["flank"]["right"] > 0.9
    b, a = (short["ways"][f"panel of {x}, margin 1"] for x in "BA")
    assert (b["right"], b["wrong"]) == (1, 0) and a["right"] == pytest.approx(1 / 3, abs=1e-4) and a["wrong"] == pytest.approx(2 / 3, abs=1e-4)
    assert b["right_and_in_the_panel"] == pytest.approx(2 / 3, abs=1e-4)                 # nobody else has r's change
    pair = short["pairs"]["B against A, margin 1"]
    assert pair["only_first"] == pytest.approx(2 / 3, abs=1e-4) and pair["only_second"] == 0
    assert short["pairs"]["B against no panel, margin 1"]["only_first"] == pytest.approx(2 / 3, abs=1e-4)
    assert d["linked"] == {"5 kb": pytest.approx(1 / 3, abs=1e-4), "30 kb": 1}
    assert all(t["wrong, margin 1"] == 0 for t in long["names_by_telling_places_covered"].values())
    assert not any(x in json.dumps(d) for x in ("p#", "q#", "r#"))
