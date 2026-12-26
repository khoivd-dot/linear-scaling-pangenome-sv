"""The gene table of the duplicated-regions study, on invented sequence (pipeline/benchmark/frontier/region_genes.py)."""
import gzip
import json
import random
import sys
from collections import Counter, namedtuple
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "pipeline/benchmark/frontier"))
import region_calls as rc  # noqa: E402
import region_genes as rg  # noqa: E402

Hit = namedtuple("Hit", "q_st q_en r_st r_en strand mlen cigar")
rnd = random.Random(11)
GENE = "".join(rnd.choice("ACGT") for _ in range(600))
TWIN = GENE[:300] + "T" + GENE[300:]                  # the copy has a base more in the middle
GAP = "".join(rnd.choice("ACGT") for _ in range(200))
START = 1000


def world(strand=1):
    """The gene at 200 to 800 and its copy at 1000 to 1601, on either strand."""
    R = GAP + GENE + GAP + (TWIN if strand > 0 else rc.realistic.revcomp(TWIN)) + GAP
    hit = Hit(0, 600, 1000, 1601, strand, 5000, [(300, 0), (1, 2), (300, 0)])
    wins = rg.copies("c", START, R, 200, 800, lambda *_: [Hit(0, 600, 200, 800, 1, 6000, [(600, 0)]), hit])
    return rc.Data("", "c", START, R, None, None, None), wins


def snv(R, at):
    return at, R[at], "ACGT"["CGTA".index(R[at])]


def moved(R, variant, strand):
    """A changed base of the gene at the same place of the copy."""
    at = variant[0] - 200
    at += at >= 300
    if strand > 0:
        return 1000 + at, R[1000 + at], variant[2]
    return 1600 - at, R[1600 - at], rc.realistic.revcomp(variant[2])


@pytest.mark.parametrize("strand", (1, -1))
def test_a_change_is_right_wrong_missed_or_not_answered(strand):
    d, wins = world(strand)
    v = [snv(d.R, 200 + x) for x in (50, 150, 350, 450, 550)]
    truth = [set(v), {v[0]}]
    said = [{v[0], moved(d.R, v[1], strand), v[2], moved(d.R, v[2], strand), snv(d.R, 700)}, set()]
    mask, phase = [("c", START, START + len(d.R))], lambda s, n: "t"
    n = rg.tally(d, wins, rg.rows(d, truth, wins, "unit_key", phase), rg.rows(d, said, wins, "prediction_key", phase), mask,
                 [(640, 660)], {(v[4][0], v[4][0] + 1, v[4][2])})
    # 50 right, but on both haplotypes and called on one; 150 on the copy; 350 on both; 450 without an answer; 550 missed
    assert {k: n[k] for k in rg.CLASSES} == {"right copy": 1, "wrong copy": 2, "missed": 1, "cannot tell": 1}
    assert n["changes"] == 5 and n["right copy and genotype"] == 0 and n["missed, in the panel"] == 1
    assert (n["findings"], n["wrong findings"], n["found on any copy"]) == (3, 1, 3)


def test_one_change_at_two_equivalent_places_is_one_row():
    R = "ACGTTGCATCAAAAAACGGATCCTGA" * 3
    d = rc.Data("", "c", 0, R, None, None, None)
    wins = rg.copies("c", 0, R, 0, 26, lambda *_: [])
    at = R.index("AAAAAA")
    haps = {rc.record(R, at, at + 1, "")}, {rc.record(R, at + 4, at + 5, "")}
    assert [(x["dose"], x["variant"]["start"]) for x in rg.rows(d, haps, wins, "unit_key", lambda s, n: "t")] == [(2, at)]


def test_a_bubble_under_the_quality_limit_gives_no_answer(tmp_path):
    f = tmp_path / "g.vcf"
    f.write_text("#h\nc\t106\t.\tG\tA\t.\t.\t.\tGT:GQ\t1/1:40\nc\t111\t.\tG\tC\t.\t.\t.\tGT:GQ\t0/1:20\nc\t121\t.\tG\tC\t.\t.\t.\tGT:GQ\t./.:0\n")
    assert rg.answers(str(f), 100, 30) == (([(5, 6, "A")], [(5, 6, "A")]), [(10, 11), (20, 21)], [(5, 6), (10, 11), (20, 21)], [])
    assert rg.answers(str(f), 100, 0)[1] == [(20, 21)]


def test_the_quality_limit_is_the_lowest_with_at_most_5_percent_wrong_of_60():
    def t(least, *found):
        return {"least_genotype_quality": least, "genes": {"G": {"arms": {a: dict(zip(("findings", "wrong findings"), x)) for a, x in zip("AB", found)}}}}
    tables = [t(0, (100, 9), (100, 9)), t(10, (100, 5), (100, 6)), t(50, (90, 1), (59, 0))]
    assert rg.limit(tables) == {"A": 10, "B": None}


def test_the_interval_draws_people():
    people = [Counter({"changes": 10, "right copy": 10})] * 10 + [Counter({"changes": 10})] * 10
    low, high = rg.interval(people)
    assert 0.2 <= low < 0.4 and 0.6 < high <= 0.8


def person(region, gene, arm, least, who, changes, right):
    return dict.fromkeys(rg.COUNTS, 0) | {"region": region, "gene": gene, "arm": arm, "least": str(least), "person": who,
                                          "changes": changes, "right copy": right, "missed": changes - right}


def test_a_tool_is_compared_with_path_walk_on_the_genes_that_both_cover():
    rows = []
    for i in range(24):
        for least in (0, 10):
            rows += [person("r1", "G", "pathwalk_exact", least, i, 10, 9 - least // 10), person("r2", "H", "pathwalk_exact", least, i, 10, 0)]
        rows += [person("r1", "G", "tool", 0, i, 10, 4 + 2 * (i % 2)), person("d", "D", "tool", 0, i, 5, 5), person("d", "D", "pathwalk_exact", 0, i, 5, 5),
                 person("d", "D", "pathwalk_exact", 10, i, 5, 5)]
    rows += [person("left out", "L", "tool", 0, i, 10, 10) for i in range(24)]
    limits, sets = {"pathwalk_exact": 10, "tool": None}, {"random": {"r1", "r2", "left out"}, "disease": {"d"}}
    out = rg.compare(rows, limits, sets, 3)
    free, own = out["random"]["without a limit"], out["random"]["with each method's own limit"]
    x = free["arms"]["tool"]
    assert x["right copy"] == 0.5 and x["genes"] == 1 and free["arms"]["pathwalk_exact"]["right copy"] == 0.45      # its gene H stays in
    assert free["arms"]["pathwalk_exact"]["on_the_genes_that_all_cover"]["right copy"] == 0.9 and free["genes_that_all_cover"] == 1
    y = x["against_path_walk"]
    assert y["difference"] == -0.4 and y["genes"] == 1 and y["people"] == 24 and y["level"] == 0.0167
    # each person is 0.1 above or below the mean: SD of the mean 0.1 / 24 ** 0.5 = 0.0204, times 2.39 for 5% / 3
    assert y["interval"] == [pytest.approx(-0.4 - 0.049, abs=0.01), pytest.approx(-0.4 + 0.049, abs=0.01)]
    assert own["arms"]["tool"]["against_path_walk"]["difference"] == -0.3 and own["arms"]["pathwalk_exact"]["limit"] == 10
    assert out["disease"]["without a limit"]["arms"]["tool"]["against_path_walk"]["difference"] == 0
    with pytest.raises(SystemExit, match="no counts for tool with limit 20"):
        rg.compare(rows, limits | {"tool": 20}, sets, 3)
    with pytest.raises(SystemExit, match="different changes"):
        rg.compare([r | {"changes": 11} if r["arm"] == "tool" else r for r in rows], limits, sets, 3)
    with pytest.raises(SystemExit, match="two rows"):
        rg.compare([*rows, rows[0]], limits, sets, 3)


def test_the_comparison_reads_the_random_regions_and_a_region_without_a_gene(tmp_path):
    rows = [person(r, g, arm, 0, i, 10, 5) for i in range(24) for r, g in (("r1", "G"), ("d", "D")) for arm in ("pathwalk_exact", "tool")]
    head = "\t".join((*rg.KEYS, *rg.COUNTS)) + "\n"
    (tmp_path / "full.tsv").write_text(head + "".join("\t".join(str(r[k]) for k in (*rg.KEYS, *rg.COUNTS)) + "\n" for r in rows))
    (tmp_path / "empty.tsv").write_text(head)
    (tmp_path / "limits.json").write_text('{"pathwalk_exact": null, "tool": null}')
    (tmp_path / "random.txt").write_text("r1\nno gene\n")
    (tmp_path / "drawn.json").write_text('{"use": {"draw, x": ["r1", "d"], "draw_disease, x": ["d", null]}}')     # d is further down the draw
    rg.main(["compare", *(str(tmp_path / x) for x in ("limits.json", "random.txt", "drawn.json")), "3", *(str(tmp_path / x) for x in ("out.json", "full.tsv", "empty.tsv"))])
    sets = json.loads((tmp_path / "out.json").read_text())["sets"]
    assert [sets[s]["without a limit"]["arms"]["tool"]["genes"] for s in ("random regions", "regions with a disease gene")] == [1, 1]


def test_right_genotypes_are_all_on_the_right_copy(tmp_path):
    pytest.importorskip("mappy")
    from test_region_calls import world as whole_window
    w = whole_window(tmp_path)
    d = rc.load(str(w), str(tmp_path / "sd.bed"), "truth/r")
    each = []
    out = rg.table(d, "R", {"twin": (92_000, 108_000), "alone": (10_000, 20_000)}, ["mc"], each=each)
    assert [r[:5] for r in each] == [("R", g, "mc", 0, "P") for g in ("twin", "alone")]
    assert dict(zip((*rg.KEYS, *rg.COUNTS), each[0]))["changes"] == out["genes"]["twin"]["arms"]["mc"]["changes"]
    none = []
    assert rg.table(d, "R", {}, ["mc"], each=none)["genes"] == {} and none == []        # a region whose only gene reaches out of the window
    half = rg.table(d, "R", {"twin": (92_000, 108_000)}, ["mc"], within=[(d.chrom, d.start + 92_000, d.start + 100_000)])["genes"]["twin"]["arms"]["mc"]
    assert 0 < half["changes"] == half["right copy"] < out["genes"]["twin"]["arms"]["mc"]["changes"]
    twin, alone = (out["genes"][g] for g in ("twin", "alone"))
    x = twin["arms"]["mc"]
    assert twin["copies_in_the_window"] == 1 and twin["share_with_a_copy_in_the_window"] > 0.95
    assert x["changes"] == x["right copy"] == x["right copy and genotype"] > 30 and x["wrong copy"] == x["wrong findings"] == 0
    assert alone["copies_in_the_window"] == 0 and alone["arms"]["mc"]["wrong copy"] is None and '"P"' not in json.dumps(out)


@pytest.mark.parametrize("differ", (0.01, 0.05))
def test_a_copy_is_found_from_either_side(differ):
    pytest.importorskip("mappy")
    r = random.Random(5)
    seq = lambda n: "".join(r.choice("ACGT") for _ in range(n))  # noqa: E731
    gene = seq(20_000)
    R = seq(5_000) + gene + seq(5_000) + "".join("CGTA"["ACGT".index(x)] if r.random() < differ else x for x in gene) + seq(5_000)
    for a in (5_000, 30_000):
        wins = rg.copies("c", 0, R, a, a + 20_000)
        assert len(wins) == 2 and len(wins["copy1"].from_frame) > 18_000   # an alignment may end early


def test_a_tool_with_a_line_for_each_copy(tmp_path):
    d, wins = world()
    v = [snv(d.R, 200 + x) for x in (50, 100, 150, 350, 400, 450, 500, 550)]
    line = lambda x, gt: f"c\t{START + x[0] + 1}\t.\t{x[1]}\t{x[2]}\t.\t.\t.\tGT:GQ:PGT:PGQ\t{gt}\n"  # noqa: E731
    pair = (v[7][0], d.R[v[7][0]:v[7][0] + 2], v[7][2] + snv(d.R, v[7][0] + 1)[2])     # two changed bases in one record
    f = tmp_path / "g.vcf"
    f.write_text("#h\n" + line(v[0], "1:40:0/0/1:40")          # one copy: right, and its genotype too
                 + line(v[1], "0/1/1:40:0/0/1/1:40")           # three copies: right, not its genotype
                 + line(v[2], "./.:.:0/0/0/1:40")              # the copy is open
                 + line(v[3], "0/1:5:0/0/0/1:40")              # the same after the limit
                 + line(v[4], "./.:.:./././.:.")               # no answer
                 + line(v[5], "./.:.:0/0/0/0:40")              # no copy has it: missed
                 + line(moved(d.R, v[6], 1), "0/1:40:0/0/0/1:40") + line(v[6], "0/0:40:0/0/0/1:40")
                 + line(pair, "0/1:40:0/0/0/1:40"))
    said, silent = rg.by_copy(str(f), START, 10)
    truth = [{*v, snv(d.R, v[7][0] + 1)}, set()]
    n = rg.tally(d, wins, rg.rows(d, truth, wins, "unit_key", lambda s, n: "t"), rg.rows_by_copy(d, said, wins), [("c", START, START + len(d.R))], silent, set())
    assert {k: n[k] for k in rg.CLASSES} == {"right copy": 4, "wrong copy": 1, "missed": 1, "cannot tell": 3} and n["changes"] == 9
    assert n["right copy and genotype"] == 3 and n["found on any copy"] == 7 and (n["findings"], n["wrong findings"]) == (4, 0)
    assert len(rg.by_copy(str(f), START, 0)[1]) == 1
    f.write_text(line(v[0], "0/1:0:0/0/0/1:0"))                   # rejected by the tool's own filter
    assert rg.by_copy(str(f), START, 0) == ([], [(v[0][0], v[0][0] + 1)])


def test_one_allele_and_alleles_whose_copy_is_open(tmp_path):
    f = tmp_path / "g.vcf"
    f.write_text("#h\nc\t106\t.\tG\tA\t.\t.\t.\tGT:GQ\t1/.:99.5\nc\t111\t.\tG\tC,T\t.\t.\t.\tGT:GQ:PGT:PGQ\t./.:0:0/2/1:99.5\n"
                 "c\t121\t.\tG\tC\t.\t.\t.\tGT:GQ:PGT:PGQ\t./.:0:1/1/1:90\n")
    assert rg.answers(str(f), 100, 95) == (([(5, 6, "A")], []), [(5, 6), (20, 21)], [(5, 6), (10, 11), (20, 21)], [[], [(10, 11, "T")], [(10, 11, "C")]])


def test_a_change_on_an_open_copy_is_found_and_cannot_be_placed(tmp_path):
    pytest.importorskip("mappy")
    from test_region_calls import world as whole_window
    w = whole_window(tmp_path)
    d = rc.load(str(w), str(tmp_path / "sd.bed"), "truth/r")
    table = lambda: rg.table(d, "R", {"twin": (92_000, 108_000)}, ["mc"])["genes"]["twin"]["arms"]["mc"]  # noqa: E731
    before, f = table(), Path(w) / "geno" / "P_mc.vcf"
    f.write_text("".join(x if x[0] == "#" else "\t".join([*x.split("\t")[:8], "GT:PGT", "./.:" + x.split("\t")[9].split(":")[0].strip() + "/0"]) + "\n"
                         for x in f.read_text().splitlines(True)))
    x = table()
    assert x["cannot tell"] == x["found on any copy"] == before["changes"] > 30 and x["right copy"] == x["findings"] == 0


def test_two_changes_that_look_the_same_on_another_copy_stay_two():
    left, right = "ACGGTCAGCGTC", "GCATCGGACTGA"
    gene, copy = left + "TTATT" + right, left + "TTTT" + right      # the copy lacks the A, so a T lost on either side of it looks the same there
    R = gene + "CCCCC" + copy
    a = len(left)
    hits = [Hit(0, len(gene), 0, len(gene), 1, 9000, [(len(gene), 0)]),
            Hit(0, len(gene), len(gene) + 5, len(R), 1, 8000, [(a + 2, 0), (1, 1), (2 + len(right), 0)])]
    d, wins = rc.Data("", "c", 0, R, None, None, None), rg.copies("c", 0, R, 0, len(gene), lambda *_: hits)
    truth = {rc.record(R, a, a + 1, ""), rc.record(R, a + 3, a + 4, "")}, set()
    phase, count = lambda s, n: "t", {}
    for name, said in (("both", truth), ("one", ({rc.record(R, a + 3, a + 4, "")}, set())), ("copy", ({rc.record(R, len(gene) + 5 + a, len(gene) + 6 + a, "")}, set()))):
        n = rg.tally(d, wins, rg.rows(d, truth, wins, "unit_key", phase), rg.rows(d, said, wins, "prediction_key", phase), [("c", 0, len(R))], [], set())
        count[name] = [n[k] for k in ("changes", "right copy", "wrong copy", "missed")]
    assert count == {"both": [2, 2, 0, 0], "one": [2, 1, 0, 1], "copy": [2, 0, 1, 1]}


def test_a_gene_that_reaches_out_of_the_window_counts_with_the_part_inside(tmp_path):
    pytest.importorskip("mappy")
    from test_region_calls import SIZE, START as AT, world as whole_window
    w = whole_window(tmp_path)
    at = {"most": (AT - 500, AT + 9_500), "half": (AT + SIZE - 5_000, AT + SIZE + 5_000), "whole": (AT + 10_000, AT + 20_000)}
    with gzip.open(tmp_path / "g.gtf.gz", "wt") as fh:
        fh.writelines(f'T\t.\tgene\t{s + 1}\t{e}\t.\t+\t.\tgene_name "{g}"; gene_biotype "protein_coding";\n' for g, (s, e) in at.items())
    (tmp_path / "s.json").write_text(json.dumps({"regions": [{"region": "R", "genes": [[g, 1] for g in at]}]}))

    def genes(*more):
        rg.main(["table", str(w), "R", *(str(tmp_path / x) for x in ("sd.bed", "g.gtf.gz", "s.json", "o.json")), "--arms", "mc", *more])
        return json.loads((tmp_path / "o.json").read_text())
    assert genes()["genes"].keys() == {"whole"} and genes()["genes_not_in_the_window"] == ["half", "most"]
    x = genes("--part", "0.9")
    assert x["genes"].keys() == {"whole", "most"} and x["genes_not_in_the_window"] == ["half"]
    assert x["genes"]["most"]["share_of_the_gene_in_the_window"] == 0.95 and x["genes"]["most"]["bases"] == 9_500
    assert x["genes"]["most"]["arms"]["mc"]["right copy"] > 0 and "share_of_the_gene_in_the_window" not in x["genes"]["whole"]
