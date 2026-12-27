"""Genes with near-identical copies: naming a copy by the sequence beside it. Invented records only."""
import os
import sys
from argparse import Namespace

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier"))
from gene_benchmark import gene_pairs as g  # noqa: E402


def paf(q, t, cigar, strand="+", gene="SMN", size=1000, end=1000, contig="c1", at=(0, 1000), de=0.01, same=None):
    return "\t".join(map(str, (gene, size, q, end, strand, contig, 10**7, *(at if t is None else (t, t + 1000)),
                               end - q if same is None else same, 0, 0, f"de:f:{de}", f"cg:Z:{cigar}")))


def test_a_side_is_scored_by_matches_minus_differences_and_only_in_place():
    assert g.score([paf(0, 10, "900=5X20D10=")]) == 910 - 5 - 1
    assert g.score([paf(0, 0, "100="), paf(500, 2000, "50=")]) == 150          # two pieces with a gap between them
    assert g.score([paf(0, 3800, "900="), paf(0, 0, "900=", "-")]) == 0        # the next copy's sequence, or turned


def test_a_name_needs_a_margin_of_ten():
    assert g.winner({"A": 100, "B": 90, "C": 0}) == "A" and g.winner({"A": 100, "B": 91, "C": 0}) is None
    assert g.winner({"A": 0, "B": 0}) is None


def test_the_side_that_differs_more_names_the_copies():
    assert g.naming_side({"left": [62], "right": [106]}) == "right"
    assert g.naming_side({"left": [10000], "right": [14]}) == "left"
    assert g.naming_side({"left": [90, 141], "right": [185, 60]}) == "left"    # the least of three genes decides
    assert g.naming_side({"left": [10000], "right": [10000]}) == "right"


def test_sides_are_read_away_from_the_gene():
    before, after = "A" * (g.FAR - 1) + "C", "G" + "T" * (g.FAR - 1)
    got = g.sides(before, after)
    assert got["left"] == "G" + "T" * (g.NEAR - 1) == got["right"] and len(got["left_far"]) == g.FAR - g.NEAR


def test_a_converted_stretch_is_the_longest_row_of_the_other_genes_bases():
    sites = [(1, "A", "C"), (5, "A", "G"), (9, "", "T"), (12, "G", "A")]
    assert g.tract(sites, sites[:1] + sites[2:] + [(20, "A", "T")]) == 2 and g.tract(sites, sites) == 4
    assert g.tract(sites, [(5, "A", "T")]) == 0                                # another base is not the other gene's


def test_copies_are_long_similar_and_counted_once():
    hits = [paf(0, None, "", at=(100, 1100)), paf(100, None, "", at=(150, 1000), de=0.09),     # one place twice
            paf(0, None, "", "-", at=(5000, 6000)), paf(300, None, "", at=(8000, 8700)),       # too short
            paf(0, None, "", at=(9000, 10000), de=0.2)]                                        # too different
    assert g.copies_of(hits) == [("c1", 100, 1100, "+"), ("c1", 5000, 6000, "-")]
    weaker = paf(0, None, "", at=(90, 1190), same=900)     # another copy's longer hit on the first one's place
    assert g.copies_of([weaker, hits[0]]) == [("c1", 100, 1100, "+")]


def test_a_haplotype_is_complete_only_if_a_missing_copy_would_have_been_seen():
    copies, sizes, span = [("c1", 300000, 301000, "+")], {"c1": 601000}, 200000
    assert g.complete(copies, sizes, {}, span) == "complete"
    assert g.complete(copies, {"c1": 550000}, {}, span) == "contig_ends" == g.complete(copies, sizes, {}, 260000)
    assert g.complete([], sizes, {}, span) == "no_copy_found"
    assert g.complete([*copies, ("c2", 1, 2, "+")], sizes, {}, span) == "several_contigs"
    beside = {"c1": [(309000, 309100, "HET")]}
    assert g.complete(copies, sizes, {"nucflag": beside}, span) == "complete"          # one doubtful base
    assert g.complete(copies, sizes, {"flagger_hifi": beside}, span) == "flagged"


def copy(gene, tract=0, changes=(), far=True):
    return {"gene": gene, "far": far and gene, "other": None, "tract": tract, "changes": list(changes)}


def people(n, locus, *haps):
    """Rows of n people with the same two haplotypes at one locus and nothing elsewhere."""
    none = {x: {"why": "no_copy_found", "copies": []} for x in g.LOCI}
    return [{"donor": str(i), "loci": {**none, locus: {"why": why, "copies": copies}}}
            for i in range(n) for why, copies in haps]


def test_the_rule_is_applied_to_totals():
    many = [[n, "A", "C"] for n in range(8)]
    hap = ("complete", [copy("SMN1", 3, many), copy("SMN2", 0, many[:2], False)])
    got = g.total(people(8, "SMN", hap, hap), [str(i) for i in range(12)])["SMN"]
    assert (got["haplotypes_by_number_of_copies"], got["haplotypes_with_one_of_each"]) == ({2: 16}, 16)
    assert (got["their_changes"], got["different_changes"]) == (80, 10)           # a change counts once a person
    assert (got["different_in_the_disease_gene"], got["disease_gene_named_twice"]) == (8, 16)
    assert got["copies_named_as_the_disease_gene_with_one"] == 16 and got["read"]


def failing(rows, locus="SMN", twelve=12):
    return [k for k, ok in g.total(rows, [str(i) for i in range(twelve)])[locus]["meets"].items() if not ok]


def test_what_a_gene_can_fail_on():
    many = [[n, "A", "C"] for n in range(10)]
    hap = ("complete", [copy("SMN1", 0, many), copy("SMN2")])
    assert failing(people(8, "SMN", hap, hap)) == []
    assert failing(people(8, "SMN", hap, hap), twelve=7) == ["people", "changes"]
    assert failing(people(12, "SMN", hap, ("flagged", []))) == ["people", "changes"]           # one haplotype of two
    assert failing(people(8, "SMN", *[("complete", [copy("SMN1", 0, many[:3]), copy("SMN2")])] * 2)) == ["changes"]
    few = ("complete", [copy("SMN1", 0, [[n, "A", "C"] for n in range(70)]), copy("SMN2")])
    bare = ("complete", [copy("SMN1"), copy("SMN2")])
    rows = people(1, "SMN", few, few) + [{**r, "donor": r["donor"] + "x"} for r in people(9, "SMN", bare, bare)]
    got = g.total(rows, ["0", *(f"{i}x" for i in range(9))])["SMN"]
    assert got["their_changes"] == 70 and not got["meets"]["changes"]                          # all from one person
    once = ("complete", [copy("SMN1", 0, many, False), copy("SMN2", 0, (), False)])
    assert failing(people(8, "SMN", once, once)) == ["confirmed"]
    wrong = ("complete", [{**copy("SMN1", 0, many), "far": "SMN2"}, *[copy("SMN2")] * 30])
    assert failing(people(8, "SMN", wrong, wrong)) == ["confirmed"]           # hidden behind the many right copies


def test_a_man_has_one_x_chromosome():
    hap = ("complete", [copy("IKBKG", 0, [[n, "A", "C"] for n in range(10)]), copy("IKBKGP1")])
    rows = people(8, "IKBKG", hap, ("no_copy_found", []))
    assert failing(rows, "IKBKG") == [] and g.total(rows, [])["IKBKG"]["haplotypes"] == 8
    assert not g.total(people(8, "SMN", hap, ("no_copy_found", [])), ["1"])["SMN"]["meets"]["people"]
    assert g.total(rows, [])["GBA1"]["read"] is False


def test_windows_of_neighbouring_copies_are_joined():
    assert g.windows(["HBA2"]) == [("chr16", 172875 - g.NEAR, 177425 + g.NEAR)]
    assert len(g.windows(["HBA2", "OTOA", "NCF1"])) == 6


def test_genes_that_are_not_listed_are_not_sought(tmp_path, monkeypatch):
    monkeypatch.setattr(g.smn, "do_targets", lambda a: (a.out / "find.fa").write_text(">SMN1\nA\n"))
    monkeypatch.setattr(g.v, "fetch", lambda *a: "C")
    heads = {}
    for genes in (["GBA1"], ["GBA1", "SMN"]):
        g.targets(Namespace(out=tmp_path, genes=genes))
        heads[len(genes)] = [x for x in (tmp_path / "find.fa").read_text().split("\n") if x.startswith(">")]
    assert len(heads[1]) == len(g.windows(["GBA1"])) and heads[2] == [">SMN1"] + heads[1]
