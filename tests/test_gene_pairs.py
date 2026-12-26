"""Genes with near-identical copies: naming a copy by the sequence beside it. Invented records only."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier"))
from gene_benchmark import gene_pairs as g  # noqa: E402


def paf(q, t, cigar, strand="+", gene="SMN", size=1000, end=1000, contig="c1", at=(0, 1000), de=0.01):
    return "\t".join(map(str, (gene, size, q, end, strand, contig, 10**7, *(at if t is None else (t, t + 1000)),
                               0, 0, 0, f"de:f:{de}", f"cg:Z:{cigar}")))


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


def test_a_haplotype_is_complete_only_if_a_missing_copy_would_have_been_seen():
    copies, sizes, span = [("c1", 300000, 301000, "+")], {"c1": 601000}, 200000
    assert g.complete(copies, sizes, {}, span) == "complete"
    assert g.complete(copies, {"c1": 550000}, {}, span) == "contig_ends" == g.complete(copies, sizes, {}, 260000)
    assert g.complete([], sizes, {}, span) == "no_copy_found"
    assert g.complete([*copies, ("c2", 1, 2, "+")], sizes, {}, span) == "several_contigs"
    beside = {"c1": [(309000, 309100, "HET")]}
    assert g.complete(copies, sizes, {"nucflag": beside}, span) == "complete"          # one doubtful base
    assert g.complete(copies, sizes, {"flagger_hifi": beside}, span) == "flagged"


def test_the_rule_is_applied_to_totals():
    def copy(gene, tract=0, changes=(), far=True):
        return {"gene": gene, "far": gene if far else None, "other": None, "tract": tract, "changes": list(changes)}

    many = [[n, "A", "C"] for n in range(40)]
    none = {x: {"why": "no_copy_found", "copies": []} for x in g.LOCI}
    whole = {**none, "SMN": {"why": "complete", "copies": [copy("SMN1", 3, many), copy("SMN2", 0, many[:3], False)]}}
    rows = [{"donor": d, "loci": x} for d, x in (("a", whole), ("a", none), ("b", whole), ("b", whole))]
    got = g.total(rows, ["a", "b"])["SMN"]
    assert (got["haplotypes"], got["haplotypes_by_number_of_copies"]) == (4, {2: 3})
    assert got["haplotypes_with_one_of_each"] == 3
    assert got["changes_in_the_twelve_people"] == 86 and got["read"]                   # a change counts once a person
    assert (got["copies_named_as_the_disease_gene_with_one"], got["named_by_the_next_40_kb_too"]) == (3, 3)
    assert list(g.total(rows, ["a"])["SMN"]["meets"].values()) == [True, True, True, False]
    assert g.total(rows, ["a", "b"])["IKBKG"]["haplotypes"] == 0                       # no X chromosome, no question
    assert not g.total(rows, ["a", "b"])["GBA1"]["read"]
