"""Gene benchmark B02: choosing the pilot people. Invented records only."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier"))
from gene_benchmark import pilot as p  # noqa: E402

KEY = b"k" * 32


def rows(who, genes=("SMN1", "SMN2"), flags="", cls="usable", haplotypes="12"):
    return [{"donor": who, "haplotype": h, "copy": str(n), "gene": g, "flags": flags, "class": cls}
            for h in haplotypes for n, g in enumerate(genes)]


def test_people_are_described_by_their_copies_and_checks():
    got = p.describe(rows("a") + rows("b", flags="inverted,marker_of_other_gene") + rows("c", cls="50_bases_or_more")
                     + rows("d", ("SMN1",)) + rows("e", ("SMN1", "")) + rows("f", cls="not_checked")
                     + rows("g", haplotypes="1") + rows("h", flags="place_of_other_gene"), "SMN")
    assert got == {"a": "routine", "b": "difficult", "c": "difficult", "d": "difficult", "e": "difficult",
                   "f": "unchecked", "h": "routine"}


def test_no_family_has_two_roles_and_the_choice_repeats():
    ids = [f"p{i}" for i in range(60)]
    smn = {i: ("routine", "difficult")[n % 2] for n, i in enumerate(ids)}
    cyp = {i: ("routine", "difficult")[n // 2 % 2] for n, i in enumerate(ids)}
    family = {i: f"f{n // 5}" if n < 20 else i for n, i in enumerate(ids)}      # four families of five
    got = p.choose(smn, cyp, set(ids[:50]), family, set(ids[:3]), KEY)
    chosen = [*got["test"], *got["thresholds"], *got["panel"]]
    assert (len(got["test"]), len(got["thresholds"]), len(got["panel"]), got["missing"]) == (4, 4, 20, [])
    assert len({family[i] for i in chosen}) == len(chosen) == 28
    assert not {*got["test"], *got["thresholds"]} & {*ids[:3], *ids[50:]}
    assert set(got["test"].values()) == {"/".join(s) for s in p.STRATA}
    assert got == p.choose(dict(reversed(smn.items())), cyp, set(ids[:50]), family, set(ids[:3]), KEY)
    assert got["test"] != p.choose(smn, cyp, set(ids), family, set(), b"x" * 32)["test"]


def test_an_empty_group_is_reported_not_filled():
    got = p.choose({"a": "routine"}, {"a": "routine"}, {"a"}, {"a": "a"}, set(), KEY)
    assert got["test"] == {"a": "routine/routine"} and len(got["missing"]) == 7 and got["panel"] == []
