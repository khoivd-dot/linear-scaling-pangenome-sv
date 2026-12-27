"""The verdicts for gene pairs in new people. Invented numbers only."""
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier"))
from gene_benchmark import gene_pairs_new_people as n  # noqa: E402


@pytest.fixture(autouse=True)
def fewer_draws(monkeypatch):
    monkeypatch.setattr(n, "DRAWS", 1000)


def says(people, claimants=None):
    """The verdict if the disease gene has the same numbers as all copies. people: [(right, wrong, checkable)]"""
    return n.verdict([n.numbers(people)] * 2, len(people), len(people) if claimants is None else claimants)


def test_the_exact_interval():
    # from the page: 72, 110 and 173 claims are the fewest for 0, 1 and 3 errors, and 0 of 32 people allows 11%
    for errors, claims in ((0, 72), (1, 110), (3, 173)):
        assert n.exact(errors, claims, 0.05)[1] <= 0.05 < n.exact(errors, claims - 1, 0.05)[1]
    assert round(n.exact(0, 32, 0.05)[1], 2) == 0.11
    lo, hi = n.exact(5, 20, 0.05)                                # a textbook value: 8.66% to 49.10%
    assert (round(lo, 4), round(hi, 4)) == (0.0866, 0.4910)
    assert n.exact(20, 20, 0.05)[1] == 1 and n.exact(0, 20, 0.05)[0] == 0


def test_every_line_of_the_table():
    assert says([(10, 0, 10)] * 20) == "works in new people"
    assert says([(10, 0, 10)] * 19) == "too little data"
    assert says([(3, 0, 3)] * 24) == "too little data"           # 72 claims
    assert says([(10, 0, 10)] * 20, claimants=14) == "too little data"
    assert says([(10, 0, 10)] * 14 + [(9, 1, 10)] * 6) == "within the limits, not shown"             # 3% wrong
    assert says([(10, 0, 10)] * 9 + [(9, 1, 10)] * 11) == "outside the limits, not settled"          # 5.5% wrong
    assert says([(8, 2, 10)] * 20) == "doesn't work"
    assert says([(6, 0, 10)] * 20) == "doesn't work"             # nothing wrong, 60% found


def test_little_data_hides_no_failure_and_makes_none():
    assert says([(14, 6, 20)] * 3) == "doesn't work"             # 30% wrong of 60 claims
    assert says([(3, 1, 4)]) == "too little data"                # 25% wrong and 75% found, but in one person
    assert says([]) == "too little data" and says([(0, 0, 0)] * 30) == "too little data"


def test_one_gene_that_fails_is_enough():
    good, bad = n.numbers([(10, 0, 10)] * 30), n.numbers([(8, 2, 10)] * 30)
    assert n.verdict([good, bad], 30, 30) == n.verdict([bad, good], 30, 30) == "doesn't work"


def person(*rows, claimed=(), **more):
    return {"rows": [{"class": c, "gene": g, "prediction_keys": k} for c, g, k in rows], "claimed": dict(claimed),
            "changes": {("GBA1", 5, "A", "C")}, "wrong": [], "failed": False, "agrees": True, "unnamed": 0,
            "dropped": 0, "second": ["GBA1", None], "converted": set(), **more}


def test_calls_without_a_name_are_claims_on_the_disease_gene_or_left_out():
    p = person(("correct_copy", "GBA1", ["a"]), ("unassigned", "GBA1", ["b"]), ("false_call", None, ["c"]),
               ("false_call", "GBAP1", ["d"]), claimed={"a": "GBA1", "b": None, "c": None, "d": "GBAP1"})
    assert n.counts(p, "GBA1", False) == [(1, 2, 2), (1, 1, 2)]          # found without a name is not found
    assert n.counts(p, "GBA1", True) == [(1, 1, 2), (1, 0, 2)]


def test_what_a_few_people_carry_cannot_be_worked_out():
    one = [("correct_copy", "GBA1", ["a"])] * 7
    people = [person(*one, claimed={"a": "GBA1"}) for _ in range(23)] + [
        person(("false_call", "GBA1", ["a"]), *one, claimed={"a": "GBA1"}, agrees=False) for _ in range(5)]
    got = n.report(people, "GBA1")
    rest = got["without_people_whose_molecules_show_other_genes"]
    assert set(rest) == {"verdict", "all_copies", "disease_gene"} and set(rest["all_copies"]) == {"wrong", "found"}

    def shares(x):
        if isinstance(x, (dict, list)):
            return [s for y in (x.values() if isinstance(x, dict) else x) for s in shares(y)]
        return [x] if isinstance(x, float) else []

    assert got["all_calls"]["all_copies"]["wrong"]["share"] == 0.025 and len(shares(got)) > 20       # 5 of 201
    assert all(s == round(s, 3) for s in shares(got))


def test_the_report_gives_no_small_numbers_of_people():
    one = [("correct_copy", "GBA1", ["a"])] * 5
    people = [person(*one, claimed={"a": "GBA1"}) for _ in range(28)] + [
        person(("missed.no_record", "GBA1", []), failed=True),
        person(*one, claimed={"a": "GBA1"}, agrees=False, wrong=[(("GBAP1", 7, "", "C"),)] * 2, converted={"GBA1"})]
    got = n.report(people, "GBA1")
    assert got["people"] == 30 and got["all_calls"]["verdict"] == "works in new people"
    assert got["people_whose_reading_failed"] == got["people_whose_molecules_show_other_genes"] == "fewer than 5"
    assert set(got["without_people_whose_reading_failed"]) == {"verdict"}          # it concerns one person
    assert (got["wrong_claims"], got["different_wrong_claims"], got["different_changes"]) == (2, 1, 1)
    assert (got["disease_gene_copies_with_a_second_name"], got["of_these_with_another_name"]) == (30, 0)
    assert (got["disease_gene_changes_of_people_with_a_converted_copy_of_it"], got["of_these_found"]) == (5, 5)
