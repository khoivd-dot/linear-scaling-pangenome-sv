"""Gene benchmark B02: masked packets, practice cases and grading of the two AI reviewers. Invented records only."""
import os
import random
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier"))
from gene_benchmark import reference, review as r  # noqa: E402


def vote(presence="absent", copy="none", adequate=True, **checks):
    return {"packet": "1", "checklist": {**dict.fromkeys(r.CHECKLIST, "yes"), **checks}, "adequate": adequate,
            "presence": presence, "copy_key": copy, "reason": "row 1"}


def test_practice_cases_show_what_their_answer_says():
    for seed in range(20):
        rng = random.Random(seed)
        for kind in r.KINDS:
            facts, (presence, copy) = r.case(kind, rng)
            assert r.packet(facts, "1") and kind not in r.packet(facts, "1")
            with_change = [c for c in facts["copies"] if c["base"] == facts["alt"]]
            names = {"SMN1" if c["like1"] - c["like2"] >= 10 else "SMN2" if c["like2"] - c["like1"] >= 10 else None
                     for c in with_change}
            if presence == "present":
                assert names == {copy}
            if presence == "absent":
                assert not with_change and facts["total"] == len(facts["copies"])
                assert all(sum(m["copy"] == n for m in facts["molecules"]) >= r.MIN_MOLECULES for n in range(1, 5))


def test_a_packet_that_would_unmask_the_case_is_refused():
    facts, _ = r.case("absent", random.Random(1))
    for word in ("HG00001", "GM12345", "Parascopy", "vg", "path-walk", "an SMA carrier"):
        with pytest.raises(ValueError, match="unmask"):
            r.packet(dict(facts, technology=word), "1")


def test_votes_count_as_the_rules_say():
    assert r.answer(vote("present", "SMN1")) == ("present", "SMN1")
    assert r.answer(vote("cannot_tell", adequate=False, enough_molecules="no")) == ("cannot_tell", None)
    assert r.answer(vote("present", copy_named_by_rule="no")) == ("present", None)
    for bad in (vote(enough_molecules="no"), vote("absent", "SMN1"), vote("maybe"), {"packet": "1"}):
        with pytest.raises((ValueError, KeyError)):
            r.answer(bad)


def test_one_overclaim_fails_a_reviewer_and_caution_is_counted_apart():
    answers = {str(i): [k, "absent", None] for i, k in enumerate(r.KINDS)}
    right = {k: vote() for k in answers}
    assert r.grade_practice(right, answers)["passed"]
    assert not r.grade_practice({**right, "0": vote("present", "SMN1")}, answers)["passed"]
    careful = vote("cannot_tell")
    g = r.grade_practice({**right, "0": careful, "1": careful, "2": None}, answers)
    assert (g["exact"], len(g["too_cautious"]), len(g["invalid"]), g["passed"]) == (9, 2, 1, False)
    assert r.agreement(right, {**right, "0": careful, "1": None}) == len(answers) - 2


def test_two_reviewers_who_differ_leave_the_event_unresolved():
    votes = [dict(vote("present", c), reviewer=n) for n, c in (("a", "SMN1"), ("b", "SMN2"))]
    assert reference.settle(votes)["resolution"] == "unresolved"
