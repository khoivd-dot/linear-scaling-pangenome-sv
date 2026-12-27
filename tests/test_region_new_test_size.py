import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier"))
import region_new_test_size as size  # noqa: E402


def test_left_takes_out_used_development_failed_and_not_passing():
    ok, no = {"passes": True}, {"passes": False}
    first = {"regions": {"dev": ok, "used": ok, "failed": ok, "disease": ok, "gap": no, "a": ok, "b": ok}}
    screen = {"draw": {"g": ["dev", "used", "failed", "disease", "gap", "a", "b"]}}
    main = {"random": {"draw, g": ["used"]}, "with_a_disease_gene": ["disease"], "judged": {"failed": no, "a": ok}}
    further = {"draw": {"g": ["x", "y"]}, "checked": {"x": ok, "y": no}}
    assert size.left(first, further, screen, main) == {"g": [["a", "b"], ["x"]]}


def test_answers():
    assert size.answer(0.0, 0.9) == {"no worse": True, "better": False, "worse by over 1 point": False}
    assert size.answer(0.0, 1.1)["no worse"] is False
    assert size.answer(1.2, 1.0)["better"] and not size.answer(0.8, 0.5)["better"]
    assert size.answer(-2.0, 0.9)["worse by over 1 point"]


def test_on_the_border_an_answer_is_rare():
    w, n = dict(zip(size.TESTED, (0.35, 0.65))), dict(zip(size.TESTED, (30, 45)))
    got = size.normal(3, -1.0, w, n, random.Random(1))   # 2.5% on each side by construction of a 95% interval
    assert 1 <= got["no worse"] <= 4 and 1 <= got["worse by over 1 point"] <= 4
