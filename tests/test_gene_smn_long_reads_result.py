"""Totals of the SMN main run. Invented records only."""
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier"))
from gene_benchmark import smn_long_reads_result as r  # noqa: E402

ONE = "ACGTTGCAATCCGGATTACAGGCATCAGTCGTAAAACTGCT"
TWO = ONE[:20] + "C" + ONE[21:]
WINDOWS = [{"window_key": "SMN", "copy_key": g, "contig": "chr5", "start": at, "strand": "+", "sequence": seq,
            "blocks": [[0, 0, 41]]} for g, at, seq in (("SMN1", 1000, ONE), ("SMN2", 100, TWO))]
HEAD = "gene position ref alt molecules molecules_here genotype filter"


def person(tmp, name, calls, usable=True, exit_="0", copies=3.1):
    """One folder as the machine leaves it, and the person's assembly: two copies of SMN1 and one of SMN2."""
    d = tmp / name
    for x in r.READINGS:
        (d / x).mkdir(parents=True, exist_ok=True)
        if usable and exit_ == "0":
            rows = ["\t".join(c.split()).replace("-", "") + "\n" for c in [HEAD, *calls]]
            (d / x / "calls.tsv").write_text("".join(rows))
    (d / "person.txt").write_text(name + "\n")
    (d / "exit").write_text(exit_ + "\n")
    (d / "identity.json").write_text(json.dumps({"run1.sam": {"usable": usable}, "run2.sam": {"usable": False}}))
    if usable:
        (d / "keep.json").write_text(json.dumps({"copies_by_depth": copies}))
        (d / "name.json").write_text(json.dumps({"parts_named": {"SMN1": 40, "SMN2": 20, "unknown": 9}}))
    else:
        (d / "no_usable_run").touch()
    a, b, c = (["1.1", "usable", []], ["2.1", "usable", []], ["1.2", "usable", []])
    return d, {"id": name, "copies": [["1.1", "SMN1", []], ["2.1", "SMN1", []], ["1.2", "SMN2", []]],
               "mask": {"SMN1": [[1000, 1041]], "SMN2": [[100, 141]]},
               "changes": [["SMN1", 1005, "G", "T", [a]], ["SMN1", 1032, "A", "", [a, b]],
                           ["SMN2", 110, "C", "A", [c]],
                           ["SMN2", 137, "T", "G", [["1.2", "repeat", []]]]]}      # in a repeat: not counted


def test_totals(tmp_path):
    right = ["SMN1 1005 G T 20 40 0|1 PASS", "SMN1 1032 A - 40 40 1|1 PASS", "SMN2 110 C A 20 20 1|1 PASS"]
    rows = [person(tmp_path, "good", right),
            person(tmp_path, "poor", [right[0].replace("20 40", "40 40"), "SMN1 1010 C A 9 40 0|1 PASS",
                                       "SMN2 125 C T 9 20 0|1 PASS"], copies=4.4),
            person(tmp_path, "failed", [], exit_="1"), person(tmp_path, "stranger", [], usable=False)]
    got = r.result([d for d, _ in rows], {p["id"]: p for _, p in rows}, WINDOWS)
    assert (got["people"], got["runs"], got["runs_left_out"], got["people_without_a_usable_run"],
            got["people_with_a_run_but_no_answer"], got["called"]) == (4, 8, 5, 1, 1, "pilot")
    main = got["readings"]["all molecules"]
    assert main["changes"] == {"right gene": 4, "wrong gene": 1, "missed": 1, "cannot tell": 3}
    assert main["mean_over_people_percent"]["right gene"][0] == 44.4            # 3 of 3, 1 of 3, 0 of 3
    assert got["with_people_without_a_usable_run_as_cannot_tell"]["right gene"][0] == 33.3
    assert main["false_calls"] == {"one base": 1, "indel": 0} and main["different_changes"] == 3
    assert main["people_with_an_answer"] == 2 and main["false_calls_per_person_with_an_answer"] == 0.5
    assert main["false_calls_per_10_kb"] == round(1 / 164 * 1e4, 4)                 # 2 people, 82 bases each
    assert got["upper_limit_if_an_error_is_seen_in_nobody_percent"] == 84.2            # 0 of 2
    assert main["people_with_every_change_right_and_no_false_call"] == 1
    assert list(main["by_kind"]["indel, run of one base"].values()) == [1, 0, 1, 1]
    assert got["gene_copy_numbers_that_agree_with_the_assembly"] == {"agree": 3, "of": 4}    # 4.4 copies: 3 and 1
    assert got["number_of_copies_with_the_change"] == {"right": 3, "other": 1}
    assert set(got["changes_set_aside_because_the_reference_does_not_settle_them"].values()) == {"fewer than 5"}
    assert not {"good", "poor", "failed", "stranger"} & set(json.dumps(got).split('"')[1::2])


def test_a_change_in_a_run_of_one_base():
    assert r.in_run("CCGAAAATC", (5, "A", "")) and r.in_run("CCGAAAATC", (7, "", "AA"))
    assert not r.in_run("CCGAAATCC", (3, "A", "")) and not r.in_run("CCGAAAATC", (7, "", "T"))
    assert not r.in_run("CCGATATATC", (3, "AT", ""))
