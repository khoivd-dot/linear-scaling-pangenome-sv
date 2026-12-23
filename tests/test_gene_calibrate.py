"""B06/B09 calibration on invented people: rows are read right, one constant moves at a time, and the simulation is honest."""
import csv
import json
import os
import random
import sys

import pytest

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
sys.path.insert(0, os.path.join(ROOT, "tests"))
import test_gene_score as kit  # noqa: E402
from gene_benchmark import calibrate, match, schema  # noqa: E402

rng = random.Random(5)
SEQ = "".join(rng.choice("ACGT") for _ in range(40_000))
SEQ = SEQ[:5000] + "GCAAAAAATC" + SEQ[5010:]      # a run of six A at 5002
OTHER = {"A": "C", "C": "G", "G": "T", "T": "A"}
HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"


def snv(p):
    return p + 1, SEQ[p], OTHER[SEQ[p]]


def vcf(path, rows):
    path.write_text(HEAD + "".join(f"c\t{p}\t.\t{r}\t{a}\t60\tPASS\t.\tGT\t{g}\n" for p, r, a, g in rows))


@pytest.fixture
def person(tmp_path):
    (tmp_path / "ref.fa").write_text(f">c\n{SEQ}\n")
    # haplotype 1: the A deletion written at its right end, a het SNV, a pair of SNVs 30 bp apart
    vcf(tmp_path / "t_1.vcf", [(5007, "AA", "A", 1), (*snv(9000), 1), (*snv(20000), 1), (*snv(20030), 1), (*snv(38000), 1)])
    vcf(tmp_path / "t_2.vcf", [(5002, "CA", "C", 1), (*snv(20000), 1)])
    for h in (1, 2):
        (tmp_path / f"t_{h}.bed").write_text("c\t1000\t30000\n")
    (tmp_path / "sd.bed").write_text("c\t19000\t21000\n")
    block = SEQ[20000:20031]
    vcf(tmp_path / "x.vcf", [(5002, "CA", "C", "1/1"), (*snv(9000), "0/1"), (*snv(20000), "1/1"), (*snv(20030), "0/1"),
                             (*snv(25000), "0/1"), (*snv(35000), "0/1")])
    vcf(tmp_path / "y.vcf", [(20001, block, OTHER[block[0]] + block[1:-1] + OTHER[block[-1]], "0/1"),
                             (10001, SEQ[10000], SEQ[10000] + "ACGT" * 20, "0/1")])
    return tmp_path


def test_rows_are_read_as_changes_with_dose_and_haplotypes(person):
    truth, again = calibrate.read_truth(str(person / "t"), "c", SEQ, [("c", 1000, 30000)])
    assert again == 0 and [(t["variant"]["start"], t["dose"], t["haplotypes"]) for t in truth] == [
        (5002, 2, [1, 2]), (9000, 1, [1]), (20000, 2, [1, 2]), (20030, 1, [1])]   # 38000 is outside the mask
    calls = calibrate.read_calls(str(person / "x.vcf"), "c", SEQ)
    assert [(c["dose"], c["haplotypes"]) for c in calls[:2]] == [(2, ["*"]), (1, None)]
    assert len(calibrate.read_calls(str(person / "y.vcf"), "c", SEQ)) == 1        # the 80 bp insertion is an SV


def test_constants_change_one_at_a_time_and_are_restored(person):
    rows = []
    out = calibrate.constants(str(person / "ref.fa"), "c", [
        (str(person / "t"), str(person / "sd.bed"), {"x": str(person / "x.vcf"), "y": str(person / "y.vcf")})], rows)
    assert rows == [{"pairs": [2, 0, 0, 0]}]                   # both arms found both units in the duplication
    assert {k: getattr(match, k) for k in calibrate.GRID} == out["base"] == \
        {"CLUSTER_GAP": 10, "MAX_ITEMS": 6, "JOIN_GAP": 10}
    base, wide = out["settings"][0]["arms"], out["settings"][1]
    assert base["x"] == {"sd": {"correct_copy": 2},
                         "other": {"correct_copy": 2, "false_call": 1, "unverified_call": 1}}   # 35000 is outside the mask
    assert base["y"]["sd"] == {"correct_copy": 2} and base["y"]["other"] == {"missed.no_record": 2}
    assert (wide["changed"], wide["CLUSTER_GAP"]) == ("CLUSTER_GAP", 20)
    assert len(out["settings"]) == 1 + 4 + 3 + 3


def test_choice_follows_the_written_rule():
    def setting(name, value, **classes):
        return {**base, **({name: value} if name else {}), "changed": name, "arms": {"x": {"sd": classes, "other": {}}}}
    base = {"CLUSTER_GAP": 50, "MAX_ITEMS": 10, "JOIN_GAP": 10}
    out = {"truth_units": 1000, "base": base, "settings": [
        setting(None, None, correct_copy=900), setting("CLUSTER_GAP", 10, correct_copy=898),
        setting("CLUSTER_GAP", 20, correct_copy=899), setting("CLUSTER_GAP", 200, correct_copy=890),
        setting("MAX_ITEMS", 6, **{"missed.search_limit": 6}), setting("MAX_ITEMS", 8, **{"missed.search_limit": 5})]}
    assert calibrate.choose(out, "CLUSTER_GAP") == 20
    assert calibrate.choose(out, "MAX_ITEMS") == 8


def test_family_simulation_covers_more_with_more_families(tmp_path):
    donors = [{"pairs": [40, 10, 20 + i, 30 - i]} for i in range(8)]
    out = calibrate.families(donors, events=(None, 2), studies=150, reps=200, sizes=(5, 30))
    assert out["true_mean"] == pytest.approx(0.5 * (0.10 + 0.035))
    cell = {(c["events"], c["families"]): c for c in out["cells"]}
    assert cell[None, 30]["coverage"] >= 0.88 and cell[None, 30]["power"] > cell[None, 5]["power"]
    assert cell[2, 30]["power"] < cell[None, 30]["power"]      # two events per donor say less than a hundred
    assert cell[2, 30]["informative_families"] < cell[None, 30]["informative_families"] <= 30
    (tmp_path / "d.json").write_text(json.dumps({"effect": donors[:3]}))
    calibrate.main(["families", str(tmp_path / "d.json"), str(tmp_path / "o.json"), "--studies", "3", "--reps", "20"])
    assert len(json.loads((tmp_path / "o.json").read_text())["cells"]) == len(calibrate.FAMILIES)


def test_simulated_gain_keeps_the_share_of_disagreement():
    rng, d = random.Random(3), [{"pairs": [500, 100, 300, 100]}]
    v = list(calibrate.study(d, 4000, 1, 0.5, rng).values())       # one event each: +1, -1 or 0
    assert v.count(1) / 4000 == pytest.approx(0.25, abs=0.02) and v.count(-1) / 4000 == pytest.approx(0.15, abs=0.02)


def test_people_without_events_are_recruited_but_give_no_value():
    d, rng = [{"pairs": [50, 0, 50, 0]}], random.Random(1)
    sizes = [len(calibrate.study(d, 40, [0, 0, 0, 7], 1, rng)) for _ in range(200)]
    assert sum(sizes) / 200 == pytest.approx(10, abs=0.7)       # one listed person in four has events


def test_smallest_detectable_gain_against_the_normal_formula():
    # arms agree unless the gain needs otherwise, so one event is +1 with probability g and 0 otherwise
    donors = [{"pairs": [80, 0, 1, 19]}]
    out = calibrate.families(donors, events=[[50]], studies=300, reps=300, sizes=(5,), detect=(20,))
    want = next(g for g in calibrate.GAINS if g - 0.01 >= (1.96 + 1.2816) * (g * (1 - g) / 1000) ** 0.5)
    assert [c["families"] for c in out["cells"]] == [5, 20]
    assert out["smallest_detectable_gain"][0]["gain"] == pytest.approx(want, abs=0.0101)
    assert out["missed_by_a"] == pytest.approx(0.2) and out["disagreement"] == pytest.approx(0.01)


def test_counts_file_is_checked(tmp_path):
    (tmp_path / "d.json").write_text(json.dumps({"effect": [{"pairs": [5, 0, 2, 3]}]}))
    for bad in ([], [0, 0], [1.5], ["HG1"]):
        (tmp_path / "c.json").write_text(json.dumps(bad))
        with pytest.raises(ValueError, match="whole numbers"):
            calibrate.main(["families", str(tmp_path / "d.json"), str(tmp_path / "o"), "--counts", str(tmp_path / "c.json")])


def test_rare_harm_needs_many_families_before_its_interval_is_right():
    out = calibrate.families([{"value": 0}] * 9 + [{"value": 1}], "false_calls", studies=300, reps=200, sizes=(5, 60))
    few, many = out["cells"]
    assert out["true_mean"] == 0.1 and "power" not in few
    assert few["coverage"] < 0.6 < 0.88 < many["coverage"]     # 59% of 5-family studies see no false call at all


def two_builds():
    """Three donors, two of them related. The second build loses one right call and gains one false call."""
    t = [kit.truth(f"t{s}{at}", "SMN1", kit.var("SMN1", at), s=s) for s in ("s1", "s2", "s3") for at in (200, 400)]
    calls = [kit.call(f"{arm}{s}{at}", "SMN1", kit.var("SMN1", at), s=s, arm=arm)
             for arm, ats in (("A+", (200,)), ("B+", (200, 400))) for s in ("s1", "s2", "s3") for at in ats]
    other = [c for c in calls if c["prediction_key"] != "B+s1400"] + [kit.call("x", "SMN2", kit.var("SMN2", 100), s="s1")]
    fam = {"s1": "f1", "s2": "f2", "s3": "f2"}
    return [kit.bundle(t, c, specimens=("s1", "s2", "s3"), families=fam) for c in (calls, other)]


def test_limits_come_from_the_change_between_two_builds():
    one, two = two_builds()
    out = calibrate.limits(one, two, kit.E)
    assert out["noise"]["effect"]["estimate"] == pytest.approx(0.5 / 3) and out["noise"]["false_calls"]["estimate"] == \
        pytest.approx(1 / 3)
    assert out["limits"] == {"benefit_margin": 0.5,            # both draws are family f1
                             "wrong_copy_limit": 0.01, "lost_coverage_limit": None,
                             "false_calls_limit": pytest.approx(1 / 3)}   # a sixth of the calls lost is over the ceiling
    still = calibrate.limits(one, one, kit.E)
    assert still["limits"]["false_calls_limit"] == 0.1 and still["limits"]["lost_coverage_limit"] == 0.01
    assert still["limits"]["benefit_margin"] == pytest.approx(2 * (1 - 0.025 ** 0.5))
    two["reference"] = two["reference"][1:]
    with pytest.raises(ValueError, match="differ in reference"):
        calibrate.limits(one, two, kit.E)
    one["protocol"]["partition"] = "final"
    with pytest.raises(ValueError, match="only read development"):
        calibrate.donors(one, kit.E)


def test_donor_rows_have_no_names_and_one_person_per_family():
    out = calibrate.donors(two_builds()[1], kit.E)
    assert out["effect"] == [{"pairs": [1, 0, 0, 1]}, {"pairs": [1, 0, 1, 0]}]
    assert out["false_calls"] == [{"value": 1}, {"value": 0}]


THREE = ("A+", "B+", "C+")


def test_readout_judges_claims_only_where_the_mask_is_open():
    ref = [kit.truth("u1", "SMN1", kit.var("SMN1", 50)), kit.truth("u2", "SMN1", kit.var("SMN1", 200)),
           kit.truth("u3", "SMN1", kit.var("SMN1", 50), s="s2"), kit.truth("u4", "SMN1", kit.var("SMN1", 200), s="s2")]
    calls = []
    for a in THREE:
        calls += [kit.call("c1", "SMN1", kit.var("SMN1", 50), arm=a),                # correct, mask open
                  kit.call("c2", "SMN2", kit.var("SMN2", 200), arm=a),               # wrong copy
                  kit.call("c3", "SMN1", kit.var("SMN1", 500), arm=a),               # false call
                  kit.call("c4", "SMN1", kit.var("SMN1", 50), s="s2", arm=a),        # correct, but this person has no mask
                  kit.call("c5", "SMN2", kit.var("SMN2", 200), s="s2", arm=a)]       # wrong, and nobody can tell
    b = kit.bundle(ref, calls, specimens=("s1", "s2"), arms=THREE)
    b["masks"][1]["intervals"] = []
    got = calibrate.reading(b, kit.E)["B+"]
    assert got["claims"] == {"contradicted": 1, "correct": 1, "outside_mask": 1, "unresolved": 1, "wrong_copy": 1}
    assert (got["judged"], got["people"], got["recovery"]) == (3, 2, 0.5)
    assert got["error_share"] == pytest.approx(2 / 3)
    b["protocol"]["partition"] = "final"
    with pytest.raises(ValueError, match="development"):
        calibrate.reading(b, kit.E)


def test_an_over_placed_call_is_one_error():
    ref = [kit.truth("u1", "SMN1", kit.var("SMN1", 50))]
    calls = [kit.call(f"c{g}", g, kit.var(g, 50), arm=a) for a in THREE for g in ("SMN1", "SMN2")]
    got = calibrate.reading(kit.bundle(ref, calls, arms=THREE), kit.E)["A+"]
    assert got["claims"] == {"contradicted": 1, "correct": 1} and got["recovery"] == 0


def test_readout_rule_is_picked_as_written():
    def rule(recovery, errors=0.02, judged=100, **other):
        arm = {"judged": judged, "people": 4, "error_share": errors, "recovery": recovery}
        return {a: dict(arm, **other.get(a[0], {})) for a in THREE}
    rules = {"k31m2": rule(0.70), "k51m2": rule(0.80), "k51m3": rule(0.79), "k71m4": rule(0.81),
             "k31m3": rule(0.95, errors=0.06), "k31m4": rule(0.95, C={"judged": 59})}
    assert calibrate.pick(rules, THREE) == "k51m3"      # within 2 points of 0.81: the smallest k, then more molecules
    assert calibrate.pick(rules, ("B+",)) == "k31m4"    # B+ alone has enough claims there
    assert calibrate.pick({"k31m2": rule(0.9, errors=0.051)}, THREE) is None
    # the mean over the arms decides, so one arm may be above 5%
    assert calibrate.pick({"k31m2": rule(0.9, errors=0.04, A={"error_share": 0.07})}, THREE) == "k31m2"


def test_readout_command(tmp_path):
    ref = [kit.truth("u1", "SMN1", kit.var("SMN1", 50))]
    b = kit.bundle(ref, [kit.call("c1", "SMN1", kit.var("SMN1", 50), arm=a) for a in THREE], arms=THREE)
    (tmp_path / "b.json").write_text(json.dumps(b))
    calibrate.main(["readout", str(tmp_path / "o.json"), f"k31m2={tmp_path / 'b.json'}", f"k51m2={tmp_path / 'b.json'}"])
    out = json.loads((tmp_path / "o.json").read_text())
    assert out["choice"] is None and out["rules"]["k31m2"]["A+"]["judged"] == 1     # one claim is far below 60
    with pytest.raises(ValueError, match="k51m3"):
        calibrate.main(["readout", str(tmp_path / "o.json"), f"first={tmp_path / 'b.json'}"])


def pilot(per_person=20, right=None, wrong=(), extra=(), people=("s1", "s2", "s3", "s4")):
    """Four people with changes on SMN1. right: arm -> how many of them it finds; wrong: arms that also make one wrong
    call per person; extra: arms that make eight."""
    at = [i for i in range(20, 20 + 12 * per_person, 12) if not 90 < i < 120]
    t = [kit.truth(f"{s}{i}", "SMN1", kit.var("SMN1", i), s=s) for s in people for i in at]
    calls = [kit.call(f"{s}{i}", "SMN1", kit.var("SMN1", i), s=s, arm=a)
             for a in THREE for s in people for i in at[:(right or {}).get(a, len(at))]]
    calls += [kit.call(f"w{s}{j}", "SMN2", kit.var("SMN2", 420 + 15 * j), s=s, arm=a) for a in THREE for s in people
              for j in range(8 if a in extra else 1 if a in wrong else 0)]
    return kit.bundle(t, calls, specimens=people, arms=THREE)


def unknown(a=0.3, b=0.3, joined_a=None):
    return {"arms": {"A": {"unknown_share": a, "joined_unknown_share": a if joined_a is None else joined_a},
                     "B": {"unknown_share": b, "joined_unknown_share": b}}}


def results(one, two=None, u1=unknown(), u2=unknown(), cause=None):
    out = calibrate.gate(one, two or one, [u1, u2], kit.E, cause)
    return out["result"], {c["check"] for c in out["checks"] if c["result"] not in ("go_on", "not_judged")}


def test_pilot_goes_on_only_when_every_check_passes():
    some = {"A+": 15, "B+": 17}
    assert results(pilot(right=some)) == ("go_on", set())
    stopped = ("development", {"unknown_panel_share"})      # in either direction, on either build, for either share
    for u in (unknown(a=0.36), unknown(b=0.36), unknown(joined_a=0.36)):
        assert results(pilot(right=some), u1=u) == results(pilot(right=some), u2=u) == stopped
    assert results(pilot(right=some), u1=unknown(a=0.36), cause="how the method works") == ("go_on", set())
    assert results(pilot(right={"A+": 17, "B+": 17})) == ("hold", {"gain"})                      # no gain
    assert results(pilot(right={"A+": 16, "B+": 15})) == ("hold", {"gain"})
    assert results(pilot(right=some, wrong=("A+", "B+"))) == ("go_on", set())                     # one error in 18
    assert results(pilot(right=some, extra=("A+", "B+"))) == ("development", {"error_share"})
    assert results(pilot(right=some, extra=("B+",))) == ("development", {"error_share", "added_errors"})
    assert results(pilot(right={"A+": 15, "B+": 17}), pilot(right={"A+": 15, "B+": 15})) == ("development", {"rerun_noise"})


def test_pilot_with_few_claims_is_exploratory_and_its_errors_are_not_judged():
    one = pilot(per_person=12, right={"A+": 8, "B+": 9})
    out = calibrate.gate(one, one, [unknown()] * 2, kit.E)
    state = {c["check"]: c["result"] for c in out["checks"]}
    assert out["result"] == "exploratory" and state["fewest_judged_claims"] == "exploratory"
    assert state["error_share"] == state["added_errors"] == "not_judged"


def test_pilot_goes_back_for_failures_low_recovery_and_a_person_without_an_answer():
    some = {"A+": 15, "B+": 17}
    one = pilot(right=some)
    one["execution"][0].update(status="failed", reason_code="test")
    cell = one["execution"][0]
    one["prediction"] = [p for p in one["prediction"] if (p["specimen_key"], p["arm"]) != (cell["specimen_key"], cell["arm"])]
    assert "cells_that_did_not_finish" in results(one)[1]
    assert results(pilot(per_person=30, right={"A+": 4, "B+": 5}))[1] >= {"recovery"}
    one = pilot(right=some)
    one["prediction"] = [p for p in one["prediction"] if p["specimen_key"] != "s4"]
    got = results(one)
    assert got[0] == "development" and "people_without_a_correct_variant" in got[1]


def test_decision_table_covers_every_endpoint_and_approves_nothing():
    with open(os.path.join(ROOT, "docs", "frontier", "FRONTIER_GENE_DECISIONS.csv"), newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert list(rows[0]) == ("track,registration,gate,endpoint,contrast,unit,minimum_families,minimum_informative_pairs,"
                             "benefit_margin,harm_limit,coverage_limit,confidence_rule,decision,reason,owner,review_date").split(",")
    assert {r["endpoint"] for r in rows} == set(schema.ENDPOINTS)
    for r in rows:
        assert r["reason"] and r["decision"] and not None in r
        assert not any(r[k] for k in ("minimum_families", "minimum_informative_pairs", "benefit_margin", "harm_limit",
                                      "coverage_limit"))      # Khoa approves these; none is settled
