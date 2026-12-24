"""Gene benchmark B06: matching, scoring and the independent results check. Every sequence and call here is invented."""
import copy
import json
import os
import random
import sys

import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
from gene_benchmark import check_results, match, schema, score  # noqa: E402

rng = random.Random(7)
SEQ1 = list("".join(rng.choice("ACGT") for _ in range(600)))
SEQ1[100:112] = "GCAAAAAAATCG"            # an A run at 102-108 for shifted indels
SEQ1[300:304] = "TCAG"
SEQ2 = list(SEQ1)
PSV = 400                                 # the two copies differ here
SEQ1[PSV], SEQ2[PSV] = "C", "T"
SEQ1, SEQ2 = "".join(SEQ1), "".join(SEQ2)
START = {"SMN1": 7000, "SMN2": 1000}
SEQ = {"SMN1": SEQ1, "SMN2": SEQ2}
WINDOWS = [dict(window_key="w1", copy_key=c, contig="c5", start=START[c], strand="+", sequence=SEQ[c],
                blocks=[[0, 0, 600]]) for c in START]
OTHER = {"A": "C", "C": "G", "G": "T", "T": "A"}
E = "smn.small_variant"


def var(gene, at, ref=None, alt=None):
    """A change at local position at of a copy; an SNV when only the position is given."""
    ref = SEQ[gene][at] if ref is None else ref
    alt = OTHER[ref] if alt is None else alt
    s = START[gene] + at
    return dict(build="synthetic", contig="c5", start=s, end=s + len(ref), ref=ref, alt=alt, strand="+")


def truth(unit, gene, v, s="s1", value="present", e=E, **kw):
    r = dict(schema_version="1", run_id="r", specimen_key=s, locus=schema.ENDPOINTS[e][0], endpoint=e, unit_key=unit,
             callable_mask_id="m", evidence="synthetic", evidence_group="g", dependence=None, resolution="resolved",
             value=value, variant=v, dose=None, copy_key=gene, copy_level="paralog" if gene else "none", phase_set=None,
             haplotypes=None, version="1", uncertainty=None)
    r["class"] = "negative" if value == "absent" else "positive" if value else "unknown"
    return dict(r, **kw)


def call(key, gene, v, s="s1", arm="B+", value="present", e=E, **kw):
    return dict(dict(schema_version="1", run_id="r", specimen_key=s, locus=schema.ENDPOINTS[e][0], endpoint=e, arm=arm,
                     replicate=0, prediction_key=key, status="called", value=value, alternatives=None, variant=v, dose=None,
                     copy_key=gene, copy_level="paralog" if gene else "none", resolution="resolved" if gene else "partial",
                     phase_set=None, haplotypes=None, confidence=None, scope="unknown", reason_code=None, qc_flags=None,
                     native_digest=None), **kw)


def quiet(key, v, status, **kw):
    return call(key, None, v, value=None, status=status, reason_code="test", resolution="unresolved", **kw)


def on(*labels):
    return dict(phase_set="p1", haplotypes=list(labels))


def bundle(reference, predictions, specimens=("s1",), arms=("A+", "B+"), e=E, status=None, families=None, **protocol):
    lim = dict.fromkeys(score.LIMITS)
    p = dict(run_id="r", plan={e: list(arms)}, contrast=["B+", "A+"], partition="development", replicate=0, seed=1,
             bootstrap=200, alpha=0.05, limits=dict(lim, **protocol.pop("limits", {})))
    p.update(protocol)
    return dict(
        protocol=p, windows=WINDOWS, reference=reference, prediction=predictions,
        cohort=[dict(specimen_key=s, donor_key="d" + s, family_cluster=(families or {}).get(s, "f" + s),
                     partition="development") for s in specimens],
        masks=[dict(specimen_key=s, endpoint=e, callable_mask_id="m",
                    intervals=[["c5", START[c], START[c] + 600] for c in START]) for s in specimens],
        execution=[dict(schema_version="1", run_id="r", specimen_key=s, locus=schema.ENDPOINTS[e][0], endpoint=e, arm=a,
                        replicate=0, status=(status or {}).get((s, a), "called"),
                        reason_code=None if (status or {}).get((s, a), "called") == "called" else "test")
                   for s in specimens for a in arms])


def run(b):
    """Score a bundle and require the independent checker to agree with it."""
    report, ledger = score.score(b)
    assert check_results.check(b, json.loads(json.dumps(report)), ledger) == []
    return report, ledger


def classes(reference, predictions, **kw):
    """Class per unit or leftover call, for arm B+."""
    _, ledger = run(bundle(reference, predictions, **kw))
    return {r["event_group"].split(":", 1)[1]: r["class"] for r in ledger if r["arm"] == "B+"}


# ---- the kit's own fixture ----

KIT = json.load(open(os.path.join(ROOT, "tests", "fixtures", "gene_score_kit.json")))
GENE = {"copy1": "SMN1", "copy2": "SMN2"}


def test_kit_events_give_the_kit_counts():
    refs, preds = [], []
    for i, r in enumerate(r for r in KIT["rows"] if r["endpoint"] == "event"):
        at = 150 + 20 * i
        home = GENE.get(r["truth"], "SMN2")
        kw = {} if r["truth"] in GENE else dict(value="absent") if r["truth"] == "absent" else \
            dict(value=None, resolution=r["truth"])
        gene = None if kw.get("resolution") else home
        refs.append(truth(r["unit"], gene, var(home, at), **kw))
        for arm in "AB":
            x, key, a = r[arm], r["unit"], arm + "+"
            if x in GENE:
                preds.append(call(key, GENE[x], var(GENE[x], at), arm=a))
            elif x == "unassigned":
                preds.append(call(key, None, var(home, at), arm=a))
            elif x == "absent":
                preds.append(call(key, home, var(home, at), arm=a, value="absent"))
            else:
                preds.append(quiet(key, var(home, at), x, arm=a))
    report, _ = run(bundle(refs, preds))
    out, want = report["endpoints"][E], KIT["expected"]["event"]
    assert out["flow"] == dict(enrolled=9, truth_positive=5, truth_absent=2, copy_resolved_positive=5, unresolved=1,
                               out_of_scope=1)
    for arm in "AB":
        got = {}
        for k, n in out["arms"][arm + "+"]["classes"].items():
            got[k.split(".")[0]] = got.get(k.split(".")[0], 0) + n
        for k in ("correct_copy", "wrong_copy", "unassigned", "missed", "false_positive", "confirmed_negative",
                  "negative_unanswered", "positive_unverified"):
            assert got.get(k, 0) == want[arm].get(k, 0), (arm, k)
        assert out["arms"][arm + "+"]["detection"]["num"] == want[arm]["detected"]
    assert out["contrast"]["paired"] == {"A+_only": 1, "B+_only": 1, "both_correct": 1, "neither_correct": 2}


@pytest.mark.parametrize("kit,e", [("cn_pair", "smn.gene_cn"), ("diplotype", "cyp2d6.diplotype")])
def test_kit_values_give_the_kit_counts(kit, e):
    def value(v):
        return dict(SMN1_full=v[0], SMN2_full=v[1], SMN_partial=0) if kit == "cn_pair" else v
    rows = [r for r in KIT["rows"] if r["endpoint"] == kit]
    refs, preds, status = [], [], {}
    for r in rows:
        known = r["truth"] != "unresolved"
        refs.append(truth("u", None, None, s=r["unit"], e=e, value=value(r["truth"]) if known else None,
                          resolution="resolved" if known else "unresolved"))
        for arm in "AB":
            if isinstance(r[arm], str):
                status[(r["unit"], arm + "+")] = r[arm]
            else:
                preds.append(call("p", None, None, s=r["unit"], arm=arm + "+", e=e, value=value(r[arm]), resolution="resolved"))
    report, _ = run(bundle(refs, preds, specimens=[r["unit"] for r in rows], e=e, status=status))
    out, want = report["endpoints"][e], KIT["expected"][kit]
    for arm in "AB":
        got = out["arms"][arm + "+"]
        assert got["states"].get("exact", 0) == want[arm].get("exact", 0)
        assert got["states"].get("incorrect", 0) == want[arm].get("incorrect", 0)
        assert got["exact"]["den"] == want["flow"]["resolved"]   # a failure stays in the denominator
        assert got["equal_sum"] == want[arm].get("equal_sum")
    assert {k.replace("+", ""): n for k, n in out["paired"].items() if n and k not in ("test", "note")} == want["paired"]


# ---- sequence matching ----

def test_shifted_and_padded_deletion_is_one_event():
    t = truth("t", "SMN1", var("SMN1", 101, "CA", "C"))
    assert classes([t], [call("c", "SMN1", var("SMN1", 107, "AAT", "AT"))]) == {"t": "correct_copy"}


def test_split_and_merged_records_match_with_known_phase_or_as_a_whole():
    mnv = truth("t", "SMN1", var("SMN1", 300, "TCAG", "TGTG"))
    a, b = var("SMN1", 301, "C", "G"), var("SMN1", 302, "A", "T")
    assert classes([mnv], [call("a", "SMN1", a, **on("1")), call("b", "SMN1", b, **on("1"))]) == {"t": "correct_copy"}
    plain = [call("a", "SMN1", a), call("b", "SMN1", b)]
    assert classes([mnv], plain) == {"t": "correct_copy"}
    # with another record in the cluster, choosing the two that fit would need their phase
    assert classes([mnv], plain + [call("c", "SMN1", var("SMN1", 305))]) == {
        "t": "missed.unphased", "a": "unverified_call", "c": "false_call"}
    assert classes([mnv], [call("a", "SMN2", var("SMN2", 301, "C", "G")), call("b", "SMN2", var("SMN2", 302, "A", "T"))]) == {
        "t": "wrong_copy"}
    got = classes([mnv], [call("a", "SMN1", a, **on("1")), call("b", "SMN1", b, **on("2"))])
    assert got == {"t": "missed.no_record", "a": "false_call"}   # in trans it is another haplotype
    # one compound record covers two reference units
    two = [truth("t1", "SMN1", a, **on("1")), truth("t2", "SMN1", b, **on("1"))]
    assert classes(two, [call("c", "SMN1", mnv["variant"])]) == {"t1": "correct_copy", "t2": "correct_copy"}


def test_one_haplotype_written_in_two_ways_scores_the_same():
    """Nine bases lost and the next one changed, or the first one changed and the nine after it lost."""
    seq = SEQ["SMN1"]
    at = next(i for i in range(130, 500) if seq[i] == seq[i + 1] != seq[i + 9])
    new = next(c for c in "ACGT" if c not in (seq[at], seq[at + 9], seq[at + 10]))
    t = [truth("t1", "SMN1", var("SMN1", at, seq[at:at + 9], ""), **on("1")),
         truth("t2", "SMN1", var("SMN1", at + 9, seq[at + 9], new), **on("1"))]
    a = [call("a", "SMN1", t[0]["variant"]), call("b", "SMN1", t[1]["variant"])]
    b = [call("a", "SMN1", var("SMN1", at, seq[at], new)), call("b", "SMN1", var("SMN1", at + 1, seq[at + 1:at + 10], ""))]
    assert classes(t, a) == classes(t, b) == {"t1": "correct_copy", "t2": "correct_copy"}
    rule = {r["equivalence_rule"] for r in run(bundle(t, b))[1] if r["arm"] == "B+"}
    assert rule == {"whole_cluster"}


def test_repeated_records_count_once_and_two_haplotypes_are_dose():
    v, w = var("SMN1", 101, "CA", "C"), var("SMN1", 107, "AAT", "AT")
    t = truth("t", "SMN1", v, dose=2)
    r, ledger = run(bundle([t], [call("a", "SMN1", v, dose=1, **on("1")), call("b", "SMN1", w, dose=1, **on("2"))]))
    row = next(x for x in ledger if x["arm"] == "B+")
    assert (row["class"], row["prediction_keys"], row["dosage_supported"]) == ("correct_copy", ["a", "b"], True)
    assert r["endpoints"][E]["arms"]["B+"]["precision"]["den"] == 1
    _, ledger = run(bundle([t], [call("a", "SMN1", v, dose=1, **on("1")), call("b", "SMN1", w, dose=1, **on("1"))]))
    assert next(x for x in ledger if x["arm"] == "B+")["dosage_supported"] is False


def test_two_phase_sets_do_not_say_whether_records_share_a_haplotype():
    """Haplotype 1 of one phase set may be either haplotype of the next, as in calls from long reads."""
    a, b = var("SMN1", 301, "C", "G"), var("SMN1", 302, "A", "T")
    mnv = truth("t", "SMN1", var("SMN1", 300, "TCAG", "TGTG"))
    ca, cb = call("a", "SMN1", a, **on("1")), dict(call("b", "SMN1", b, **on("1")), phase_set="p2")
    assert classes([mnv], [ca, cb]) == {"t": "correct_copy"}        # all of them together spell it
    more = [ca, cb, dict(call("c", "SMN1", var("SMN1", 305), **on("1")), phase_set="p3")]
    assert classes([mnv], more) == {"t": "missed.unphased", "a": "unverified_call", "c": "false_call"}
    # one change in two phase sets is one or two copies
    t = truth("t", "SMN1", a, dose=2)
    for other, dose in (("p1", True), ("p2", None)):
        two = [dict(ca, dose=1), dict(call("b", "SMN1", a, **on("2")), dose=1, phase_set=other)]
        _, ledger = run(bundle([t], two))
        row = next(x for x in ledger if x["arm"] == "B+")
        assert (row["class"], row["dosage_supported"]) == ("correct_copy", dose)
    haps = lambda *x: {"haps": set(x)}  # noqa: E731
    assert match.together([haps(("p", "1")), haps(("p", "2"))]) is False
    assert match.together([haps(("p", "1")), haps(("p", "2")), haps(("q", "1"))]) is False
    assert match.together([haps(("p", "1")), haps(("q", "2"))]) is None
    assert match.together([haps(("p", "1"), ("q", "1")), haps(("p", "2"))]) is None
    assert match.together([haps(("p", "1")), haps(("p", "1"), ("q", "2"))]) is True


def test_contradicting_edits_on_one_haplotype_get_no_credit():
    t = truth("t", "SMN1", var("SMN1", 200))
    other = call("b", "SMN1", var("SMN1", 199, SEQ1[199:202], SEQ1[199]), **on("1"))
    got = classes([t], [call("a", "SMN1", var("SMN1", 200), **on("1")), other])
    assert got == {"t": "missed.conflict", "a": "conflict_call"}
    # on different haplotypes there is no contradiction
    got = classes([t], [call("a", "SMN1", var("SMN1", 200), **on("1")), dict(other, haplotypes=["2"])])
    assert got == {"t": "correct_copy", "b": "false_call"}


def test_dense_cluster_is_flagged_not_guessed():
    n = match.MAX_ITEMS + 1
    ats = range(200, 200 + 3 * n, 3)
    mnv = SEQ1[200:200 + 3 * n]
    alt = "".join(OTHER[c] if i % 3 == 0 else c for i, c in enumerate(mnv))
    t = truth("t", "SMN1", var("SMN1", 200, mnv, alt))
    calls = [call(f"c{a}", "SMN1", var("SMN1", a), **on("1")) for a in ats]
    assert classes([t], calls) == {"t": "correct_copy"}      # all of them together, so nothing is guessed
    got = classes([t], calls + [call("more", "SMN1", var("SMN1", 201), **on("1"))])
    assert got["t"] == "missed.search_limit" and "false_call" not in got.values()


def test_brute_force_agrees_on_random_haplotypes():
    """Any two record sets match exactly when the haplotypes they spell are equal."""
    r = random.Random(3)
    seq = "GATTACACACACAGGGTTTACG"
    w = {"SMN1": match.Window(dict(copy_key="SMN1", contig="c", start=0, strand="+", sequence=seq, blocks=[[0, 0, len(seq)]]))}
    hits = 0
    for _ in range(4000):
        vs = []
        for _ in range(2):
            s = r.randrange(1, 18)
            ref = seq[s:s + r.randrange(1, 4)]
            alt = "".join(r.choice("ACGT") for _ in range(r.randrange(1, 4)))
            if r.random() < .6:
                alt = ref[0] if len(ref) > 1 else ref + seq[s + 1:s + 3]
            vs.append(dict(build="b", contig="c", start=s, end=s + len(ref), ref=ref, alt=alt, strand="+"))
        if any(v["ref"] == v["alt"] for v in vs):
            continue
        spelled = [seq[:v["start"]] + v["alt"] + seq[v["end"]:] for v in vs]
        out = match.match_window(w, [truth("t", "SMN1", vs[0])], [call("c", "SMN1", vs[1])], [])
        assert (out[0]["class"] == "correct_copy") == (spelled[0] == spelled[1])
        hits += spelled[0] == spelled[1]
    assert hits > 50


def test_reverse_strand_copy_is_compared_in_the_shared_frame():
    seq2 = match.revcomp(SEQ1)
    w = {"SMN1": match.Window(WINDOWS[0]),
         "SMN2": match.Window(dict(WINDOWS[1], sequence=seq2, strand="-"))}
    v = var("SMN1", 101, "CA", "C")   # delete one A; on the reverse copy, one T of the run at 491-497
    back = dict(v, start=1000 + 491, end=1000 + 492, ref="T", alt="")
    out = match.match_window(w, [truth("t", "SMN1", v)], [call("c", "SMN2", back)], [["c5", 1000, 1600], ["c5", 7000, 7600]])
    assert [r["class"] for r in out] == ["wrong_copy"]


# ---- copies ----

def test_plan_example_same_change_on_two_copies():
    """A says SMN2, B says SMN1, the truth is SMN1: both detect it, only B gets the copy."""
    r, _ = run(bundle([truth("t", "SMN1", var("SMN1", 200))],
                      [call("a", "SMN2", var("SMN2", 200), arm="A+"), call("b", "SMN1", var("SMN1", 200))]))
    out = r["endpoints"][E]
    assert [out["arms"][a]["detection"]["value"] for a in ("A+", "B+")] == [1, 1]
    assert [out["arms"][a]["copy_correct"]["value"] for a in ("A+", "B+")] == [0, 1]
    assert out["arms"]["A+"]["wrong_copy"]["value"] == 1 and out["contrast"]["effect"]["estimate"] == 1
    assert out["contrast"]["transitions"] == {"wrong_copy -> correct_copy": 1}
    assert out["additional_calls"]["B+_not_A+"]["correct"] == 1
    assert out["additional_calls"]["A+_not_B+"]["wrong_copy"] == 1


def test_a_claim_that_both_arms_make_is_not_an_extra_call():
    """The row it sits in differs: A+ only says SMN2, B+ says SMN1 as well."""
    ref = [truth("t1", "SMN1", var("SMN1", 200))]
    out = run(bundle(ref, [call("a", "SMN2", var("SMN2", 200), arm="A+"), call("b", "SMN1", var("SMN1", 200)),
                           call("c", "SMN2", var("SMN2", 200))]))[0]["endpoints"][E]["additional_calls"]
    assert (out["B+_not_A+"]["n"], out["B+_not_A+"]["correct"], out["A+_not_B+"]["n"]) == (1, 1, 0)
    out = run(bundle(ref, [call("a", "SMN1", var("SMN1", 320), arm="A+"), call("b", "SMN1", var("SMN1", 320)),
                           call("c", "SMN1", var("SMN1", 325))]))[0]["endpoints"][E]["additional_calls"]
    assert (out["B+_not_A+"]["n"], out["A+_not_B+"]["n"]) == (1, 0)   # B+ has a second wrong call beside the shared one


def test_neighbouring_wrong_calls_count_once_whatever_else_the_arm_got_right():
    """Both arms have two wrong calls 5 bases apart on SMN2. For A+ they are the right changes on a copy too many."""
    ref = [truth(f"t{p}", "SMN1", var("SMN1", p)) for p in (200, 205)]
    calls = [call(f"{g}{p}", g, var(g, p), arm="A+") for g in ("SMN1", "SMN2") for p in (200, 205)]
    calls += [call(f"b{p}", "SMN1", var("SMN1", p)) for p in (200, 205)] + [call(f"x{p}", "SMN2", var("SMN2", p)) for p in (320, 325)]
    out = run(bundle(ref, calls))[0]["endpoints"][E]
    assert [out["arms"][a]["false_calls"]["calls"] for a in ("A+", "B+")] == [1, 1]
    assert out["contrast"]["harms"]["false_calls"]["estimate"] == 0


def test_a_dose_does_not_depend_on_how_the_neighbour_is_spelled():
    ref = [truth("t1", "SMN1", var("SMN1", 296), dose=2), truth("t2", "SMN1", var("SMN1", 300, "TCAG", "TGTG"), dose=1)]
    calls = [call(f"{a}1", "SMN1", var("SMN1", 296), arm=a, dose=2) for a in ("A+", "B+")]
    calls += [call("a2", "SMN1", ref[1]["variant"], arm="A+", dose=1), call("b2", "SMN1", var("SMN1", 301, "C", "G"), dose=1),
              call("b3", "SMN1", var("SMN1", 302, "A", "T"), dose=1)]
    arms = run(bundle(ref, calls))[0]["endpoints"][E]["arms"]
    assert [(arms[a]["dose_exact"]["num"], arms[a]["dose_exact"]["den"]) for a in ("A+", "B+")] == [(2, 2), (2, 2)]


def test_calling_every_copy_earns_no_copy_credit():
    both = [call("a", "SMN1", var("SMN1", 200)), call("b", "SMN2", var("SMN2", 200))]
    one = [truth("t1", "SMN1", var("SMN1", 200))]
    assert classes(one, both) == {"t1": "over_placed", "b": "false_call"}
    arm = run(bundle(one, both))[0]["endpoints"][E]
    assert (arm["arms"]["B+"]["copy_correct"]["value"], arm["arms"]["B+"]["copy_correct_lenient"]["value"]) == (0, 1)
    assert (arm["contrast"]["effect"]["estimate"], arm["contrast"]["effect_lenient"]["estimate"]) == (0, 1)
    two = one + [truth("t2", "SMN2", var("SMN2", 200))]
    assert classes(two, both) == {"t1": "correct_copy", "t2": "correct_copy"}
    assert classes(two, both[:1]) == {"t1": "correct_copy", "t2": "missed.no_record"}
    assert classes(two, [call("a", None, var("SMN1", 200))]) == {"t1": "unassigned", "t2": "missed.no_record"}
    # where the reference cannot rule SMN2 out, the extra claim is unknown and costs nothing
    b = bundle(one, both)
    b["masks"][0]["intervals"] = [["c5", 7000, 7600]]
    _, ledger = run(b)
    assert {r["class"] for r in ledger if r["arm"] == "B+"} == {"correct_copy", "unverified_call"}


def test_one_row_that_was_read_on_both_copies_earns_no_copy_credit_either():
    flagged = [call("a", "SMN1", var("SMN1", 200), qc_flags=[match.ALSO])]
    one = [truth("t1", "SMN1", var("SMN1", 200))]
    assert classes(one, flagged) == {"t1": "over_placed"}
    assert classes(one, [call("a", "SMN1", var("SMN1", 200), qc_flags=["phase_not_established"])]) == {"t1": "correct_copy"}
    both = one + [truth("t2", "SMN2", var("SMN2", 200))]
    assert classes(both, flagged) == {"t1": "correct_copy", "t2": "missed.no_record"}
    b = bundle(one, flagged)
    b["masks"][0]["intervals"] = [["c5", START["SMN1"], START["SMN1"] + 600]]      # nothing is known about SMN2
    assert [r["class"] for r in run(b)[1] if r["arm"] == "B+"] == ["correct_copy"]


def test_change_at_a_paralog_difference_does_not_move_between_copies():
    t = truth("t", "SMN1", var("SMN1", PSV, "C", "T"))   # SMN2 already has T here
    assert classes([t], [call("c", "SMN2", var("SMN2", PSV, "T", "A"))]) == {"t": "missed.no_record", "c": "false_call"}


def test_copy_unresolved_in_the_reference_counts_for_detection_only():
    r, ledger = run(bundle([truth("t", None, var("SMN1", 200), resolution="partial")], [call("c", "SMN2", var("SMN2", 200))]))
    out = r["endpoints"][E]
    assert next(x["class"] for x in ledger if x["arm"] == "B+") == "detected"
    assert out["arms"]["B+"]["detection"]["value"] == 1
    assert out["arms"]["B+"]["copy_correct"] == {"num": 0, "den": 0, "value": None}
    assert out["contrast"]["effect"]["estimate"] is None and out["contrast"]["effect"]["note"] == "no eligible donor"


# ---- missing, masked and failed ----

def test_silence_has_five_meanings():
    v = var("SMN1", 200)
    t = [truth("t", "SMN1", v)]
    assert classes(t, []) == {"t": "missed.no_record"}
    assert classes(t, [call("c", "SMN1", v, value="absent")]) == {"t": "missed.absent"}
    assert classes(t, [quiet("c", v, "no_call")]) == {"t": "missed.no_call"}
    assert classes(t, [quiet("c", v, "unsupported")]) == {"t": "missed.unsupported"}
    assert classes(t, [], status={("s1", "B+"): "failed"}) == {"t": "missed.failed"}
    n = [truth("t", "SMN1", v, value="absent")]
    assert classes(n, []) == {"t": "negative_unanswered.no_record"}   # no record is no reference call
    assert classes(n, [call("c", "SMN1", v, value="absent")]) == {"t": "confirmed_negative"}


def test_false_calls_need_a_complete_reference():
    c = [call("c", "SMN1", var("SMN1", 200))]
    b = bundle([], c)
    assert score.score(b)[0]["endpoints"][E]["arms"]["B+"]["false_calls"]["calls"] == 1
    b["masks"][0]["intervals"] = [["c5", 7000, 7200]]
    r, _ = run(b)
    arm = r["endpoints"][E]["arms"]["B+"]
    assert arm["false_calls"]["calls"] == 0 and arm["precision"]["unresolved"] == 1
    assert (arm["precision"]["low"], arm["precision"]["high"], arm["precision"]["value"]) == (0, 1, None)


def test_event_missed_by_both_and_panel_absent_stays_in_the_denominator():
    r, _ = run(bundle([truth("t", "SMN1", var("SMN1", 200))], []))
    assert r["endpoints"][E]["contrast"]["paired"] == {"neither_correct": 1}
    assert r["endpoints"][E]["arms"]["A+"]["copy_correct"] == {"num": 0, "den": 1, "value": 0}


# ---- structural variants ----

def test_sv_tolerant_rule_is_one_to_one_and_exact_result_is_kept_beside_it():
    e = "smn.sv"
    t = truth("t", "SMN1", var("SMN1", 200, SEQ1[200:281], SEQ1[200]), e=e)
    near = [call(k, "SMN1", var("SMN1", a, SEQ1[a:a + 81], SEQ1[a]), e=e) for k, a in (("c1", 203), ("c2", 209))]
    r, ledger = run(bundle([t], near, e=e))
    got = {x["event_group"]: x for x in ledger if x["arm"] == "B+"}
    assert got["unit:t"]["class"] == "correct_copy" and got["unit:t"]["prediction_keys"] == ["c1"]
    assert got["call:c2"]["class"] == "false_call"   # the second permissive match is not a second recovery
    assert r["endpoints"][e]["exact_sequence_only"]["B+"]["value"] == 0
    r, ledger = run(bundle([t], [call("c", "SMN2", var("SMN2", 203, SEQ2[203:284], SEQ2[203]), e=e)], e=e))
    assert next(x["class"] for x in ledger if x["arm"] == "B+") == "wrong_copy"


def test_sv_kinds_do_not_cross():
    ref = SEQ1[200:280]
    inv = (200, ref, match.revcomp(ref))
    assert match.sv_kind(inv, 0.7) == "INV"
    assert match.sv_close(SEQ1, inv, inv, match.SV_RULE) == 0
    assert match.sv_close(SEQ1, (200, ref, ""), (200, "", ref), match.SV_RULE) is None
    assert match.sv_close(SEQ1, (200, SEQ1[200:300], ""), (200, SEQ1[200:260], ""), match.SV_RULE) is None   # 60 / 100
    with pytest.raises(ValueError, match="size does not fit"):
        score.score(bundle([truth("t", "SMN1", var("SMN1", 200, ref, ref[0]))], []))


def test_edit_distance_against_the_textbook_recursion():
    r = random.Random(5)
    for _ in range(300):
        a, b = ("".join(r.choice("ACGT") for _ in range(r.randrange(0, 14))) for _ in range(2))
        row = list(range(len(b) + 1))
        for i, x in enumerate(a, 1):
            prev, row[0] = row[0], i
            for j, y in enumerate(b, 1):
                prev, row[j] = row[j], min(row[j] + 1, row[j - 1] + 1, prev + (x != y))
        assert match.edit_distance(a, b) == row[-1]


# ---- values ----

def test_ambiguous_tandem_and_gray_zone_values():
    d = "cyp2d6.diplotype"
    t = [["*1"], ["*36", "*10"]]
    row = call("p", None, None, e=d, value=[["*36", "*10"], ["*1"]], resolution="resolved")
    assert score.value_state(d, t, row) == "exact"                                      # homologs may swap
    assert score.value_state(d, t, dict(row, value=[["*10", "*36"], ["*1"]])) == "incorrect"   # a tandem may not
    assert score.value_state(d, t, dict(row, value=None, alternatives=[t, [["*1"], ["*10"]]])) == "set_compatible"
    s = "smn.block_dosage"
    truth_, near = {"exon1_6": 3.05, "exon7_8": 2.9}, {"exon1_6": 2.9, "exon7_8": 3.1}
    assert score.value_state(s, truth_, dict(row, value=near)) == "measured"   # no gray zone set, no discrete claim
    assert score.value_state(s, truth_, dict(row, value=near), 0.3) == "exact"
    assert score.value_state(s, dict(truth_, exon1_6=3.4), dict(row, value=near), 0.3) == "reference_gray"
    assert score.value_state(s, dict(truth_, exon1_6=3.4), {"status": "failed"}, 0.3) == "reference_gray"
    assert score.value_state(s, truth_, dict(row, value=dict(near, exon1_6=3.45)), 0.3) == "gray"


def test_printed_arrangement_by_convention_is_not_exact():
    """Levels of diplotype agreement stay apart, and only a resolved row can be exact."""
    assert score.copies([["*5"], ["*1", "*1"]]) == score.copies([["*1"], ["*1"]])   # differ on exact, agree on copies
    e, t = "cyp2d6.diplotype", [["*1"], ["*2", "*2"]]
    ss = ["s1", "s2", "s3", "s4", "s5"]
    refs = [truth("u", None, None, s=s, e=e, value=t) for s in ss]
    kw = dict(e=e, resolution="resolved")
    preds = [call("p", None, None, s="s1", value=t, **kw), call("p", None, None, s="s2", value=t, e=e, resolution="partial"),
             call("p", None, None, s="s3", value=[["*2"], ["*1", "*2"]], **kw),
             call("p", None, None, s="s4", value=None, alternatives=[t, [["*1"], ["*4", "*4"]]], e=e, resolution="unresolved"),
             quiet("p", None, "failed", s="s5", e=e)]   # adapters may repeat a failed cell as a row
    b = bundle(refs, preds, specimens=ss, arms=("B+",), e=e, status={("s5", "B+"): "failed"})
    b["cannot_report"] = {e: {"B+": ["s3"]}}
    arm = run(b)[0]["endpoints"][e]["arms"]["B+"]
    assert arm["states"] == dict(exact=1, partial=1, incorrect=1, set_compatible=1, failed=1)
    assert [arm[k]["num"] for k in ("exact", "same_copies", "in_options")] == [1, 3, 3]
    assert {arm[k]["den"] for k in ("exact", "same_copies", "in_options")} == {5}
    assert arm["exact_where_reportable"] == dict(num=1, den=4, value=0.25)
    b["prediction"][-1]["status"] = "no_call"
    with pytest.raises(ValueError, match="is failed for s5 but its row is no_call"):
        score.score(b)


def test_dosage_table_needs_a_gray_zone_for_whole_counts():
    e, v = "smn.block_dosage", {"exon1_6": 3.05, "exon7_8": 2.9}
    refs = [truth("u", None, None, s=s, e=e, value=v) for s in ("s1", "s2")]
    preds = [call("p", None, None, s=s, arm=a, e=e, value=dict(v, exon1_6=2.9), resolution="resolved")
             for s, a in (("s1", "A+"), ("s1", "B+"), ("s2", "A+"))]
    kw = dict(specimens=["s1", "s2"], e=e, status={("s2", "B+"): "failed"})
    out = run(bundle(refs, preds, **kw))[0]["endpoints"][e]
    assert out["arms"]["B+"]["exact"]["value"] is None and "paired" not in out
    assert out["arms"]["B+"]["mean_abs_error"]["exon1_6"] == pytest.approx(0.15)
    out = run(bundle(refs, preds, max_distance={e: 0.3}, **kw))[0]["endpoints"][e]
    assert [out["arms"][a]["exact"]["value"] for a in ("A+", "B+")] == [1, 0.5]
    assert out["paired"]["A+_only"] == 1


# ---- statistics ----

def test_exact_bounds_match_the_plan():
    """The plan quotes the one-sided 95% bound for zero errors: 1 - 0.05^(1/n)."""
    for n, want in ((7, 0.348), (59, 0.05), (299, 0.01)):
        assert score.exact_bounds(0, n, 0.10)[1] == pytest.approx(1 - 0.05 ** (1 / n), abs=1e-9)
        assert score.exact_bounds(0, n, 0.10)[1] == pytest.approx(want, abs=5e-4)
    low, high = score.exact_bounds(5, 10)   # Clopper-Pearson 95%, tabulated 0.1871 to 0.8129
    assert (round(low, 4), round(high, 4)) == (0.1871, 0.8129)


def test_discordance():
    d = score.discordance(8, 1, 20)
    assert d["p_exact"] == pytest.approx(20 / 512)   # 2 * (1 + 9) / 2^9
    assert d["low"] < d["difference"] == 7 / 20 < d["high"]
    assert score.discordance(0, 0, 5)["p_exact"] == 1


def test_cluster_mean_resamples_families_and_refuses_thin_support():
    fam = {f"d{i}": f"f{i // 2}" for i in range(40)}
    vals = {d: float(int(d[1:]) // 2 % 2) for d in fam}   # relatives share their value
    out = score.cluster_mean(vals, fam, 1, 2000, 0.05, 10)
    alone = score.cluster_mean(vals, {d: d for d in vals}, 1, 2000, 0.05, 10)
    assert out["estimate"] == 0.5 and out["families"] == 20
    assert out["high"] - out["low"] > 1.2 * (alone["high"] - alone["low"])
    assert out == score.cluster_mean(dict(reversed(vals.items())), fam, 1, 2000, 0.05, 10)
    assert score.cluster_mean(vals, fam, 1, 100, 0.05, 21)["low"] is None
    assert score.cluster_mean({}, fam, 1, 100, 0.05, 1)["estimate"] is None


def test_identical_donors_do_not_give_a_zero_width_interval():
    fam = {str(i): str(i) for i in range(10)}
    out = score.cluster_mean(dict.fromkeys(fam, 0), fam, 1, 100, 0.05, 5, bound=1)
    assert out["high"] == pytest.approx(1 - 0.025 ** 0.1) and out["low"] == -out["high"]
    assert score.cluster_mean(dict.fromkeys(fam, 0), fam, 1, 100, 0.05, 5)["low"] is None


def _cohort(n, right_a, right_b):
    """n donors with two SMN1 events; each arm finds the first right_* donors' events."""
    ss = [f"s{i:02d}" for i in range(n)]
    refs = [truth(f"t{j}", "SMN1", var("SMN1", 200 + 40 * j), s=s) for s in ss for j in range(2)]
    preds = [call(f"c{j}", "SMN1", var("SMN1", 200 + 40 * j), s=s, arm=arm) for arm, k in (("A+", right_a), ("B+", right_b))
             for s in ss[:k] for j in range(2)]
    return refs, preds, ss


LIM = dict(minimum_families=10, minimum_informative_families=5, benefit_margin=0.1, wrong_copy_limit=0.2,
           false_calls_limit=1, lost_coverage_limit=0.05)


def test_decisions():
    refs, preds, ss = _cohort(40, 10, 34)

    def decide(limits, preds=preds, **kw):
        return run(bundle(refs, preds, specimens=ss, limits=limits, **kw))[0]["endpoints"][E]["contrast"]
    c = decide(LIM)
    assert c["effect"]["estimate"] == pytest.approx(24 / 40)
    assert c["gates"]["benefit"] == "pass" and c["gates"]["false_calls"] == "not_estimable"
    assert c["decision"] == "not estimable"   # no false call anywhere sets no upper limit on their number
    assert decide(dict(LIM, benefit_margin=None))["decision"] == "exploratory: a limit is not set"
    noisy = preds + [call("x", "SMN1", var("SMN1", 350), s=ss[0], arm="A+")]
    assert decide(LIM, noisy)["decision"] == "added value"
    assert decide(dict(LIM, minimum_informative_families=30), noisy)["decision"] == "inconclusive"
    bad = noisy + [call(f"y{i}", "SMN1", var("SMN1", 340 + 20 * i), s=s) for s in ss for i in range(3)]
    assert decide(LIM, bad)["decision"] == "harm above its limit"


def test_failed_run_costs_recovery_and_coverage():
    refs, preds, ss = _cohort(12, 12, 12)
    gone = {(ss[0], "B+"): "failed"}
    r, _ = run(bundle(refs, [p for p in preds if (p["specimen_key"], p["arm"]) not in gone], specimens=ss, status=gone))
    out = r["endpoints"][E]
    assert out["arms"]["B+"]["copy_correct"] == {"num": 22, "den": 24, "value": 22 / 24}
    assert out["contrast"]["harms"]["lost_coverage"]["estimate"] == pytest.approx(1 / 12)


# ---- inputs that must stop ----

def _break(change, why):
    refs, preds, ss = _cohort(3, 2, 3)
    b = bundle(refs, preds, specimens=ss)
    change(b)
    with pytest.raises(ValueError, match=why):
        score.score(b)


def test_broken_inputs_stop():
    _break(lambda b: b["cohort"].append(dict(b["cohort"][0], specimen_key="p", donor_key="p", partition="panel")), "crosses")
    _break(lambda b: b["execution"].pop(), "1 cells missing")
    _break(lambda b: b["prediction"].append(b["prediction"][0]), "duplicate key")
    _break(lambda b: b["cohort"].append(b["cohort"][0]), "listed twice")
    _break(lambda b: b["cohort"][1].update(donor_key=b["cohort"][0]["donor_key"]), "two scored specimens")
    _break(lambda b: b["reference"].append(dict(b["reference"][0], unit_key="again")), "repeats a change")
    _break(lambda b: b["prediction"][0]["variant"].update(ref=OTHER[b["prediction"][0]["variant"]["ref"]],
                                                          alt=""), "reference allele mismatch")
    _break(lambda b: b["prediction"][0].update(arm="C+"), "unplanned arm")
    _break(lambda b: b["protocol"]["limits"].pop("benefit_margin"), "limits must name")
    _break(lambda b: b["execution"][0].update(status="failed", reason_code="x"), "has predictions")


def test_input_order_does_not_matter():
    refs, preds, ss = _cohort(4, 2, 3)
    a, b = bundle(refs, preds, specimens=ss), bundle(refs[::-1], preds[::-1], specimens=ss)
    ra, rb = score.score(a)[0], score.score(b)[0]
    assert ra["endpoints"] == rb["endpoints"]


# ---- the checker itself ----

def test_checker_catches_tampering(tmp_path, capsys):
    refs, preds, ss = _cohort(4, 1, 3)
    b = bundle(refs, preds, specimens=ss)
    files = [str(tmp_path / n) for n in ("bundle.json", "report.json", "ledger.jsonl")]
    json.dump(b, open(files[0], "w"))
    score.main(files)
    assert check_results.main(files) == 0
    report, ledger = json.load(open(files[1])), [json.loads(line) for line in open(files[2])]
    assert "s00" not in json.dumps(report)   # the report names no specimen

    def problems(change):
        x = copy.deepcopy((b, report, ledger))
        change(*x)
        return " | ".join(check_results.check(*x))
    missed = next(i for i, r in enumerate(ledger) if r["class"] == "correct_copy")
    assert "spells it on the right copy" in problems(lambda b, r, l: l[missed].update({"class": "missed.no_record"}))
    assert "each reference unit once" in problems(lambda b, r, l: l.pop())
    assert "effect" in problems(lambda b, r, l: r["endpoints"][E]["contrast"]["effect"].update(estimate=0.9))
    assert "paired" in problems(lambda b, r, l: r["endpoints"][E]["contrast"]["paired"].update({"B+_only": 9}))
    assert "digest" in problems(lambda b, r, l: b["protocol"].update(seed=2))
    assert "does not fit claimed" in problems(lambda b, r, l: b["prediction"][0].update(copy_key="SMN2"))
    json.dump(dict(report, bundle_sha256="0"), open(files[1], "w"))
    assert check_results.main(files) == 1 and "digest" in capsys.readouterr().out


def test_checker_shares_no_code_with_the_scorer():
    src = open(check_results.__file__).read()
    assert "import match" not in src and "import score" not in src and "gene_benchmark import" not in src
