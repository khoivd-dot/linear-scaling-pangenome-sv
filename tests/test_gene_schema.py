"""Gene benchmark shared contracts: every rule that keeps an unknown from looking like a result. Synthetic rows only."""
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier"))
from gene_benchmark import schema as s  # noqa: E402

SNV = dict(build="synthetic", contig="c", start=10, end=11, ref="C", alt="T", strand="+")


def pred(**kw):
    r = dict(schema_version="1", run_id="r", specimen_key="s1", locus="SMN", endpoint="smn.small_variant", arm="B+",
             replicate=0, prediction_key="p1", status="called", value="present", alternatives=None, variant=SNV,
             dose=None, copy_key="SMN1", copy_level="paralog", resolution="resolved", phase_set=None, haplotypes=None,
             confidence=0.9, scope="in_panel", reason_code=None, qc_flags=None, native_digest=None)
    return dict(r, **kw)


def ref(**kw):
    r = dict(schema_version="1", run_id="r", specimen_key="s1", locus="SMN", endpoint="smn.small_variant", unit_key="u1",
             callable_mask_id="m1", evidence="synthetic", evidence_group="g1", dependence=None, resolution="resolved",
             value="present", variant=SNV, dose=None, copy_key="SMN1", copy_level="paralog", phase_set=None,
             haplotypes=None, version="1", uncertainty=None, **{"class": "positive"})
    return dict(r, **kw)


def bad(table, row, match):
    with pytest.raises(s.SchemaError, match=match):
        s.validate(table, row)


def test_valid_rows_and_table_shape():
    s.validate("prediction", pred())
    s.validate("reference", ref())
    for t, (keys, rest) in s.TABLES.items():
        assert not set(keys) & set(rest)
        assert s.NULLABLE[t] <= set(rest) and set(s._ENUMS[t]) <= set(keys) | set(rest)
    slugs = [a[0] for a in s.ARMS.values()]
    assert len(set(slugs)) == len(slugs) and all(x.replace("_", "").isalnum() for x in slugs)
    assert set(s.PRIMARY_CONTRAST) <= set(s.ARMS) and s.PRIMARY_ENDPOINT in s.ENDPOINTS


def test_missing_field_differs_from_unknown_value():
    r = pred(); del r["confidence"]
    bad("prediction", r, "missing")
    s.validate("prediction", pred(confidence=None))
    bad("prediction", pred(extra=1), "unexpected")


def test_no_call_is_never_a_value():
    nc = dict(status="no_call", value=None, variant=None, copy_key=None, copy_level="none", resolution="unresolved",
              reason_code="ambiguous_copy")
    s.validate("prediction", pred(**nc))
    bad("prediction", pred(**dict(nc, reason_code=None)), "reason_code")
    bad("prediction", pred(**dict(nc, value="absent")), "cannot carry a value")
    bad("prediction", pred(status="ref"), "not in")


def test_unassigned_copy_is_explicit():
    s.validate("prediction", pred(copy_key=None, copy_level="none", resolution="partial"))
    bad("prediction", pred(copy_key=None), "disagree")
    bad("prediction", pred(copy_key="CYP2D6"), "copy_key")
    bad("prediction", pred(endpoint="cyp2d6.sv"), "does not belong")


def test_reference_negative_needs_callability():
    s.validate("reference", ref(value="absent", **{"class": "negative"}))
    bad("reference", ref(value="absent", callable_mask_id=None, **{"class": "negative"}), "callable mask")
    bad("reference", ref(value="absent"), "class and value")
    s.validate("reference", ref(value=None, resolution="unresolved", copy_key=None, copy_level="none", **{"class": "unknown"}))
    bad("reference", ref(value=None, resolution="unresolved", copy_key=None, copy_level="none"), "class 'unknown'")


def test_counts_and_dosage():
    ok = {"SMN1_full": 1, "SMN2_full": 3, "SMN_partial": 0}
    s.check_value("smn.gene_cn", ok)
    assert s.canonical("smn.gene_cn", ok) != s.canonical("smn.gene_cn", dict(ok, SMN1_full=3, SMN2_full=1))
    for v in ({"SMN1_full": 4}, dict(ok, SMN_partial=-1), dict(ok, SMN1_full=1.0), dict(ok, SMN1_full=True)):
        with pytest.raises(s.SchemaError):
            s.check_value("smn.gene_cn", v)
    with pytest.raises(s.SchemaError):
        s.check_value("smn.gene_cn", dict(ok, SMN_partial=None))
    s.check_value("smn.gene_cn", dict(ok, SMN_partial=None), "partial")
    s.check_value("smn.block_dosage", {"exon1_6": 3.94, "exon7_8": 3.1})
    with pytest.raises(s.SchemaError):
        s.check_value("smn.block_dosage", {"exon1_6": float("nan"), "exon7_8": 3.1})


def test_homologs_swap_but_tandems_do_not():
    c = lambda v: s.canonical("cyp2d6.diplotype", s.check_value("cyp2d6.diplotype", v))  # noqa: E731
    assert c([["X", "Y"], ["Z"]]) == c([["Z"], ["X", "Y"]])
    assert c([["X", "Y"], ["Z"]]) != c([["Y", "X"], ["Z"]])
    assert c([["K", "K"], ["M"]]) != c([["K"], ["M", "M"]])
    with pytest.raises(s.SchemaError):
        s.check_value("cyp2d6.diplotype", [["X"], []])
    one, two = [["SMN1"], ["SMN1"]], [["SMN1", "SMN1"], []]
    assert s.canonical("smn.phase", s.check_value("smn.phase", one)) != s.canonical("smn.phase", s.check_value("smn.phase", two))


def test_alternatives_stay_visible():
    alts = [[["X"], ["Y"]], [["X", "Y"], ["Z"]]]
    d = dict(locus="CYP2D6", endpoint="cyp2d6.diplotype", arm="S:cyrius", value=None, alternatives=alts, variant=None,
             copy_key=None, copy_level="none", resolution="unresolved")
    s.validate("prediction", pred(**d))
    bad("prediction", pred(**dict(d, resolution="resolved")), "alternatives")
    bad("prediction", pred(**dict(d, alternatives=None)), "called without")


def test_variant_coordinates():
    s.check_variant(dict(SNV, start=10, end=10, ref="", alt="AC"))   # insertion
    for v in (dict(SNV, start=11), dict(SNV, end=12), dict(SNV, alt="C"), dict(SNV, alt="<DEL>"), dict(SNV, strand=".")):
        with pytest.raises(s.SchemaError):
            s.check_variant(v)


def test_duplicates_and_versions_are_refused():
    s.validate_table("prediction", [pred(), pred(prediction_key="p2")])
    with pytest.raises(s.SchemaError, match="duplicate"):
        s.validate_table("prediction", [pred(), pred(confidence=0.1)])
    bad("prediction", pred(schema_version="0"), "schema_version")


def test_dose_phase_and_qc_fields():
    s.validate("prediction", pred(dose=2, phase_set="ps1", haplotypes=["*"], qc_flags=["low_depth"]))
    for kw in (dict(dose=0), dict(dose=1.0), dict(haplotypes=["1"]), dict(phase_set="p", haplotypes=[]), dict(qc_flags="x")):
        with pytest.raises(s.SchemaError):
            s.validate("prediction", pred(**kw))
    bad("reference", ref(dose=0), "dose")


def test_execution_and_eligibility_are_per_endpoint():
    e = dict(schema_version="1", run_id="r", specimen_key="s1", locus="SMN", endpoint="smn.sv", arm="A+", replicate=0,
             status="called", reason_code=None)
    s.validate_table("execution", [e, dict(e, endpoint="smn.gene_cn")])
    bad("execution", dict(e, status="failed"), "reason_code")
    bad("execution", dict(e, locus="CYP2D6"), "does not belong")
    el = dict(schema_version="1", run_id="r", specimen_key="s1", locus="SMN", endpoint="smn.sv", partition=None,
              panel_id=None, build_digest=None, assay=None, coverage_policy=None, eligibility="candidate", loss=None,
              exclusion_reason=None, permission_id=None)
    s.validate_table("eligibility", [el, dict(el, endpoint="smn.block_dosage", partition="quarantine")])
