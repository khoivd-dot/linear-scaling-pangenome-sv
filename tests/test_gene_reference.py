"""Gene benchmark B02: copy naming, evidence grades, callable masks and reviewer votes. Invented records only."""
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier"))
from gene_benchmark import reference as r, schema  # noqa: E402


def copy(left="SMN1", right="SMN1", marker="SMN1", strand="+"):
    return dict(left=left, right=right, marker=marker, strand=strand)


SMN2 = copy("SMN2", "SMN2", "SMN2")


def names(*copies, anchored=True):
    return r.name_smn_copies({"anchored": anchored, "copies": list(copies)})


def test_two_copies_in_reference_order_are_named_by_place_even_after_conversion():
    assert names(SMN2, copy()) == [("SMN2", "place", []), ("SMN1", "place", [])]
    converted = copy(right="SMN2", marker="SMN2")
    assert names(SMN2, converted)[1] == ("SMN1", "place", ["right_of_other_gene", "marker_of_other_gene"])
    # SMN1 lost and SMN2 doubled looks the same from the order alone
    assert names(SMN2, SMN2) == [("SMN2", "place", []), (None, "place_and_flanks_disagree", [])]
    assert names(SMN2, copy(None, None, "SMN2"))[1] == ("SMN1", "place", ["marker_of_other_gene"])


def test_other_arrangements_need_both_flanks():
    assert names(copy()) == [("SMN1", "both_flanks", [])]
    assert names(copy(marker="SMN2")) == [("SMN1", "both_flanks", ["marker_of_other_gene"])]
    assert [n[:2] for n in names(SMN2, copy(right="SMN2"), copy(right=None))] == [
        ("SMN2", "both_flanks"), (None, "flanks_disagree"), (None, "flank_unknown")]
    assert [n[0] for n in names(SMN2, copy(strand="-", right="SMN2"))] == ["SMN2", None]
    assert names(copy(None, None, "SMN1"))[0][:2] == (None, "flank_unknown")   # a marker alone names nothing


def test_unanchored_contig_names_nothing():
    assert {n[:2] for n in names(SMN2, copy(), anchored=False)} == {(None, "contig_not_anchored")}
    with pytest.raises(ValueError):
        names(copy(left="NAIP"))


def test_cyp2d6_copies_need_a_spanning_molecule_and_both_ends():
    assert r.name_cyp2d6_copy("CYP2D6", "CYP2D6", True) == ("CYP2D6", "both_ends")
    assert r.name_cyp2d6_copy("CYP2D7", "CYP2D6", True)[0] == "CYP2D7::CYP2D6"
    assert r.name_cyp2d6_copy("CYP2D6", "CYP2D6", False) == (None, "copy_not_spanned")
    assert r.name_cyp2d6_copy("CYP2D6", None, True) == (None, "end_undecided")
    with pytest.raises(ValueError):
        r.name_cyp2d6_copy("CYP2D8P", "CYP2D8P", True)


def test_evidence_is_independent_only_when_every_link_was_checked():
    f = dict(synthetic=False, donor_or_relative_in_panel=False, uses_tested_reads=False, uses_tested_method=False,
             measures="phased_sequence")
    assert r.grade(f) == "independent_phased" and r.grade(dict(f, measures="dosage")) == "independent_dosage"
    assert r.grade(dict(f, donor_or_relative_in_panel=True)) == "source_assembly"
    assert r.grade(dict(f, uses_tested_reads=True)) == r.grade(dict(f, uses_tested_method=True)) == "shared_molecules"
    assert r.grade(dict(f, synthetic=True)) == "synthetic"
    assert {r.grade(dict(f, **{k: True})) for k in r.FACTS[:4]} <= set(schema.EVIDENCE)
    with pytest.raises(ValueError, match="not checked"):
        r.grade(dict(f, uses_tested_method=None))


W = {"SMN1": [100, 200], "SMN2": [500, 600]}


def test_one_unread_copy_closes_the_interval_for_its_gene():
    copies = [dict(gene="SMN1", callable=[[100, 200]]), dict(gene="SMN1", callable=[[100, 140], [160, 200]]),
              dict(gene="SMN2", callable=[[490, 700]])]
    mask, why = r.callable_mask(W, [[110, 120], [590, 650]], copies, 3)
    assert why == "complete" and mask == {"SMN1": [[100, 110], [120, 140], [160, 200]], "SMN2": [[500, 590]]}
    assert r.callable_mask(W, [], copies[2:], 1)[0]["SMN1"] == [[100, 200]]   # no SMN1 copy, so nothing lies on it


def test_unknown_missing_or_unnamed_copies_close_everything():
    copies = [dict(gene="SMN1", callable=[[100, 200]]), dict(gene=None, callable=[[500, 600]])]
    for total, why in ((None, "copy_number_not_checked"), (3, "copy_number_disagrees"), (2, "copy_without_a_gene")):
        assert r.callable_mask(W, [], copies, total) == ({"SMN1": [], "SMN2": []}, why)


def vote(who, presence="present", copy_key=None, adequate=True):
    return dict(reviewer=who, presence=presence, copy_key=copy_key, adequate=adequate)


def outcome(*votes):
    s = r.settle(list(votes))
    return s["value"], s["copy_key"], s["resolution"], s["reason"]


def test_two_reviewers_settle_only_when_they_agree():
    assert outcome(vote(1, copy_key="SMN1"), vote(2, copy_key="SMN1")) == ("present", "SMN1", "resolved", "agreed")
    assert outcome(vote(1), vote(2)) == ("present", None, "partial", "copy_not_settled")
    assert outcome(vote(1, "absent"), vote(2, "absent")) == ("absent", None, "resolved", "agreed")
    needed = (None, None, "unresolved", "third_reviewer_needed")
    assert outcome(vote(1, copy_key="SMN1"), vote(2, copy_key="SMN2")) == needed
    assert outcome(vote(1, "absent"), vote(2, "absent", adequate=False)) == needed


def test_third_reviewer_can_settle_or_leave_it_open():
    a, b = vote(1, copy_key="SMN1"), vote(2, copy_key="SMN2")
    assert outcome(a, b, vote(3, copy_key="SMN2")) == ("present", "SMN2", "resolved", "agreed")
    assert outcome(a, b, vote(3, "absent")) == ("present", None, "partial", "copy_not_settled")
    assert outcome(a, vote(2, "absent"), vote(3, "cannot_tell")) == (None, None, "unresolved", "reviewers_differ")
    assert outcome(a, vote(2, "cannot_tell"), vote(3, copy_key="SMN1", adequate=False))[3] == "evidence_inadequate"
    with pytest.raises(ValueError):
        r.settle([a, dict(b, reviewer=1)])
    with pytest.raises(ValueError):
        r.settle([a, vote(2, "absent", "SMN1")])


def row(**kw):
    x = dict(schema_version="1", run_id="t", specimen_key="s", locus="SMN", endpoint="smn.small_variant", unit_key="u",
             callable_mask_id="m", evidence="independent_phased", evidence_group="g", dependence=None,
             resolution="resolved", value="absent", dose=None, copy_key=None, copy_level="none", phase_set=None,
             haplotypes=None, version="1", uncertainty=None,
             variant=dict(build="synthetic", contig="c", start=10, end=11, ref="C", alt="T", strand="+"))
    x["class"] = "negative"
    return dict(x, **kw)


def test_reference_rows_cannot_outrun_their_evidence():
    masks = [dict(specimen_key="s", endpoint="smn.small_variant", callable_mask_id="m", intervals=[["c", 0, 20]])]
    assert r.check_reference([row()], masks)
    with pytest.raises(ValueError, match="outside its callable mask"):
        r.check_reference([row()], [dict(masks[0], intervals=[["c", 0, 10]])])
    with pytest.raises(ValueError, match="outside its callable mask"):
        r.check_reference([row(callable_mask_id="other")], masks)
    with pytest.raises(ValueError, match="dosage assay cannot support"):
        r.check_reference([row(evidence="independent_dosage")], masks)


def test_gene_counts_say_how_smn1_was_counted():
    count = row(endpoint="smn.gene_cn", variant=None, callable_mask_id=None, evidence="independent_dosage",
                value={"SMN1_full": 2, "SMN2_full": 1, "SMN_partial": 0}, uncertainty="counted_by_marker")
    count["class"] = "positive"
    assert r.check_reference([count], [])
    with pytest.raises(ValueError, match="how SMN1 was counted"):
        r.check_reference([dict(count, uncertainty=None)], [])
