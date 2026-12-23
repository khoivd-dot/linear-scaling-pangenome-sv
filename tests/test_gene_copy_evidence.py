"""copy_evidence.py: unknown never reads as reference, and a copy is named only when linked sequence tells it apart."""
import dataclasses
import json
import os
import random
import sys

import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
import extract_locus  # noqa: E402
from gene_benchmark import copy_evidence as ce  # noqa: E402
from gene_benchmark import schema  # noqa: E402


def records(tmp_path, *recs, samples=("S",)):
    v = tmp_path / "x.vcf"
    v.write_text("\t".join("#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split() + list(samples)) + "\n" + "".join(
        f"c\t{p}\t.\t{r}\t{a}\t.\tPASS\t.\tGT:GQ\t{g}\n" for p, r, a, g in recs))
    return str(v), ce.read_records(str(v), "S", "c")


# ---- site states ----

def test_missing_unphased_masked_and_reference_are_four_states(tmp_path):
    _, r = records(tmp_path, (10, "C", "T", ".|0:50"), (20, "C", "T", "0/1:50"), (30, "C", "T", "0|0:50"), (40, "C", "T", "0|1:50"))
    state = lambda pos1, hap, **kw: ce.site_state(r, pos1 - 1, hap, **kw)[0]  # noqa: E731
    assert state(10, 0) == "missing" and state(10, 1) == "ref"
    assert state(20, 0) == state(20, 1) == "het_unphased"
    assert state(30, 0, min_ref_gq=30) == "ref" and state(30, 0, min_ref_gq=60) == "missing"
    assert state(30, 0, masked=[(29, 30)]) == "not_callable" and state(30, 0, masked=[(30, 31)]) == "ref"
    assert (state(40, 0), state(40, 1)) == ("ref", "alt")
    assert {state(p, h) for p in (10, 20, 30, 40, 50) for h in (0, 1)} <= set(schema.SITE_STATE)


def test_no_record_is_reference_only_where_the_haplotype_was_compared(tmp_path):
    path, r = records(tmp_path, (10, "C", "T", "0|0:50"))
    # the historical helper answers "ref" here, whatever is known; it is left as it is
    assert extract_locus.site_allele(path, 90, "S", 1) == "ref"
    assert ce.site_state(r, 89, 0) == ("missing", None, "no_record_and_coverage_unknown")
    assert ce.site_state(r, 89, 0, covered=[(0, 80)]) == ("not_callable", None, "haplotype_not_compared")
    assert ce.site_state(r, 89, 0, covered=[(0, 100)]) == ("ref", None, "compared_without_a_record")
    # path-walk writes 0 for a haplotype that never reached the site
    assert ce.site_state(r, 9, 0, covered=[(50, 100)])[0] == "not_callable"


def test_c840_history_is_unchanged_and_its_five_cells_stay_unknown(tmp_path):
    with open(os.path.join(ROOT, "docs/results/frontier_runs/frontier_e1b_rep2.json")) as fh:
        haps = json.load(fh)["loci"]["r5"]["c840"]
    cells = [h[g] for h in haps.values() for g in ("SMN1", "SMN2")]
    off = [c for c in cells if c["truth"] == "not callable"]
    assert (len(cells), len(off), [c["pathwalk"] for c in off]) == (12, 5, ["ref"] * 5)
    pos = extract_locus.C840["SMN2"][1]
    assert ce.site_state([], pos - 1, 0)[0] == "missing" and ce.site_state([], pos - 1, 0, covered=[])[0] == "not_callable"


def test_deleted_complex_and_conflicting_sites(tmp_path):
    _, r = records(tmp_path, (10, "CAG", "C", "1|0:9"), (20, "CAG", "CTTTT", "1|0:9"), (30, "CA", "CT", "1|0:9"),
                   (40, "C", "<DEL>", "1|0:9"), (50, "C", "T", "1|0:9"), (50, "C", "G", "1|0:9"), (60, "C", "*", "1|0:9"))
    got = {p: ce.site_state(r, p - 1, 0)[:2] for p in (10, 11, 12, 20, 21, 30, 31, 40, 50, 60)}
    assert got == {10: ("ref", "C"), 11: ("deleted", None), 12: ("deleted", None), 20: ("ref", "C"), 21: ("complex", None),
                   30: ("ref", "C"), 31: ("alt", "T"), 40: ("complex", None), 50: ("complex", None), 60: ("deleted", None)}


def test_unphased_homozygote_needs_no_phase_and_absent_sample_is_an_error(tmp_path):
    path, r = records(tmp_path, (10, "C", "T", "1/1:9"), (20, "C", "T", "1:9"))
    assert ce.site_state(r, 9, 0)[:2] == ce.site_state(r, 9, 1)[:2] == ("alt", "T")
    assert ce.site_state(r, 19, 1) == ("missing", None, "no_genotype_for_haplotype")
    with pytest.raises(ValueError):
        ce.read_records(path, "T")


# ---- copy assignment ----

K = 21
rnd = random.Random(5)
rs = lambda n: "".join(rnd.choice("ACGT") for _ in range(n))  # noqa: E731
LEFT, MID1, MID2, RIGHT = rs(200), rs(60), rs(60), rs(200)
other = lambda b: "ACGT"[("ACGT".index(b) + 1) % 4]  # noqa: E731


def change(s, *at):
    for i in at:
        s = s[:i] + other(s[i]) + s[i + 1:]
    return s


# two genes that differ at 60 and 440 only; the variant is at 260, further than k from both
GENE1 = LEFT + MID1 + "C" + MID2 + RIGHT
GENE2 = change(GENE1, 60, 440)
ONE, TWO = ce.Copy("SMN1.a", "SMN1", GENE1), ce.Copy("SMN2.a", "SMN2", GENE2)
EV = ce.Event(GENE1[230:260], "C", "T", GENE1[261:291])
carry = lambda s: s[:260] + "T" + s[261:]  # noqa: E731


def mols(seq, n=3, a=0, b=None, tag="m"):
    return [ce.Molecule(f"{tag}{i}", (seq[a:b],)) for i in range(n)]


RULE = ce.Rule(k=K, min_molecules=2, max_conflict=0.1, marker_share=0.9, min_ref_molecules=4, max_copy_gap=0.25, min_markers=20)


def assign(m, copies=(ONE, TWO), ev=EV, rule=RULE, **kw):
    return ce.assign_copy(ev, copies, m, rule, **kw)


def test_linked_molecules_name_the_gene_and_swapping_the_copies_swaps_the_answer():
    a = assign(mols(carry(GENE1)))
    assert (a.detected, a.paralogs, a.reason, a.votes) == (True, ("SMN1",), "gene_resolved", {"SMN1": 3})
    assert assign(mols(carry(GENE2))).paralogs == ("SMN2",)
    swapped = (dataclasses.replace(ONE, seq=GENE2), dataclasses.replace(TWO, seq=GENE1))
    assert assign(mols(carry(GENE1)), swapped).paralogs == ("SMN2",)
    assert assign(mols(carry(GENE1)), (TWO, ONE)) == a or assign(mols(carry(GENE1)), (TWO, ONE)).paralogs == ("SMN1",)
    rc = [ce.Molecule(m.id, tuple(s.translate(ce.COMP)[::-1] for s in m.seqs)) for m in mols(carry(GENE1))]
    assert assign(rc) == a


def test_short_molecules_detect_the_variant_but_cannot_place_it():
    m = mols(carry(GENE1), a=200, b=320)
    a = assign(m)
    assert (a.detected, a.paralogs, a.reason) == (True, (), "copies_indistinguishable")
    assert a.alternatives == ("SMN1.a", "SMN2.a") and a.molecules["uninformative"] == 3
    # the same reads could come from either gene, so both hypotheses must give the same answer
    assert a == assign(mols(carry(GENE2), a=200, b=320))
    # a mate that reaches the difference places the pair
    pairs = [ce.Molecule(x.id, x.seqs + (GENE1[40:90],)) for x in m]
    assert assign(pairs).paralogs == ("SMN1",)


def test_identical_copies_are_never_told_apart():
    twin = ce.Copy("SMN1.b", "SMN1", GENE1)
    assert ce.Markers((ONE, twin, TWO), K).indistinguishable() == [("SMN1.a", "SMN1.b")]
    a = assign(mols(carry(GENE1), 9), (ONE, twin, TWO))
    assert (a.paralogs, a.copy_key, a.reason) == (("SMN1",), None, "gene_resolved")
    assert a.alternatives == ("SMN1.a", "SMN1.b")
    b = assign(mols(carry(GENE1), 9), (ONE, dataclasses.replace(TWO, seq=GENE1)))
    assert (b.detected, b.paralogs, b.reason) == (True, (), "copies_indistinguishable")
    # one private base makes the physical copy resolvable
    own = ce.Copy("SMN1.b", "SMN1", change(GENE1, 120))
    c = assign(mols(carry(own.seq), 3), (ONE, own, TWO))
    assert (c.paralogs, c.copy_key, c.reason) == (("SMN1",), "SMN1.b", "copy_resolved")


def test_sequence_shared_with_the_background_is_not_a_marker():
    a = assign(mols(carry(GENE1)), background=(GENE1[30:100], GENE2[30:100], GENE1[410:470], GENE2[410:470]))
    assert a.reason == "copies_indistinguishable"


def test_converted_marker_conflicts_unless_declared_convertible():
    # an SMN1 copy whose base at 440 was converted to the SMN2 state, as at c.840
    conv = GENE1[:430] + GENE2[430:460] + GENE1[460:]
    a = assign(mols(carry(conv)))
    assert (a.detected, a.paralogs, a.reason) == (True, (), "conflicting_molecules")
    assert a.molecules["conflicting"] == 3
    b = assign(mols(carry(conv)), convertible=(GENE1[415:466], GENE2[415:466]))
    assert b.paralogs == ("SMN1",)
    # with the convertible marker as the only difference there is nothing left to place the variant
    only = dataclasses.replace(TWO, seq=change(GENE1, 440))
    assert assign(mols(carry(conv)), (ONE, only), convertible=(GENE1[415:466], only.seq[415:466])).paralogs == ()


def test_variant_on_both_genes_and_mixed_minorities():
    both = mols(carry(GENE1), 3) + mols(carry(GENE2), 3, tag="n")
    a = assign(both)
    assert a.paralogs == ("SMN1", "SMN2") and a.reason == "variant_on_several_genes"
    stray = mols(carry(GENE1), 3) + mols(carry(GENE2), 1, tag="n")
    assert assign(stray).reason == "conflicting_molecules" and assign(stray, rule=dataclasses.replace(RULE, max_conflict=0.3)).paralogs == ("SMN1",)


def test_one_molecule_counts_once_and_absence_is_not_claimed():
    m = mols(carry(GENE1), 1)
    assert assign(m * 5).reason == "too_few_molecules_with_variant" and not assign(m * 5).detected
    a = assign(mols(GENE1, 9))
    assert (a.detected, a.reason) == (False, "variant_not_observed")
    with pytest.raises(ValueError):
        assign(m + [dataclasses.replace(m[0], evidence_group="other")])


def test_variant_that_is_the_other_genes_normal_sequence():
    # the "variant" on SMN1 is the base SMN2 always has, so an SMN2 molecule carries it without any variant
    two = dataclasses.replace(TWO, seq=carry(GENE2))
    both = dict(copies=(ONE, two), native=("SMN2",))
    assert assign(mols(carry(GENE1)), **both).paralogs == ("SMN1",)
    a = assign(mols(two.seq), **both)
    assert (a.detected, a.reason, a.molecules["on_native_gene"]) == (False, "variant_matches_other_gene", 3)
    # molecules that cannot be placed may be SMN2's, so they are no evidence either
    assert not assign(mols(carry(GENE1), 9, a=200, b=320), **both).detected


def test_haplotypes_with_new_marker_combinations_still_name_the_gene():
    # two SMN1 copies with one private base each; the sample's copy has both, which no hypothesis has
    p, q = (dataclasses.replace(ONE, key=f"SMN1.{i}", seq=change(GENE1, at)) for i, at in (("p", 120), ("q", 380)))
    a = assign(mols(carry(change(GENE1, 120, 380))), (p, q, TWO))
    assert (a.paralogs, a.copy_key, a.reason) == (("SMN1",), None, "gene_resolved")


def test_a_hypothesis_with_one_gene_is_refused():
    with pytest.raises(ValueError, match="two competing genes"):
        assign(mols(carry(GENE1)), (ONE,))


@pytest.mark.parametrize("bad", [dict(k=3), dict(k=500), dict(min_molecules=0), dict(max_conflict=0.5), dict(max_copy_gap=0.5),
                                 dict(marker_share=1.5)])
def test_rule_rejects_values_that_would_force_an_answer(bad):
    with pytest.raises(ValueError):
        dataclasses.replace(RULE, **bad)


@pytest.mark.parametrize("ref,alt", [("C", ""), ("", "GATTACA"), ("C", "CTTAGG")])
def test_indels_and_repeats(ref, alt):
    ev = ce.Event(GENE1[230:260], ref, alt, GENE1[260 + len(ref):291])
    hap = GENE1[:260] + alt + GENE1[260 + len(ref):]
    assert assign(mols(hap), ev=ev).paralogs == ("SMN1",)
    assert not assign(mols(GENE1), ev=ev).detected


def test_flanks_that_differ_near_the_variant_need_one_event_each():
    two = dataclasses.replace(TWO, seq=change(GENE2, 255, 265))
    m = mols(carry(two.seq))
    assert not assign(m, (ONE, two)).detected
    evs = (EV, ce.Event(two.seq[230:260], "C", "T", two.seq[261:291]))
    assert assign(m, (ONE, two), evs).paralogs == ("SMN2",)
