"""Opt-in audits of heldout.py and pathwalk_call.py: every lost call has a disposition, and the default output stays put."""
import collections
import hashlib
import itertools
import json
import os
import random
import sys

import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
import heldout  # noqa: E402
import pathwalk_call  # noqa: E402

REF = "ACGTACGTAC" * 20
BIG = REF * 15   # 3 kb, so that random calls form many bubbles


def panel(tmp_path, recs, samples=("S1", "S2"), audit=True, segdups=None, ref=REF, max_missing="1"):
    """Run the command line on (pos1, ref, alt, genotypes) records; returns (VCF, TSV, audit or None)."""
    pysam = pytest.importorskip("pysam")
    fa = tmp_path / "ref.fa"; fa.write_text(f">chr1\n{ref}\n"); pysam.faidx(str(fa))
    v = tmp_path / "in.vcf"
    v.write_text("##fileformat=VCFv4.2\n" + "\t".join("#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split() + list(samples))
                 + "\n" + "".join(f"chr1\t{p}\t.\t{r}\t{a}\t60\tPASS\t.\tGT\t" + "\t".join(g) + "\n" for p, r, a, g in recs))
    out = [str(tmp_path / x) for x in ("b.vcf", "b.tsv", "b.json", "audit.json")]
    args = ["bubbles", str(v), str(fa), *out[:2], "--json", out[2], "--max-missing", max_missing]
    if audit:
        args += ["--audit", out[3]]
    if segdups:
        bed = tmp_path / "sd.bed"; bed.write_text("".join(f"chr1\t{a}\t{b}\n" for a, b in segdups))
        args += ["--segdups", str(bed)]
    heldout.main(args)
    return open(out[0]).read(), open(out[1]).read(), json.load(open(out[3])) if audit else None


def some(counts):
    """Audits write their zeros; compare the rest."""
    return {k: v for k, v in counts.items() if v}


def random_records(seed, n=60):
    rnd = random.Random(seed)
    out = []
    for _ in range(n):
        p = 100 * rnd.randrange(1, 28) + rnd.randrange(12)
        r = BIG[p - 1:p - 1 + rnd.choice((1, 1, 2, 4))]
        alts = {a for a in (r[0] + "".join(rnd.choice("ACGT") for _ in range(rnd.randrange(4))) for _ in range(2)) if a != r}
        gt = ["|".join(rnd.choice("." if rnd.random() < 0.05 else ["0"] + [str(i + 1) for i in range(len(alts))]) for _ in range(2)) for _ in range(3)]
        if alts:
            out.append((p, r, ",".join(sorted(alts)), gt))
    return sorted(out, key=lambda x: x[0])


# sha256 of the panel VCF + TSV + stats JSON that heldout.py at 5bf1175 writes for random_records(0..5)
PINNED = "40b392c6a7e050d3947c171205718db583718f9fa03483da6583be7006c17339"


def test_audit_changes_no_output_and_the_default_matches_the_pinned_commit(tmp_path):
    h = hashlib.sha256()
    skipped = 0
    for seed in range(6):
        recs = random_records(seed)
        plain = panel(tmp_path, recs, "XYZ", audit=False, ref=BIG, max_missing="0.4")[:2]
        stats = (tmp_path / "b.json").read_text()
        a = panel(tmp_path, recs, "XYZ", ref=BIG, max_missing="0.4")
        assert a[:2] == plain and (tmp_path / "b.json").read_text() == stats
        disp = a[2]["panel"]["dispositions"]
        assert disp["skipped_overlap"] == json.loads(stats).get("conflicts_skipped", 0)
        assert sum(disp.values()) == a[2]["panel"]["carrier_applications"]
        skipped += disp["skipped_overlap"]
        h.update((plain[0] + plain[1] + stats).encode())
    assert skipped > 20   # the fixture does exercise conflicts
    assert h.hexdigest() == PINNED


@pytest.mark.parametrize("second,kind", [
    ((12, "CGT", "C"), "shared_padding_only"),   # SNV at the deletion's padding base: the edits do not overlap
    ((12, "C", "G"), "same_interval"),           # two different substitutions of one base
    ((12, "C", "T"), "identical_duplicate"),
])
def test_same_haplotype_conflicts_by_kind(tmp_path, second, kind):
    _, _, a = panel(tmp_path, [(12, "C", "T", ("1|0", "0|0")), (*second, ("1|0", "0|0"))])
    assert some(a["panel"]["skipped_by_kind"]) == {kind: 1}
    d = a["panel"]["denominators"]
    assert (d["haplotypes_with_skips"], d["bubbles_with_skips"], d["haplotype_bubbles_with_calls"]) == (1, 1, 1)
    # the same two calls on different haplotypes never suppress each other
    _, _, b = panel(tmp_path, [(12, "C", "T", ("1|0", "0|0")), (*second, ("0|1", "0|0"))])
    assert some(b["panel"]["skipped_by_kind"]) == {} and some(b["panel"]["dispositions"]) == {"in_alt_allele": 2}


def test_nested_and_partial_overlaps(tmp_path):
    g = ("1|0", "0|0")
    _, _, a = panel(tmp_path, [(12, "CGTAC", "C", g), (14, "T", "G", g)])
    assert some(a["panel"]["skipped_by_kind"]) == {"nested": 1}
    _, _, a = panel(tmp_path, [(12, "CGTAC", "C", g), (15, "ACGT", "A", g)])
    assert some(a["panel"]["skipped_by_kind"]) == {"partial_overlap": 1}


def test_missing_masks_drops_and_reference_defaults_are_separate(tmp_path):
    recs = [(12, "C", "T", ("1|0", "1|0")), (14, "T", "G", (".|0", "0/1")),   # one bubble; S1 hap 1 masked
            (100, "C", "*", ("1|0", "0|0")), (110, "C", "<DEL>", ("0|0", "0|1"))]
    _, _, a = panel(tmp_path, recs)
    assert some(a["panel"]["dispositions"]) == {"in_alt_allele": 2, "haplotype_masked_missing": 1}
    i = a["input"]
    assert (i["missing_genotype"], i["unphased_het_samples_read_as_phased"]) == (1, 1)
    assert (i["read_as_reference_spanning_deletion"], i["read_as_reference_symbolic_alt"]) == (1, 1)
    _, _, a = panel(tmp_path, recs, max_missing="0.2")   # 1 of 4 haplotypes missing drops the bubble
    assert some(a["panel"]["dispositions"]) == {"bubble_dropped_missing": 3}


def test_calls_that_compose_to_reference_and_alleles_with_two_encodings(tmp_path):
    ref = "ACGTTGCATCAGGATCCATG" * 5
    # hap 1: insert a T after base 4, delete it again one base on; hap 2 carries nothing
    _, _, a = panel(tmp_path, [(4, "T", "TT", ("1|0",)), (5, "TG", "G", ("1|0",))], ("S1",), ref=ref)
    assert some(a["panel"]["dispositions"]) == {"composes_to_reference": 2} and a["panel"]["denominators"]["bubbles_without_alt"] == 1
    # CG>TA as one record on one haplotype and as two SNVs on the other: one ALT, two encodings
    _, _, a = panel(tmp_path, [(2, "CG", "TA", ("1|0",)), (2, "C", "T", ("0|1",)), (3, "G", "A", ("0|1",))], ("S1",), ref=ref)
    assert a["panel"]["alt_alleles_with_several_encodings"] == 1


def test_duplication_zones_use_the_changed_bases(tmp_path):
    g = ("1|0", "0|0")
    # SD at 0-based 50-60 and 58-70 (one merged interval)
    recs = [(50, REF[49:52], REF[49], g), (56, "C", "T", g), (61, "A", "AG", g), (69, REF[68:72], REF[68], g),
            (70, "C", "CT", g), (150, "C", "T", g)]
    _, _, a = panel(tmp_path, recs, segdups=[(50, 60), (58, 70)])
    by = a["panel"]["by"]
    n = {k: sum(v.values()) for k, v in by["span_zone"].items()}
    assert n == {"sd_interior": 3, "sd_boundary": 2, "non_sd": 1}
    # the published split goes by POS, so the deletion anchored one base before the SD counts as outside
    assert {k: sum(v.values()) for k, v in by["start_position_zone"].items()} == {"sd": 4, "other": 2}
    assert {k: sum(v.values()) for k, v in by["variant_class"].items()} == {"snv": 2, "deletion": 2, "insertion": 2}


def test_audit_is_invariant_to_sample_and_haplotype_order(tmp_path):
    recs = random_records(3)
    base = panel(tmp_path, recs, "XYZ", ref=BIG)[2]
    for perm in itertools.permutations(range(3)):
        assert panel(tmp_path, [(*r[:3], [r[3][i] for i in perm]) for r in recs], "XYZ", ref=BIG)[2] == base
    swapped = [(*r[:3], [x[::-1] for x in r[3]]) for r in recs]
    assert panel(tmp_path, swapped, "XYZ", ref=BIG)[2] == base
    text = json.dumps(base)
    assert not any(s in text for s in ('"X"', "chr1", "ACGT"))   # counts only


def test_panel_allele_depends_on_the_order_of_tied_records(tmp_path):
    # characterizes the converter: of two calls on one base, the first in the file wins. The audit counts agree.
    x, y = (12, "C", "T", ("1|0", "0|0")), (12, "C", "G", ("1|0", "0|0"))
    (v1, _, a1), (v2, _, a2) = panel(tmp_path, [x, y]), panel(tmp_path, [y, x])
    assert v1 != v2 and a1 == a2


def test_primitives_audit_names_each_reason(tmp_path):
    t = tmp_path / "a.tsv"; t.write_text("pos\tallele\tcalls\n10\tAC\t11:CGT:C\n")
    v = tmp_path / "g.vcf"
    v.write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n" + "".join(
        f"chr1\t{p}\t.\tACGT\t{a}\t.\tPASS\t.\tGT\t{g}\n" for p, a, g in
        [(10, "AC", "0/1"), (10, "AG", "0/1"), (50, "AC", "1/1"), (60, "AC", "./1"), (70, "AC", "./."), (80, "AC", "1")]))
    why = collections.Counter()
    assert heldout.primitives(str(v), str(t), str(tmp_path / "o1.vcf"), why) == heldout.primitives(
        str(v), str(t), str(tmp_path / "o2.vcf"))
    assert (tmp_path / "o1.vcf").read_text() == (tmp_path / "o2.vcf").read_text()
    assert why == {"unmatched_allele_in_known_bubble": 1, "unmatched_position": 2, "no_call_one_allele_missing": 1,
                   "no_call_both_missing": 1, "no_call_wrong_ploidy": 1}


# ---- path-walk ----

def walk(tmp_path, segs, paths, *args):
    g = tmp_path / "g.gfa"
    g.write_text("H\tVN:Z:1.0\n" + "".join(f"S\t{n}\t{s}\n" for n, s in segs.items())
                 + "".join(f"P\t{n}\t{s}\t*\n" for n, s in paths.items()))
    out = tmp_path / "o.vcf"
    pathwalk_call.main([str(g), str(out), *args])
    plain = out.read_text()
    pathwalk_call.main([str(g), str(out), *args, "--audit", str(tmp_path / "a.json"), "--covered", str(tmp_path / "c.tsv")])
    assert out.read_text() == plain
    return ([l.split("\t") for l in plain.splitlines() if not l.startswith("#")],
            json.loads((tmp_path / "a.json").read_text())["counts"],
            [l.split("\t") for l in (tmp_path / "c.tsv").read_text().splitlines()])


GREF = "GRCh38#0#chr1:1000-1100"


def random_graph(seed):
    """Bubbles, repeated nodes, reversed nodes, a flipped path and a path that stops early."""
    rnd = random.Random(seed)
    segs = {str(i): "".join(rnd.choice("ACGT") for _ in range(rnd.choice((1, 2, 3, 12, 40)))) for i in range(1, 25)}
    ref = [f"{i}+" for i in range(1, 25) if rnd.random() < 0.8]
    ref[10:10] = ref[3:7]
    paths = {GREF: ",".join(ref)}
    for name in ("S1#1#a", "S1#2#a", "S2#1#a", "S2#1#b"):
        st = [s if rnd.random() < 0.9 else s[:-1] + "-" for s in ref if rnd.random() < 0.85]
        st.insert(rnd.randrange(len(st)), f"{rnd.randrange(1, 25)}+")
        if name == "S1#2#a":
            st = [s[:-1] + ("-" if s[-1] == "+" else "+") for s in reversed(st)]
        paths[name] = ",".join(st[:len(st) // 2] if name == "S2#1#a" else st)
    return segs, paths


# sha256 of the VCFs that pathwalk_call.py at 5bf1175 writes for random_graph(0..19), with and without --refill-ends
PINNED_WALK = "45f92b1fab9ac31c0f12933c4ed484441837750577a7f736f051ec5e8cf55a6b"


def test_pathwalk_default_matches_the_pinned_commit(tmp_path):
    h, n = hashlib.sha256(), 0
    for seed in range(20):
        for args in ((), ("--refill-ends",)):
            recs, a, _ = walk(tmp_path, *random_graph(seed), *args)   # walk() also checks that --audit changes nothing
            h.update((tmp_path / "o.vcf").read_bytes()); n += len(recs)
            assert a["reference_genotypes_compared"] + a["reference_genotypes_not_compared"] <= a["records"] * a["haplotypes"]
    assert n > 200 and h.hexdigest() == PINNED_WALK


def test_pathwalk_reference_genotype_outside_the_compared_interval_is_counted(tmp_path):
    # S1#1 reaches only nodes 1-4; S2#1 has a SNV in node 6/7 beyond it. S1's 0 there was never compared.
    segs = {"1": "ACGTACGT", "2": "A", "3": "G", "4": "TTGCATGC", "5": "C", "6": "T", "7": "GGATTACA"}
    recs, a, cov = walk(tmp_path, segs, {GREF: "1+,2+,4+,5+,7+", "S1#1#c": "1+,3+,4+", "S2#1#c": "1+,2+,4+,6+,7+"})
    assert [(r[1], r[9], r[10]) for r in recs] == [("1009", "1|.", "0|."), ("1018", "0|.", "1|.")]
    assert (a["reference_genotypes_compared"], a["reference_genotypes_not_compared"]) == (1, 1)
    assert cov == [["chr1", "1000", "1017", "S1", "1"], ["chr1", "1000", "1026", "S2", "1"]]


def test_pathwalk_path_without_anchors_is_all_unlooked_at_reference(tmp_path):
    segs = {"1": "ACGTACGT", "2": "A", "3": "G", "4": "TTGCATGC", "9": "CCCCCC"}
    recs, a, _ = walk(tmp_path, segs, {GREF: "1+,2+,4+", "S1#1#c": "1+,3+,4+", "S2#1#c": "9+"})
    assert recs[0][9:] == ["1|.", "0|."]
    assert (a["paths_without_anchors"], a["reference_genotypes_not_compared"]) == (1, 1)


def test_pathwalk_counts_inversions_that_leave_no_record(tmp_path):
    pytest.importorskip("mappy")
    rnd = random.Random(11)
    rs = lambda n: "".join(rnd.choice("ACGT") for _ in range(n))  # noqa: E731
    segs = {"1": rs(2000), "a": rs(700), "s": "A", "t": "G", "b": rs(799), "4": rs(2000)}
    recs, a, _ = walk(tmp_path, segs, {GREF: "1+,a+,s+,b+,4+", "S1#1#c": "1+,b-,t-,a-,4+"})
    assert len(recs) == 1 and a["inversions_without_a_record"] == 1 and a["inverted_bp"] >= 1400


def test_pathwalk_counts_events_lost_at_the_reference_start():
    audit = collections.Counter()
    assert pathwalk_call.event("ACGT", 0, "", "TT", audit) == [] and audit == {"events_lost_at_reference_start": 1}
