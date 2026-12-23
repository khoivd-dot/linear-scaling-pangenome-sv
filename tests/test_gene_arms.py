"""arms.py: exports are compared with the assemblies they came from, on segments no arm chose, and donors are checked in the graph."""
import json
import os
import random
import sys

import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
import pathwalk_call  # noqa: E402
from gene_benchmark import arms, schema  # noqa: E402

rnd = random.Random(3)
rs = lambda n: "".join(rnd.choice("ACGT") for _ in range(n))  # noqa: E731
other = lambda b: "ACGT"[("ACGT".index(b) + 1) % 4]  # noqa: E731
R = rs(2000)
START = 5000
GREF = f"GRCh38#0#chrT:{START}-{START + len(R)}"
SNV = (1000, R[1000], other(R[1000]))
DEL = (1000, R[1000:1004], R[1000])              # padded at the SNV's base
BOTH = R[:1000] + SNV[2] + R[1004:]              # the haplotype that has both


def export(tmp_path, name, recs, samples=("S1",)):
    """recs: (pos0 on R, ref, alt, genotypes)"""
    p = tmp_path / name
    p.write_text("\t".join("#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split() + list(samples)) + "\n" + "".join(
        f"chrT\t{START + p0 + 1}\t.\t{r}\t{a}\t.\tPASS\t.\tGT\t" + "\t".join(g) + "\n" for p0, r, a, g in sorted(recs, key=lambda x: x[0])))
    return str(p)


def run(tmp_path, hap, covered=None, hap2=R, rows=None, **recs):
    ex = {arm: arms.read_export(export(tmp_path, f"{arm}.vcf", r), "chrT", START, len(R)) for arm, r in recs.items()}
    contigs = hap if isinstance(hap, dict) else {"S1#1#c": hap}
    res = arms.reconstruct(R, {("S1", "1"): contigs, ("S1", "2"): {"S1#2#c": hap2}}, ex, covered=covered, rows=rows)
    for arm in ex:
        assert sum(res["arms"][arm]["status"].values()) == res["totals"]["segments"]
        assert set(res["arms"][arm]["segments"]) <= set(arms.DISPOSITIONS)
    return res


def reasons(res, arm="B"):
    return {k: v for k, v in res["arms"][arm]["segments"].items() if k != "matches_reference"}


def test_a_faithful_export_verifies_and_a_silent_one_is_still_counted(tmp_path):
    hap = R[:1000] + SNV[2] + R[1001:]
    res = run(tmp_path, hap, A=[], B=[(*SNV, ("1|0",))])
    assert reasons(res) == {"matches_source": 1} and reasons(res, "A") == {"variant_omitted": 1}
    assert res["totals"]["segments_source_differs"] == 1
    assert res["paired_status_where_source_or_export_differs"] == {"A|B": {"misrepresented|verified": 1}}
    # missed by every arm: the segments come from the sequences, so the event does not disappear
    res = run(tmp_path, hap, A=[], B=[])
    assert reasons(res, "A") == reasons(res) == {"variant_omitted": 1}


def test_skipped_overlap_is_traced_to_a_lost_edit_or_to_nothing(tmp_path):
    res = run(tmp_path, BOTH, B=[(*SNV, ("1|0",)), (*DEL, ("1|0",))])
    assert reasons(res) == {"lost_in_conversion": 1}
    assert res["arms"]["B"]["disputed_segments"] == {"misrepresented": 1} and sum(res["arms"]["B"]["calls_skipped"].values()) == 1
    composite = (1000, R[1000:1004], SNV[2])
    assert reasons(run(tmp_path, BOTH, B=[(*composite, ("1|0",))])) == {"matches_source": 1}
    dup = run(tmp_path, BOTH, B=[(*composite, ("1|0",)), (*composite, ("1|0",))])
    assert reasons(dup) == {"skipped_call_redundant": 1} and dup["arms"]["B"]["disputed_segments"] == {"equivalent": 1}
    # overlapping edits that no composition makes right
    clash = [(*SNV, ("1|0",)), (1000, R[1000], next(b for b in "ACGT" if b not in (SNV[1], SNV[2])), ("1|0",))]
    assert reasons(run(tmp_path, BOTH, B=clash)) == {"altered_with_skipped_calls": 1}


def test_equivalent_records_of_one_allele_agree(tmp_path):
    hap = R[:1000] + other(R[1000]) + other(R[1001]) + R[1002:]
    res = run(tmp_path, hap, A=[(1000, R[1000:1002], hap[1000:1002], ("1|0",))],
              B=[(1000, R[1000], hap[1000], ("1|0",)), (1001, R[1001], hap[1001], ("1|0",))])
    assert reasons(res, "A") == reasons(res) == {"matches_source": 1}


@pytest.mark.parametrize("gt,recs,reason", [
    ("1|0", [SNV], "false_variant"), (".|0", [SNV], "genotype_missing"), ("0/1", [SNV], "genotype_unphased"),
    ("1|0", [(1000, R[1000], "<DEL>")], "allele_not_sequence_resolved"),
])
def test_false_missing_unphased_and_symbolic_stay_apart(tmp_path, gt, recs, reason):
    res = run(tmp_path, R, B=[(*r, (gt,)) for r in recs])
    n = 2 if gt == "0/1" else 1   # an unphased heterozygote leaves both haplotypes open
    assert reasons(res) == {reason: n}


def test_wrong_sequence_is_not_an_omission(tmp_path):
    hap = R[:1000] + SNV[2] + R[1001:]
    wrong = next(b for b in "ACGT" if b not in (SNV[1], SNV[2]))
    assert reasons(run(tmp_path, hap, B=[(1000, R[1000], wrong, ("1|0",))])) == {"altered": 1}


def test_inversion_deletion_and_orientation(tmp_path):
    inv = R[:800] + pathwalk_call.revcomp(R[800:1100]) + R[1100:]
    assert reasons(run(tmp_path, inv, B=[])) == {"inversion_not_represented": 1}
    dele = (700, R[700:1201], R[700])
    hap = R[:701] + R[1201:]
    assert reasons(run(tmp_path, hap, B=[(*dele, ("1|0",))])) == {"matches_source": 1}
    # the same assembly stored on the other strand
    assert reasons(run(tmp_path, pathwalk_call.revcomp(hap), B=[(*dele, ("1|0",))])) == {"matches_source": 1}


def test_duplicated_sequence_gives_no_anchor_and_is_reported_as_one_segment(tmp_path):
    dup = R[:1000] + R[600:1000] + R[1000:]      # tandem duplication: its k-mers occur twice in the haplotype
    ins = (999, R[999], R[999] + R[600:1000])
    assert reasons(run(tmp_path, dup, B=[(*ins, ("1|0",))])) == {"matches_source": 1}
    assert reasons(run(tmp_path, dup, B=[])) == {"variant_omitted": 1}


def test_reference_where_the_haplotype_was_never_compared(tmp_path):
    hap = R[:1000] + SNV[2] + R[1001:]
    cov = {"B": {("S1", "1"): [(0, 500)], ("S1", "2"): [(0, 2000)]}}
    assert reasons(run(tmp_path, hap, covered=cov, B=[])) == {"reference_by_default": 1}


def test_contig_ends_are_left_out_and_counted(tmp_path):
    hap = R[:1000] + SNV[2] + R[1001:]
    res = run(tmp_path, {"S1#1#a": hap[:700], "S1#1#b": hap[900:], "S1#1#c": hap[950:1400]}, B=[(*SNV, ("1|0",))])
    t = res["totals"]
    # contigs a and b tile their own parts; c repeats b's sequence, so those k-mers anchor neither of them
    assert t["contigs_not_compared"] == 1 and t["reference_bp_compared"] < t["reference_bp"] - 200
    res = run(tmp_path, {"S1#1#a": hap[:700], "S1#1#b": hap[900:]}, B=[(*SNV, ("1|0",))])
    assert reasons(res) == {"matches_source": 1} and res["totals"]["contigs_not_compared"] == 0


def pathwalk_vs_source(tmp_path, segs, ref, hap, *args):
    """Path-walk a two-path graph and compare its export with the haplotype; returns (result, rows file text)."""
    seq = {k: "".join(segs[x[:-1]] for x in v) for k, v in (("r", ref), ("h", hap))}
    name = f"GRCh38#0#chrT:{START}-{START + len(seq['r'])}"
    g, fa, vcf, cov, out, rows = (tmp_path / x for x in ("g.gfa", "in.fa", "b.vcf", "cov.tsv", "o.json", "rows.tsv"))
    g.write_text("".join(f"S\t{k}\t{v}\n" for k, v in segs.items())
                 + f"P\t{name}\t{','.join(ref)}\t*\nP\tS1#1#c\t{','.join(hap)}\t*\n")
    fa.write_text(f">{name}\n{seq['r']}\n>S1#1#c\n{seq['h']}\n")
    pathwalk_call.main([str(g), str(vcf), "--covered", str(cov), *args])
    arms.main(["reconstruct", "--source", str(fa), "--export", f"B={vcf}", "--covered", f"B={cov}", "--out", str(out),
               "--rows", str(rows)])
    assert "S1" not in out.read_text()   # counts only
    return json.loads(out.read_text()), rows.read_text()


def test_one_edit_per_bubble_is_always_spelled_exactly(tmp_path):
    local = random.Random(9)
    seq = lambda n: "".join(local.choice("ACGT") for _ in range(n))  # noqa: E731
    for _ in range(5):
        segs, ref, hap = {"s0": seq(150)}, ["s0+"], ["s0+"]
        for i in range(1, 12):
            x = seq(1)
            r, h = local.choice([(x, other(x)), ("", seq(local.choice((1, 3, 30)))), (seq(local.choice((1, 3, 30))), "")])
            for tag, sq, steps in (("r", r, ref), ("h", h, hap)):
                if sq:
                    segs[f"{tag}{i}"] = sq; steps.append(f"{tag}{i}+")
            segs[f"s{i}"] = seq(150); ref.append(f"s{i}+"); hap.append(f"s{i}+")
        res, rows = pathwalk_vs_source(tmp_path, segs, ref, hap)
        assert set(res["arms"]["B"]["status"]) == {"verified"} and res["totals"]["segments_source_differs"] == 11
        assert rows.count("matches_source") == 11


def test_pathwalk_edits_at_one_base_lose_one_in_the_panel(tmp_path):
    # C -> GAT is written as C>CAT and C>G at one position; the panel applies the first and skips the second
    segs = {"1": rs(80) + "A", "r": "C", "h": "GAT", "4": "GG" + rs(80)}
    res, _ = pathwalk_vs_source(tmp_path, segs, ["1+", "r+", "4+"], ["1+", "h+", "4+"])
    assert reasons(res) == {"lost_in_conversion": 1} and res["arms"]["B"]["calls_skipped"] == {"lost_in_conversion": 1}
    assert reasons(pathwalk_vs_source(tmp_path, segs, ["1+", "r+", "4+"], ["1+", "h+", "4+"], "--exact")[0]) == {"matches_source": 1}


def test_pathwalk_indel_shifted_past_the_haplotypes_own_snv_spells_a_third_sequence(tmp_path):
    # GTACT[CTC>G]GTAACC: the indel is left-aligned on GRCh38, past the SNV beside it. Nothing overlaps, so no
    # counter in the panel converter sees it.
    segs = {"1": rs(80) + "GTACT", "r": "CTC", "h": "G", "4": "GTAACC" + rs(80)}
    res, _ = pathwalk_vs_source(tmp_path, segs, ["1+", "r+", "4+"], ["1+", "h+", "4+"])
    assert reasons(res) == {"altered": 1} and res["arms"]["B"]["calls_skipped"] == {}
    assert reasons(pathwalk_vs_source(tmp_path, segs, ["1+", "r+", "4+"], ["1+", "h+", "4+"], "--exact")[0]) == {"matches_source": 1}


def test_exact_pathwalk_spells_every_haplotype_of_random_graphs(tmp_path):
    local = random.Random(9)
    seq = lambda n: "".join(local.choice("ACGT") for _ in range(n))  # noqa: E731
    default_wrong = 0
    for _ in range(15):
        segs, ref, hap = {"s0": seq(150)}, ["s0+"], ["s0+"]
        for i in range(1, 12):   # each bubble can hold several edits side by side
            for tag, steps in (("r", ref), ("h", hap)):
                x = seq(local.choice((0, 1, 1, 3, 30)))
                if x:
                    segs[f"{tag}{i}"] = x; steps.append(f"{tag}{i}+")
            segs[f"s{i}"] = seq(150); ref.append(f"s{i}+"); hap.append(f"s{i}+")
        default_wrong += pathwalk_vs_source(tmp_path, segs, ref, hap)[0]["arms"]["B"]["status"].get("misrepresented", 0)
        res, _ = pathwalk_vs_source(tmp_path, segs, ref, hap, "--exact")
        assert set(res["arms"]["B"]["status"]) == {"verified"} and res["arms"]["B"]["calls_skipped"] == {}
    assert default_wrong > 10


def test_join_edits_pads_at_both_ends_and_refuses_overlaps():
    j = pathwalk_call.join_edits
    assert j("ACGT", [(0, "", "TT")]) == [(0, "A", "TTA")] and j("ACGT", [(0, "AC", "")]) == [(0, "ACG", "G")]
    assert j("ACGT", [(2, "G", "T"), (1, "C", "")]) == [(1, "CG", "T")]
    assert j("ACGT", [(1, "C", ""), (3, "T", "A")]) == [(0, "AC", "A"), (3, "T", "A")]
    with pytest.raises(ValueError):
        j("ACGT", [(0, "ACG", "T"), (1, "C", "A")])


def test_a_change_written_on_the_other_side_of_a_boundary_is_no_error(tmp_path):
    # CTC>G written as one replacement one repeat unit early: same sequence, different place
    x, y = rs(990), rs(990)
    ref = x + "GTACT" + "CTC" + "GTAACC" + y
    hap = x + "GTACT" + "G" + "GTAACC" + y
    p = len(x) + 2                                   # A CTCTC G -> A CTG G
    rec = (p, ref[p:p + 6], hap[p:p + 4])
    for shift in range(25):                          # wherever the anchor grid falls
        r, h = rs(shift) + ref, None
        h = r[:shift] + hap
        ex = {("S1", k): {"calls": [], "missing": [], "unphased": [], "unusable": []} for k in "12"}
        ex[("S1", "1")]["calls"] = [(rec[0] + shift, rec[0] + shift + 6, *rec[1:])]
        res = arms.reconstruct(r, {("S1", "1"): {"c": h}}, {"B": ex})
        assert set(res["arms"]["B"]["status"]) == {"verified"}


# ---- donors ----

def donor_files(tmp_path, graph_haps=("P1#1#c", "P1#2#c"), fasta_haps=("P1#1#c", "P1#2#c"), columns=("P1",), roster=(), graph_seq=None):
    fa = tmp_path / "in.fa"; fa.write_text("".join(f">{n}\n{R}\n" for n in (GREF, *fasta_haps)))
    g = tmp_path / "g.gfa"
    g.write_text(f"S\t1\t{R}\nS\t2\t{graph_seq or R}\n" + f"P\t{GREF}\t1+\t*\n" + "".join(f"P\t{n}\t2+\t*\n" for n in graph_haps))
    v = export(tmp_path, "a.vcf", [(*SNV, tuple("1|0" for _ in columns))], columns)
    t = tmp_path / "roster.tsv"
    t.write_text("sample\tfamily_cluster\tpartition\n" + "".join("\t".join(r) + "\n" for r in roster))
    return ["donors", "--source", str(fa), "--graph", str(g), "--roster", str(t), "--export", f"A={v}", "--export", f"B={v}",
            "--out", str(tmp_path / "d.json")]


def problems(tmp_path, **kw):
    args = donor_files(tmp_path, **kw)
    try:
        arms.main(args)
    except SystemExit as e:
        assert "donor problems" in str(e)
    res = json.loads((tmp_path / "d.json").read_text())
    assert res["passed"] == (not res["problems"])
    return res["problems"]


PANEL, HELD = ("P1", "F1", "panel"), ("H1", "F2", "final")


def test_clean_donors_pass(tmp_path):
    assert problems(tmp_path, roster=(PANEL, HELD)) == {}


def test_a_held_out_person_in_the_graph_is_found_even_without_a_vcf_column(tmp_path):
    haps = ("P1#1#c", "P1#2#c", "H1#1#c")
    p = problems(tmp_path, graph_haps=haps, fasta_haps=haps, roster=(PANEL, HELD))
    assert p["held_out_donor_present"] == 2 and p["haplotypes_differ_from_graph_input"] == 2   # input and graph; two exports
    # in the graph only, although the declared input is clean
    p = problems(tmp_path, graph_haps=haps, roster=(PANEL, HELD))
    assert p["held_out_donor_present"] == 1 and p["graph_path_differs_from_input"] == 1


@pytest.mark.parametrize("roster,reason", [
    ((PANEL, ("H1", "F1", "final")), "relative_of_held_out_donor"),
    ((("P1", "", "panel"), HELD), "family_unresolved"),
    ((PANEL, ("H1", "", "final")), "held_out_family_unresolved"),
    ((HELD,), "not_in_roster"),
    ((("P1", "F1", "quarantine"), HELD), "held_out_donor_present"),
])
def test_unresolved_or_related_donors_stop_the_run(tmp_path, roster, reason):
    assert reason in problems(tmp_path, roster=roster)


def test_cell_line_and_dna_names_of_one_number_are_quarantined():
    haps = {("GM00001", "1")}
    bad = arms.check_donors({"graph_input": haps}, {"GM00001": ("F1", "panel"), "NA00001": ("F2", "final")})
    assert bad == [("possible_alias_of_held_out_donor", "graph_input", "GM00001")]


def test_graph_that_does_not_spell_its_input_is_found(tmp_path):
    assert problems(tmp_path, graph_seq=R[:-1], roster=(PANEL, HELD)) == {"graph_path_differs_from_input": 2}


def test_arms_must_have_the_sources_donors(tmp_path):
    assert "haplotypes_differ_from_graph_input" in problems(tmp_path, columns=("P1", "P2"), roster=(PANEL, HELD))
    ex = {"A": arms.read_export(export(tmp_path, "x.vcf", [], ("P9",)), "chrT", START, len(R))}
    with pytest.raises(SystemExit, match="donors"):
        arms.reconstruct(R, {("S1", "1"): {"S1#1#c": R}}, ex)


def test_reason_codes_are_plain_and_have_a_known_status():
    assert all(k == k.lower() and k.replace("_", "").isalpha() for k in arms.DISPOSITIONS)
    assert {s for s, _ in arms.DISPOSITIONS.values()} == {"verified", "equivalent", "misrepresented", "unresolved"}
    assert set("ABC") <= set(schema.ARMS)
