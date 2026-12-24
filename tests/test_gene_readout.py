"""The shared readout of arms A+, B+ and C+, and the matched arms around it: synthetic genes, error-free reads."""
import dataclasses
import itertools
import json
import os
import random
import sys

import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
pytest.importorskip("mappy")
import heldout  # noqa: E402
import pathwalk_call  # noqa: E402
from gene_benchmark import arms, copy_evidence as ce, schema  # noqa: E402

rnd = random.Random(21)
rs = lambda n: "".join(rnd.choice("ACGT") for _ in range(n))  # noqa: E731
other = lambda b: "ACGT"[("ACGT".index(b) + 1) % 4]  # noqa: E731
rc = lambda s: s.translate(ce.COMP)[::-1]  # noqa: E731


def change(s, *at):
    for i in at:
        s = s[:i] + other(s[i]) + s[i + 1:]
    return s


# Two 4 kb genes that differ every 150 bases, except in 1500-2700, where they are identical
L = 4000
PSV = [i for i in range(60, L, 150) if not 1500 <= i < 2700]
G1 = rs(L); G2 = change(G1, *PSV)
R = rs(1000) + G1 + rs(1000) + G2 + rs(1000)
S1, S2, START = 1000, 6000, 70000
GENES = [ce.Gene("SMN1", S1, S1 + L, "+"), ce.Gene("SMN2", S2, S2 + L, "+")]
CONTROL = rs(3000)
RULE = ce.Rule(k=31, min_molecules=3, max_conflict=0.1, marker_share=0.9, min_ref_molecules=10, max_copy_gap=0.2, min_markers=50)
ROW = dict(schema_version=schema.SCHEMA_VERSION, run_id="r", specimen_key="s", arm="B+", replicate=0)
NEAR, FAR = 900, 2100        # a variant with gene-specific bases in reach of a read pair, and one without
PLAIN = {"SMN1": [G1, G1], "SMN2": [G2, G2]}


@pytest.fixture(autouse=True)
def named_by_place(monkeypatch):
    """What follows the invented genes above is unrelated sequence, which names no copy; the tests of that rule have
    their own genes and flanks."""
    monkeypatch.setitem(ce.NAMED_BY_FLANK, "SMN", 0)


def snv(gene_start, at):
    """A substitution at an offset in a gene, as an export's call on the region."""
    p = gene_start + at
    return p, p + 1, R[p], other(R[p])


def export(*per_hap):
    return {("P", str(h)): {"calls": sorted(per_hap[h - 1] if h <= len(per_hap) else []), "missing": [], "unphased": [],
                            "unusable": []} for h in (1, 2)}


def pairs(seqs, step=10, n=150, insert=400):
    """Read pairs that start every `step` bases of each sequence: equal depth on every copy."""
    out = []
    for i, s in enumerate(seqs):
        out += [ce.Molecule(f"{i}:{p}", (s[p:p + n], rc(s[p + insert - n:p + insert]))) for p in range(0, len(s) - insert + 1, step)]
    return out


def sample(smn1, smn2):
    return pairs([*smn1, *smn2, CONTROL, CONTROL])


def run(ex, mols, genes=GENES, region=R, controls=(CONTROL,), rule=RULE, **kw):
    rows, execution, report = ce.readout(region, "chr5", START, genes, ex, mols, rule, ROW, controls=controls, **kw)
    assert {e["endpoint"] for e in execution} == {e for e, v in schema.ENDPOINTS.items() if v[0] == "SMN"}
    return {(r["variant"]["start"] - START, r["copy_key"]): (r["status"], r["value"], r["dose"], r["reason_code"], r["scope"])
            for r in rows}, report, rows


def at(smn, *where):
    return [change(smn[0], *where), *smn[1:]]


def test_variant_is_placed_with_its_dose_and_the_other_gene_is_not_blamed():
    got, rep, rows = run(export([snv(S1, NEAR)]), sample(at([G1, G1], NEAR), [G2, G2]))
    assert got == {(S1 + NEAR, "SMN1"): ("called", "present", 1, "gene_resolved", "in_panel")}
    assert {g: d["copies"] for g, d in rep["gene_depth"].items()} == {"SMN1": 2, "SMN2": 2}
    assert rows[0]["qc_flags"] == ["phase_not_established", "background_region_only"]


def test_variant_on_the_gene_the_panel_did_not_name_is_moved_there():
    # the panel saw the change on SMN1 only; this person has it on SMN2
    got, _, _ = run(export([snv(S1, NEAR)]), sample([G1, G1], at([G2, G2], NEAR)))
    assert got == {(S2 + NEAR, "SMN2"): ("called", "present", 1, "gene_resolved", "out_of_panel"),
                   (S1 + NEAR, "SMN1"): ("called", "absent", None, "only_reference_molecules", "in_panel")}


def test_panels_that_place_the_change_differently_give_one_answer_from_the_same_reads():
    mols = sample(at([G1, G1], NEAR), [G2, G2])
    a, b = (run(export([snv(s, NEAR)]), mols)[0] for s in (S2, S1))
    assert a[(S1 + NEAR, "SMN1")][:3] == b[(S1 + NEAR, "SMN1")][:3] == ("called", "present", 1)
    assert a[(S2 + NEAR, "SMN2")][:2] == ("called", "absent")


def test_identical_evidence_gives_identical_answers_without_a_copy():
    ex = export([snv(S1, FAR)], [snv(S2, FAR)])
    one = run(ex, sample(at([G1, G1], FAR), [G2, G2]))[0]
    two = run(ex, sample([G1, G1], at([G2, G2], FAR)))[0]
    assert one == two == {(S1 + FAR, None): ("called", "present", None, "copies_indistinguishable", "in_panel")}
    # long molecules reach the differences and separate the two hypotheses
    long = lambda smn1, smn2: [ce.Molecule(f"{i}:{j}", (s,)) for i, s in enumerate([*smn1, *smn2]) for j in range(4)]  # noqa: E731
    assert (S1 + FAR, "SMN1") in run(ex, long(at([G1, G1], FAR), [G2, G2]), controls=())[0]
    assert run(ex, long([G1, G1], at([G2, G2], FAR)), controls=())[0][(S2 + FAR, "SMN2")][1] == "present"


def test_equal_totals_with_swapped_counts_are_told_apart():
    ex = export([snv(S1, NEAR)])
    depth = lambda a, b: {g: d["copies"] for g, d in run(ex, sample([G1] * a, [G2] * b))[1]["gene_depth"].items()}  # noqa: E731
    assert depth(3, 1) == {"SMN1": 3, "SMN2": 1} and depth(1, 3) == {"SMN1": 1, "SMN2": 3}
    v = change(G1, NEAR)
    got, _, rows = run(ex, sample([v, v, G1], [G2]))
    assert got[(S1 + NEAR, "SMN1")][:3] == ("called", "present", 2) and "gene_not_two_copies" in rows[0]["qc_flags"]


def test_deleted_gene_gives_no_reference_call():
    got, rep, _ = run(export([snv(S1, NEAR)]), sample([], [G2, G2]))
    assert rep["gene_depth"]["SMN1"]["copies"] == 0
    assert got == {(S1 + NEAR, None): ("no_call", None, None, "variant_not_observed", "in_panel")}


def test_depth_that_is_not_near_a_whole_number_or_has_no_control_stays_open():
    mols = sample([G1, G1], [G2, G2]) + [dataclasses.replace(m, id="x" + m.id) for m in pairs([change(G1, NEAR)], step=20)]
    _, rep, rows = run(export([snv(S1, NEAR)]), mols)
    assert rep["gene_depth"]["SMN1"]["copies"] is None and rep["gene_depth"]["SMN1"]["estimate"] == pytest.approx(2.5, abs=0.1)
    assert rows[0]["dose"] is None and {"dose_unresolved", "gene_copies_unresolved"} <= set(rows[0]["qc_flags"])
    _, rep, rows = run(export([snv(S1, NEAR)]), mols, controls=())
    assert "no_depth_control" in rows[0]["qc_flags"] and rep["gene_depth"]["SMN2"]["estimate"] is None


def test_a_change_that_is_the_other_genes_normal_base_needs_placed_molecules():
    # like c.840: the panel's SMN1 change is SMN2's normal base
    p = next(i for i in PSV if i > 300)
    ex = export([(S1 + p, S1 + p + 1, G1[p], G2[p])])
    got, _, rows = run(ex, sample([G1, G1], [G2, G2]))
    assert got == {(S1 + p, "SMN1"): ("called", "absent", None, "only_reference_molecules", "in_panel")}
    assert "other_gene_has_same_sequence" in rows[0]["qc_flags"]
    got, _, rows = run(ex, sample([G1[:p] + G2[p] + G1[p + 1:], G1], [G2, G2]))
    assert got[(S1 + p, "SMN1")][:3] == ("called", "present", None) and "dose_not_separable" in rows[0]["qc_flags"]


def test_variant_on_both_genes_gives_one_row_each():
    got, _, rows = run(export([snv(S1, NEAR), snv(S2, NEAR)]), sample(at([G1, G1], NEAR), at([G2, G2], NEAR)))
    assert {k: v[1] for k, v in got.items()} == {(S1 + NEAR, "SMN1"): "present", (S2 + NEAR, "SMN2"): "present"}
    assert all(r["dose"] is None for r in rows)


def test_indels_and_a_large_insertion_use_the_right_endpoint():
    ins = rs(80)
    p = S1 + NEAR
    ex = export([(p, p + 4, R[p:p + 4], R[p])], [(p + 600, p + 601, R[p + 600], R[p + 600] + ins)])
    v1 = G1[:NEAR + 1] + G1[NEAR + 4:]
    v2 = G1[:NEAR + 601] + ins + G1[NEAR + 601:]
    _, _, rows = run(ex, sample([v1, v2], [G2, G2]))
    assert sorted((r["endpoint"], r["copy_key"], r["value"], r["dose"]) for r in rows) == [
        ("smn.small_variant", "SMN1", "present", 1), ("smn.sv", "SMN1", "present", 1)]


def test_genes_on_opposite_strands_are_compared_base_for_base():
    region = R[:S2] + rc(G2) + R[S2 + L:]
    genes = [GENES[0], dataclasses.replace(GENES[1], strand="-")]
    q = S2 + L - 1 - NEAR                        # the same base of the gene, on the other strand
    got, _, rows = run(export([snv(S1, NEAR)]), sample([G1, G1], at([G2, G2], NEAR)), genes, region)
    assert got[(q, "SMN2")][:2] == ("called", "present")
    v = next(r["variant"] for r in rows if r["copy_key"] == "SMN2")
    assert (v["ref"], v["alt"], v["strand"]) == (rc(G2[NEAR]), rc(other(G2[NEAR])), "-")


def test_what_the_export_leaves_open_is_unknown_in_that_copy_and_not_read_as_reference():
    ex = export([snv(S1, NEAR)], [snv(S1, FAR)])
    ex[("P", "2")]["missing"] = [(S1 + NEAR, S1 + NEAR + 1)]
    copies, units, n = ce.panel_hypotheses(R, GENES, ex, 31)
    assert (n["copies_dropped"], n["copies_used"], n["copies_partly_unknown"], n["unknown_bp"]) == (0, 4, 1, 1)
    assert {u[1] - S1 for u in units} == {NEAR, FAR}          # the rest of the copy still gives its variant
    gap = next(c for c in copies if "N" in c.seq)
    assert gap.seq[NEAR] == "N" and gap.seq.count("N") == 1
    both = [change(G1, NEAR)[NEAR - 9:NEAR + 22], G1[NEAR - 9:NEAR + 22]]   # it may carry either base
    assert ce.kmers(both[0], 31) | ce.kmers(both[1], 31) <= gap.maybe
    m = ce.Markers(copies, 31, 0.9)
    assert all(gap.key in m.copies.get(x, [gap.key]) for y in both for x in ce.kmers(y, 31))


def test_a_copy_is_dropped_only_when_nothing_is_known_about_it():
    one = export([snv(S1, NEAR)])
    use = lambda **kw: {x: v for x, v in ce.panel_hypotheses(R, GENES, one, 31, **kw)[2].items() if v}  # noqa: E731
    assert use(covered={("P", "1"): [(0, S1 + L)]}) == {"copies_dropped": 3, "copies_used": 1}
    half = [(0, S1 + 1000), (S1 + 500, S1 + 900), (S1 + 3000, len(R))]
    assert use(covered={("P", "1"): half}) == {"copies_dropped": 2, "copies_used": 2, "copies_partly_unknown": 1, "unknown_bp": 2000}
    one[("P", "1")]["calls"] = [(S1 - 50, S1 + L + 50, R[S1 - 50:S1 + L + 50], R[S1 - 50])]   # the whole gene deleted
    assert use() == {"copies_dropped": 1, "copies_used": 3}


def test_missing_genotypes_elsewhere_in_the_gene_do_not_change_the_answer():
    mols = sample(at([G1, G1], NEAR), [G2, G2])
    ex = export([snv(S1, NEAR)])
    full = run(ex, mols)[0]
    ex[("P", "1")]["missing"] = [(S1 + 3000, S1 + 3400), (S1 + 100, S1 + 101)]
    ex[("P", "2")]["missing"] = [(S2 + 200, S2 + 900)]
    assert run(ex, mols)[0] == full
    ex[("P", "1")]["missing"] = [(S1 + NEAR + 1, S1 + NEAR + 40)]   # nothing is known right beside the change
    got, rep, _ = run(ex, mols)
    assert got == {} and rep["panel"]["calls_beside_unknown"] == 1


def test_kmers_found_elsewhere_in_the_genome_stop_being_evidence():
    ex, mols = export([snv(S1, NEAR)]), sample(at([G1, G1], NEAR), [G2, G2])
    p = ce.prepare(R, GENES, ex, RULE, controls=(CONTROL,))
    own = p["families"][0]["own"]
    assert own <= p["wanted"] and own
    got, rep, rows = run(ex, mols, background_kmers=())
    assert got[(S1 + NEAR, "SMN1")][1] == "present" and "background_region_only" not in rows[0]["qc_flags"]
    got, _, _ = run(ex, mols, background_kmers=own)
    assert got == {(S1 + NEAR, None): ("no_call", None, None, "variant_has_no_own_sequence", "in_panel")}
    got, rep, _ = run(ex, mols, background_kmers=set(p["markers"].genes))
    assert got[(S1 + NEAR, None)][3] == "copies_indistinguishable" and rep["genes_without_a_marker"] == ["SMN1", "SMN2"]


def test_a_variant_the_panel_lacks_is_never_reported():
    got, _, _ = run(export([snv(S1, NEAR)]), sample(at([G1, G1], NEAR + 300), [G2, G2]))
    assert set(got) == {(S1 + NEAR, "SMN1")} and got[(S1 + NEAR, "SMN1")][1] == "absent"


# ---- direct alignment (arm C) and the exact path-walk (arm D) ----

def test_direct_alignment_joins_touching_edits_and_marks_what_it_did_not_compare(tmp_path):
    seq = rs(6000)
    hap = seq[:2000] + "GAT" + seq[2001:] if seq[2000] != "G" else seq[:2000] + "CAT" + seq[2001:]
    small = dict(min_cov=500, min_call=500, min_mapq=1)
    recs, spans = arms.direct_calls(seq, {"c": hap[:4000]}, **small)
    assert len(recs) == 1 and spans[0][0] == 0 and 3900 < spans[0][1] <= 4000
    p, r, a = recs[0]
    assert seq[:p] + a + seq[p + len(r):] == hap[:2000 + 3] + seq[2001:]
    assert arms.direct_calls(seq, {"c": rc(hap[:4000])}, **small) == (recs, spans)
    # two contigs over one stretch: neither is trusted there
    _, twice = arms.direct_calls(seq, {"c": hap, "d": seq[1000:3000]}, **small)
    assert all(b <= 1010 or a >= 2990 for a, b in twice)
    out = tmp_path / "c.vcf"
    arms.write_export(str(out), "chrT", 0, {("P", "1"): recs, ("P", "2"): []}, {("P", "1"): spans, ("P", "2"): [(0, 100)]})
    assert out.read_text().splitlines()[-1].split("\t")[-1] == "1|."


def test_default_thresholds_of_the_direct_arm_are_the_truth_rule():
    with open(os.path.join(ROOT, "pipeline/benchmark/tier3/truth_calls.py")) as fh:
        text = fh.read()
    for flag, v in (("cov-len", arms.MIN_COV_LEN), ("call-len", arms.MIN_CALL_LEN), ("mapq", arms.MIN_MAPQ)):
        assert f'"--min-{flag}", type=int, default={v})' in text


def test_the_historical_arms_keep_their_presets():
    with open(os.path.join(ROOT, ".github/workflows/experiment.yml")) as fh:
        wf = fh.read()
    assert "'-l 0 -a 10000')" in wf and "pathwalk_call.py $W/build/final.gfa $R/pathwalk.vcf 2>" in wf
    with open(os.path.join(ROOT, "pipeline/benchmark/tier3/score_vs_truth.py")) as fh:
        assert "vg deconstruct -P GRCh38 -a " in fh.read()
    assert arms.PRESETS["A"]["tools"] == "vg deconstruct -P GRCh38 -a; vcfbub -l 0 -a 10000; vcfwave -I 1000"
    assert arms.PRESETS["B"]["tools"] == "pathwalk_call.py"


# ---- end to end: export, match, read out ----

@pytest.fixture(scope="module")
def world(tmp_path_factory):
    """A 62 kb region with both genes, one panel donor in a graph, and reads of another person."""
    d = tmp_path_factory.mktemp("world")
    left, right = rs(25000), rs(26000)
    region = left + R + right
    off = len(left)
    cut = lambda s, *at: [s[a:b] for a, b in zip((0, *at), (*at, len(s)))]  # noqa: E731
    v1, v2 = off + S1 + NEAR, off + S2 + NEAR + 450
    # one base replaced by three, chosen so that path-walk writes it as two records at one position
    alt2 = next(a for a in map("".join, itertools.product("ACGT", repeat=3)) if region[v2] not in a
                and len({x[0] for x in pathwalk_call.diff(region, v2, region[v2], a)}) == 1)
    parts = cut(region, v1, v1 + 1, v2, v2 + 1)
    segs = {"1": parts[0], "2": parts[1], "2a": other(parts[1]), "3": parts[2], "4": parts[3], "4a": alt2, "5": parts[4]}
    paths = {f"GRCh38#0#chr5:{START}-{START + len(region)}": "1 2 3 4 5", "P#1#c1": "1 2a 3 4 5", "P#2#c2": "1 2 3 4a 5"}
    (d / "g.gfa").write_text("".join(f"S\t{k}\t{v}\n" for k, v in segs.items())
                             + "".join(f"P\t{n}\t{','.join(x + '+' for x in p.split())}\t*\n" for n, p in paths.items()))
    (d / "in.fa").write_text("".join(f">{n}\n{''.join(segs[x] for x in p.split())}\n" for n, p in paths.items()))
    (d / "genes.tsv").write_text("".join(f"{g.name}\tchr5\t{START + off + g.start}\t{START + off + g.end}\t{g.strand}\n" for g in GENES))
    (d / "rule.json").write_text(json.dumps(dataclasses.asdict(RULE)))
    (d / "control.fa").write_text(f">c\n{CONTROL}\n")
    q = NEAR + 450
    reads = sample(at([G1, G1], NEAR), [G2[:q] + alt2 + G2[q + 1:], G2])
    for i in (0, 1):
        (d / f"r{i + 1}.fq").write_text("".join(f"@{m.id}/{i + 1}\n{m.seqs[i]}\n+\n{'I' * 150}\n" for m in reads))
    arms.main(["export", "--source", str(d / "in.fa"), "--graph", str(d / "g.gfa"), "--out-dir", str(d / "ex"), "--arms", "B,C,D"])
    return d, START + v1, START + v2


def cli(d, out, *more, exports="ex"):
    arms.main(["readout", "--source", str(d / "in.fa"), "--exports", str(d / exports / "exports.json"), "--genes", str(d / "genes.tsv"),
               "--rule", str(d / "rule.json"), "--reads", str(d / "r1.fq"), str(d / "r2.fq"), "--specimen", "s", "--run-id", "r",
               "--controls", str(d / "control.fa"), "--out-dir", str(out), *more])


def test_arms_from_one_input_read_the_same_reads(world, tmp_path):
    d, v1, v2 = world
    cli(d, tmp_path / "o")
    m = json.loads((tmp_path / "o/matched.json").read_text())
    assert m["matched"] and set(m["readout"]) == {"B+", "C+", "D"} and m["molecules"] > 500
    assert len({x["rule_sha256"] for x in m["readout"].values()} | {m["rule_sha256"]}) == 1
    calls = {}
    for arm, slug in (("B+", "B_plus"), ("C+", "C_plus"), ("D", "D")):
        rows = [json.loads(x) for x in (tmp_path / f"o/{slug}.predictions.jsonl").read_text().splitlines()]
        schema.validate_table("prediction", rows)
        assert {r["arm"] for r in rows} == {arm}
        calls[arm] = {(r["variant"]["start"], r["copy_key"], r["value"], r["dose"]) for r in rows}
        assert len((tmp_path / f"o/{slug}.execution.jsonl").read_text().splitlines()) == 5
    assert (v1, "SMN1", "present", 1) in calls["B+"] & calls["C+"] & calls["D"]
    # the joined change on SMN2 is whole in C and D; path-walk's two records leave B's panel with half of it
    assert (v2, "SMN2", "present", 1) in calls["C+"] & calls["D"] and (v2, "SMN2", "present", 1) not in calls["B+"]
    text = json.dumps(m)
    assert not any(x in text for x in ('"P"', str(v1), str(v2)))   # counts and digests only


def test_reconstruction_agrees_on_which_arm_kept_the_sequence(world, tmp_path):
    d, _, _ = world
    args = [x for arm in "BCD" for x in ("--export", f"{arm}={d / 'ex' / (arm + '.vcf')}")]
    arms.main(["reconstruct", "--source", str(d / "in.fa"), "--out", str(tmp_path / "o.json"), *args])
    r = {a: x["status"] for a, x in json.loads((tmp_path / "o.json").read_text())["arms"].items()}
    assert "misrepresented" in r["B"] and set(r["D"]) == {"verified"} and "misrepresented" not in r["C"]


def test_every_arm_also_feeds_the_historical_panel_converter(world, tmp_path):
    pysam = pytest.importorskip("pysam")
    d, _, _ = world
    name, _, seq = (d / "in.fa").read_text().partition("\n")
    (tmp_path / "ref.fa").write_text(">chr5\n" + "N" * START + seq.split("\n")[0] + "\n")
    pysam.faidx(str(tmp_path / "ref.fa"))
    alleles = {arm: heldout.bubbles(str(d / "ex" / f"{arm}.vcf"), str(tmp_path / "ref.fa"), str(tmp_path / "b.vcf"),
                                    str(tmp_path / "b.tsv"), max_missing=1) for arm in "BCD"}
    assert [alleles[a].get("conflicts_skipped", 0) for a in "BCD"] == [1, 0, 0]


@pytest.mark.parametrize("key,value,problem", [
    ("source_sha256", "0" * 64, "source_changed"), ("graph_sha256", "0" * 64, "arms_used_different_graphs"),
    ("tools", "pathwalk_call.py --refill-ends", "preset_changed"), ("vcf_sha256", "0" * 64, "file_changed"),
])
def test_unequal_inputs_stop_the_readout(world, tmp_path, key, value, problem):
    d, _, _ = world
    meta = json.loads((d / "ex/exports.json").read_text())
    (meta if key in meta else meta["arms"]["B"])[key] = value
    for x in meta["arms"].values():
        x.update(vcf=str(d / "ex" / x["vcf"]), covered=x["covered"] and str(d / "ex" / x["covered"]))
    e = tmp_path / "exports.json"; e.write_text(json.dumps(meta))
    with pytest.raises(SystemExit, match=problem):
        cli(d, tmp_path / "o", exports=tmp_path)
    assert not json.loads((tmp_path / "o/matched.json").read_text())["matched"] and not list((tmp_path / "o").glob("*.jsonl"))


def test_one_kmer_list_covers_every_arm(world, tmp_path):
    d, _, _ = world
    cli(d, tmp_path / "o", "--wanted", str(tmp_path / "w.txt"))
    want = (tmp_path / "w.txt").read_text().split()
    assert len(want) > 1000 and {len(x) for x in want} == {31}
    (tmp_path / "none.txt").write_text("")
    cli(d, tmp_path / "o", "--background-kmers", str(tmp_path / "none.txt"))
    m = json.loads((tmp_path / "o/matched.json").read_text())
    assert {x["background"] for x in m["readout"].values()} == {"genome-wide k-mer list"}


# ---- repeats and long alleles: a k-mer must tell the allele from its neighbours ----

def repeat_world(unit, n):
    """The two genes with `unit` n times at NEAR, as (region, gene 1, gene 2, the change by d units, a copy with it)."""
    g1 = G1[:NEAR] + "T" + unit * n + "G" + G1[NEAR + 2 + n * len(unit):]
    g2 = change(g1, *[i for i in PSV if not NEAR <= i < NEAR + 2 + n * len(unit)])
    region = R[:S1] + g1 + R[S1 + L:S2] + g2 + R[S2 + L:]

    def edit(d):
        p, more, less = S1 + NEAR, unit * max(d, 0), unit * max(-d, 0)
        return p, p + 1 + len(less), "T" + less, "T" + more

    def seq(d):
        s, e, _, alt = edit(d)
        return g1[:s - S1] + alt + g1[e - S1:]
    return region, g1, g2, edit, seq


def by_size(rows):
    return {len(r["variant"]["alt"]) - len(r["variant"]["ref"]): (r["value"], r["reason_code"]) for r in rows}


@pytest.mark.parametrize("unit,n", [("A", 14), ("CA", 6), ("CAG", 4)])
@pytest.mark.parametrize("have", [4, 2, 3, -2])
def test_only_the_repeat_length_that_was_read_is_called(unit, n, have):
    region, g1, g2, edit, seq = repeat_world(unit, n)
    _, _, rows = run(export([edit(2)], [edit(4)]), sample([seq(have), g1], [g2, g2]), region=region)
    got = by_size(rows)
    for d in (2, 4):   # with 3 the donor has an allele that the panel lacks, so neither may be called present
        assert (got[d * len(unit)][0] == "present") == (have == d)
    if have == 4:
        assert got[2 * len(unit)] == (None, "similar_allele_seen")


def test_a_repeat_longer_than_k_gets_no_call():
    region, g1, g2, edit, seq = repeat_world("A", 23)   # 23 + 2 bases and EDGE = 3 on each side need k = 31
    call = lambda d, **kw: by_size(run(export([edit(d)]), sample([seq(d), g1], [g2, g2]), region=region, **kw)[2])[d]  # noqa: E731
    assert call(2) == ("present", "gene_resolved")
    assert call(3) == (None, "repeat_longer_than_k")
    assert call(3, rule=dataclasses.replace(RULE, k=41)) == ("present", "gene_resolved")


def test_part_of_a_replacement_is_not_the_replacement():
    p = S1 + NEAR
    both = (p, p + 2, R[p:p + 2], other(R[p]) + other(R[p + 1]))
    got, _, rows = run(export([both]), sample([change(G1, NEAR), G1], [G2, G2]))
    assert [r["value"] for r in rows] == [None] and rows[0]["reason_code"] == "similar_allele_seen"


def test_a_long_insertion_is_called_and_flagged_and_its_near_twin_is_not():
    p = S1 + NEAR
    ins = rs(300); twin = change(ins, 150)
    calls = [[(p, p, "", x)] for x in (ins, twin)]
    _, _, rows = run(export(*calls), sample([G1[:NEAR] + ins + G1[NEAR:], G1], [G2, G2]))
    got = {r["variant"]["alt"]: r for r in rows}
    ins, twin = (ce.places(R, p, p, x, S1)[0][2] for x in (ins, twin))   # rows name the first of the equal places
    assert got[ins]["value"] == "present" and got[twin]["value"] is None
    assert all("allele_not_spanned" in r["qc_flags"] and r["endpoint"] == "smn.sv" for r in rows)


@pytest.mark.parametrize("size,out", [(20, 20), (49, 49), (50, 50), (60, 60), (55, 5), (5, 55)])
def test_the_longer_allele_decides_between_small_and_structural(size, out):
    p = S1 + NEAR
    ref, new = R[p:p + size], rs(out)
    new = other(ref[0]) + new[1:-1] + other(ref[-1])
    _, _, rows = run(export([(p, p + size, ref, new)]), sample([G1[:NEAR] + new + G1[NEAR + size:], G1], [G2, G2]))
    assert [(r["value"], r["endpoint"]) for r in rows] == [("present", "smn.sv" if max(size, out) >= 50 else "smn.small_variant")]


def test_a_deletion_next_to_a_run_is_not_read_from_a_shorter_run():
    """TAGG and a run of A: the panel loses GA on SMN1, the donor loses one A of the matching run on SMN2."""
    g1 = G1[:NEAR] + "CTAGG" + "A" * 14 + "TAC" + G1[NEAR + 22:]
    g2 = change(g1, *[i for i in PSV if not NEAR <= i < NEAR + 22])
    region = R[:S1] + g1 + R[S1 + L:S2] + g2 + R[S2 + L:]
    ga, one = (S1 + NEAR + 3, S1 + NEAR + 6, "GGA", "G"), (S2 + NEAR + 5, S2 + NEAR + 7, "AA", "A")
    ex = export([ga, one])
    lost_a, lost_ga = g2[:NEAR + 5] + g2[NEAR + 6:], g1[:NEAR + 4] + g1[NEAR + 6:]
    present = lambda *s: {len(r["variant"]["ref"]) for r in run(ex, sample(*s), region=region)[2] if r["value"] == "present"}  # noqa: E731
    assert present([g1, g1], [lost_a, g2]) == {1}
    assert present([lost_ga, g1], [g2, g2]) == {2}


def test_small_alleles_at_one_place_rarely_share_evidence():
    """Each small change in a stretch with a run, against a donor who has only another one of them."""
    left, mid, right = rs(60), "CTAGG" + "A" * 12 + "TAC", rs(60)
    ref, alleles = left + mid + right, {}
    for p in range(60, 60 + len(mid)):
        for d in (1, 2, 3):
            alleles.setdefault(ref[:p] + ref[p + d:], ce.Event(ref[:p], ref[p:p + d], "", ref[p + d:]))
        for b in "ACGT":
            alleles.setdefault(ref[:p] + b + ref[p:], ce.Event(ref[:p], "", b, ref[p:]))
            alleles.setdefault(ref[:p] + b + ref[p + 1:], ce.Event(ref[:p], ref[p], b, ref[p + 1:]))
    alleles.pop(ref)
    base, seen, shared = ce.kmers(ref, 31), {h: ce.kmers(h, 31) for h in alleles}, 0
    for h, ev in alleles.items():
        own = ce.telling_kmers(ev, 31)[0] - base
        assert own and own <= seen[h]
        shared += sum(o != h and bool(own & seen[o]) for o in alleles)
    assert shared < 0.01 * len(alleles) ** 2   # what is left: C put into a run of A, against an A changed to C there


# ---- one change, one row (the pilot stopped here on 23 December 2026) ----

def beside_a_gap():
    """SMN2 has 5 bases that SMN1 lacks, and a panel copy of SMN2 lacks the base after them: no place on SMN1."""
    g2 = G2[:NEAR] + "ACGTA" + G2[NEAR:]
    region = R[:S2] + g2 + R[S2 + L:]
    p = S2 + NEAR + 2
    return region, [GENES[0], ce.Gene("SMN2", S2, S2 + L + 5, "+")], export([(p, p + 1, region[p], "")])


def test_a_change_read_on_two_genes_that_has_a_place_on_one_gives_one_row():
    region, genes, ex = beside_a_gap()
    both = ce.Assignment(True, ("SMN1", "SMN2"), None, (), "variant_on_several_genes", {"SMN1": 5, "SMN2": 5}, {}, ())
    one = dataclasses.replace(both, paralogs=("SMN1",))
    for a, want, flag in ((both, ("SMN2", "variant_on_several_genes"), "also_on_a_gene_without_position"),
                          (one, (None, "no_position_on_assigned_gene"), "phase_not_established")):
        rows = ce.readout(region, "chr5", START, genes, ex, (), RULE, ROW, answer=lambda f: (a, {}, {}))[0]
        assert [(r["copy_key"], r["reason_code"]) for r in rows] == [want] and flag in rows[0]["qc_flags"]


def test_equal_places_in_a_repeat_are_one_change_with_all_their_evidence():
    g1 = G1[:NEAR] + "GAAAAAAC" + G1[NEAR + 8:]
    region = R[:S1] + g1 + R[S1 + L:]
    p = S1 + NEAR + 1
    ex = export([(p, p + 1, "A", "")], [(p + 4, p + 5, "A", "")])
    copies, units, _ = ce.panel_hypotheses(region, GENES, ex, RULE.k)
    fams = ce.families(region, GENES, units)
    assert len(units) == 2 and len(fams) == 1 and fams[0]["at"]["SMN1"] == (p, p + 1, "") and len(fams[0]["events"]) >= 2
    have = g1[:NEAR + 1] + g1[NEAR + 2:]
    _, _, rows = run(ex, sample([have, g1], [G2, G2]), region=region)
    assert [(r["copy_key"], r["value"], r["variant"]["start"]) for r in rows] == [("SMN1", "present", START + p)]
    single = ce.families(region, GENES, ce.panel_hypotheses(region, GENES, export([(p, p + 1, "A", "")]), RULE.k)[1])
    assert single[0]["at"] == fams[0]["at"]   # the second record adds evidence and no other place


def test_every_answer_the_reads_could_give_passes_the_checks():
    region, genes, ex = beside_a_gap()
    more = export([snv(S1, NEAR), snv(S1, FAR)], [snv(S2, NEAR), snv(S1, PSV[3])])
    for reg, gs, e in ((region, genes, ex), (R, GENES, more)):
        tried, problems, _ = ce.outcomes(reg, "chr5", START, gs, e, RULE, ROW, controls=(CONTROL,))
        assert tried == 10 and problems == []


def test_places_are_equal_and_complete():
    s = "GATATATC"
    for a, b, alt, n in ((3, 5, "", 5), (5, 7, "", 5), (7, 7, "AT", 7), (4, 4, "TA", 7), (3, 4, "G", 1)):
        got = ce.places(s, a, b, alt)
        assert len(got) == n and {s[:x] + z + s[y:] for x, y, z in got} == {s[:a] + alt + s[b:]}
    assert ce.places(s, 5, 7, "")[0][:2] == (1, 3) and ce.places(s, 5, 7, "", 3)[0][0] == 3


# ---- naming panel copies by what follows them ----

own = random.Random(34)   # apart from `rnd`, so that the sequences of the tests above stay what they were
seq_of = lambda n: "".join(own.choice("ACGT") for _ in range(n))  # noqa: E731
FL = 1000
F1 = seq_of(FL); FSV = list(range(25, FL, 50)); F2 = change(F1, *FSV)   # the two flanks differ at 20 places
NR = seq_of(1000) + G1 + F1 + seq_of(1000) + G2 + F2 + seq_of(1000)
N1, N2 = 1000, 1000 + L + FL + 1000
NGENES = [ce.Gene("SMN1", N1, N1 + L, "+"), ce.Gene("SMN2", N2, N2 + L, "+")]


def named(ex, **kw):
    return ce.panel_hypotheses(NR, NGENES, ex, 31, name_flank=FL, **kw)


def carries(at, old, new):
    """The calls that turn `old`, written at `at`, into `new` of the same length."""
    return [(at + i, at + i + 1, a, b) for i, (a, b) in enumerate(zip(old, new)) if a != b]


SWAP = carries(N2, G2 + F2, change(G1, NEAR) + F1)   # an SMN1 copy with one change of its own, in SMN2's window


def test_a_copy_is_named_by_what_follows_it_and_its_changes_are_written_on_that_gene():
    copies, units, stats = named(export(SWAP))
    assert stats["copies_by_window_and_name"] == {"SMN1": {"SMN1": 2}, "SMN2": {"SMN1": 1, "SMN2": 1}}
    assert set(units) == {("SMN1", N1 + NEAR, N1 + NEAR + 1, other(G1[NEAR]))}   # not the bases that tell the genes apart
    assert sorted((c.paralog, c.seq) for c in copies) == sorted([("SMN1", G1), ("SMN1", change(G1, NEAR)), ("SMN2", G2)])
    copies, units, stats = ce.panel_hypotheses(NR, NGENES, export(SWAP), 31)   # by place, as elsewhere
    assert len(units) >= 20 and "copies_by_window_and_name" not in stats


def test_two_copies_of_one_haplotype_with_one_name_leave_the_other_gene_its_markers():
    """The panel haplotype has two SMN1 copies. Named by place, SMN1's sequence counts as SMN2's too and marks nothing."""
    reads = sample([G1, change(G1, NEAR)], [G2])
    ex = export(SWAP, SWAP)
    got, report, _ = run(ex, reads, NGENES, NR, name_flank=FL)
    assert got[(N1 + NEAR, "SMN1")][:4] == ("called", "present", 1, "gene_resolved") and not any(x == "SMN2" for _, x in got)
    assert report["gene_depth"]["SMN1"]["copies"] == 2 and report["gene_depth"]["SMN2"]["copies"] == 1
    got, report, _ = run(ex, reads, NGENES, NR)
    assert (N1 + NEAR, "SMN1") not in got or report["genes_without_a_marker"]


def test_a_copy_without_a_name_marks_no_gene_and_its_change_is_still_seen():
    """It is SMN1's sequence, so nothing marks SMN1 any more: its reads get no gene rather than a false one."""
    ex = export(SWAP)
    ex[("P", "1")]["missing"] = [(N2 + L, N2 + L + FL)]
    copies, units, stats = named(ex)
    assert stats["copies_by_window_and_name"]["SMN2"] == {"SMN2": 1, "unnamed": 1}
    lost = next(c for c in copies if c.paralog is None)
    assert lost.key == "unnamed.0" and lost.seq == change(G1, NEAR)
    m = ce.Markers(copies, 31, 0.9)
    assert not ce.kmers(lost.seq, 31) & set(m.genes) and set(m.genes.values()) == {"SMN2"}
    tried, problems, panel = ce.outcomes(NR, "chr5", START, NGENES, ex, RULE, ROW, name_flank=FL)
    assert not problems and panel["kmers_that_mark"]["SMN2"] > 0
    assert panel["kmers_that_mark"]["SMN1"] == 0 < panel["kmers_that_mark_without_the_veto"]["SMN1"]   # what the veto costs
    got, _, _ = run(ex, sample([G1, change(G1, NEAR)], [G2, G2]), NGENES, NR, name_flank=FL)
    here = [v for (p, copy), v in got.items() if p in (N1 + NEAR, N2 + NEAR) and v[1] == "present"]
    assert here and all(copy is None or copy == "SMN1" for (p, copy), v in got.items() if v[1] == "present")


def test_without_the_veto_a_copy_without_a_name_costs_no_marker_and_what_rests_on_it_is_counted():
    ex = export(SWAP)
    ex[("P", "1")]["missing"] = [(N2 + L, N2 + L + FL)]
    reads = sample([G1, change(G1, NEAR)], [G2, G2])
    got, report, _ = run(ex, reads, NGENES, NR, name_flank=FL, veto=False)
    assert got[(N1 + NEAR, "SMN1")][:4] == ("called", "present", 1, "gene_resolved")
    assert report["changes_placed_only_with_markers_an_unnamed_copy_has"] == 1   # the unnamed copy is SMN1's sequence
    # the unnamed copy's changes touch every base that tells the genes apart, so no k-mer is left to count copies with
    assert report["gene_depth"]["SMN1"]["copies"] is None
    _, report, _ = run(export(SWAP), reads, NGENES, NR, name_flank=FL, veto=False)   # every copy has a name
    assert report["changes_placed_only_with_markers_an_unnamed_copy_has"] == 0


@pytest.mark.parametrize("known, name", [(9, "unnamed"), (10, "SMN1")])
def test_only_bases_the_export_knows_count_for_the_name(known, name):
    ex = export(SWAP)
    ex[("P", "1")]["missing"] = [(N2 + L + FSV[known] - 10, N2 + L + FL)]
    assert named(ex)[2]["copies_by_window_and_name"]["SMN2"] == {"SMN2": 1, name: 1}


def test_a_copy_written_on_the_other_gene_keeps_its_sequence():
    r = random.Random(5)
    for _ in range(30):   # genes that also differ by insertions and deletions, copies with changes and open stretches
        a = "".join(r.choice("ACGT") for _ in range(3000)); b = a
        for i in sorted(r.sample(range(100, 2900, 40), 25), reverse=True):
            b = b[:i] + r.choice(["", "ACG", "TTTTTTT", other(b[i])]) + b[i + r.choice([1, 1, 4]):]
        region = "G" * 50 + a + "C" * 50 + b + "T" * 50
        g, h = ce.Gene("SMN1", 50, 3050, "+"), ce.Gene("SMN2", 3100, 3100 + len(b), "+")
        calls = [(50 + i, 50 + i + n, a[i:i + n], x) for i in sorted(r.sample(range(60, 2900, 50), 12))
                 for n, x in [r.choice([(1, other(a[i])), (0, "GATTACA"), (6, "")])]]
        lo = r.randrange(200, 2500); gaps = r.choice([[], [[50 + lo, 50 + lo + r.choice([1, 40, 300])]]])
        calls = [c for c in calls if not any(c[0] < y and x < c[1] for x, y in gaps)]
        seq = lambda s, e, cs, gs: heldout.compose(region, s, e, sorted(  # noqa: E731
            cs + [(x, y, "", "N") for x, y in gs], key=lambda c: c[:2]))
        was, now = seq(g.start, g.end, calls, gaps)[0], ce.on_gene(region, g, h, calls, gaps)
        got, _, skipped = seq(h.start, h.end, *now[:2])
        assert not skipped and not now[2] and got.count("N") == len(gaps)
        parts = list(zip(got.split("N"), was.split("N")))
        assert parts[0][1].startswith(parts[0][0]) and parts[-1][1].endswith(parts[-1][0])
        assert all(len(y) - len(x) < 60 for x, y in parts) and (gaps or got == was)


@pytest.mark.parametrize("gap", [(999, 1000), (1000, 1001), (999, 1001)])
def test_an_unknown_base_beside_a_deletion_opens_the_deleted_bases_once(gap):
    r = random.Random(3)
    rs = lambda n: "".join(r.choice("ACGT") for _ in range(n))  # noqa: E731
    one = rs(1000) + "ACC" + rs(997)
    two = one[:1000] + one[1003:]   # what GRCh38 has on SMN2, and a copy named SMN1 carries there
    region = "G" * 50 + one + "C" * 50 + two + "T" * 50
    g, h = ce.Gene("SMN2", 2100, 4097, "+"), ce.Gene("SMN1", 50, 2050, "+")
    calls, gaps, unread = ce.on_gene(region, g, h, [], [[2100 + x for x in gap]])
    assert not calls and not unread and all(50 + 995 <= a <= b <= 50 + 1006 for a, b in gaps)
    got, _, skipped = heldout.compose(region, 50, 2050, [(a, b, region[a:b], "N" * (b - a)) for a, b in gaps])
    assert not skipped and len(got) == 2000 and got.count("N") >= 4 and "N" in got[1000:1003]


def test_an_unknown_end_inside_extra_bases_never_turns_round():
    r = random.Random(4)
    one = "".join(r.choice("ACGT") for _ in range(2000)); two = one[:1000] + "TTTTTTTTTT" + one[1000:]
    region = one + two
    for a in range(995, 1012):
        for b in range(a + 1, 1015):
            _, gaps, _ = ce.on_gene(region, ce.Gene("SMN2", 2000, 4010, "+"), ce.Gene("SMN1", 0, 2000, "+"), [], [[2000 + a, 2000 + b]])
            assert gaps and all(x <= y for x, y in gaps) and gaps[-1][1] - gaps[0][0] <= b - a + 10


def test_both_commands_name_smn_copies_by_the_rule_of_the_locus(world, tmp_path, monkeypatch):
    d, _, _ = world
    monkeypatch.setitem(ce.NAMED_BY_FLANK, "SMN", 500)
    cli(d, tmp_path / "o")
    report = json.loads((tmp_path / "o/matched.json").read_text())["readout"]
    assert all(sum(x["panel"]["copies_by_window_and_name"]["SMN2"].values()) == 2 for x in report.values())
    given = {}
    monkeypatch.setattr(ce, "outcomes", lambda *a, **kw: given.update(kw) or (1, [], {}))
    with pytest.raises(SystemExit):
        arms.main(["outcomes", "--source", str(d / "in.fa"), "--exports", str(d / "ex/exports.json"), "--genes", str(d / "genes.tsv"),
                   "--rule", str(d / "rule.json"), "--out", str(tmp_path / "x.json")])
    assert given["name_flank"] == 500


def test_naming_needs_the_sequence_past_the_genes():
    with pytest.raises(ValueError, match="past their ends"):
        ce.panel_hypotheses(NR, NGENES, export([]), 31, name_flank=5000)
