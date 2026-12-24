"""either_gene.py on made-up sequence: one unit per change over both genes, and what an arm's panel lets it find."""
import json
import os
import random
import sys

import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
from gene_benchmark import arms, either_gene, score  # noqa: E402

FLIP = {"A": "C", "C": "A", "G": "T", "T": "G"}
E = "smn.small_variant"


def change(s, *places):
    for i in places:
        s = s[:i] + FLIP[s[i]] + s[i + 1:]
    return s


@pytest.fixture(scope="module")
def world():
    rnd = random.Random(11)
    seq = lambda n: "".join(rnd.choice("ACGT") for _ in range(n))  # noqa: E731
    g1 = seq(3000); g2 = change(g1, 1500)          # the genes differ at 1500 only
    left, after1, between, end = seq(2000), seq(10500), seq(1000), seq(2000)
    after2 = change(after1, *range(125, 10000, 250))
    at = {"SMN1": len(left), "SMN2": len(left + g1 + after1 + between)}
    return dict(R=left + g1 + after1 + between + g2 + after2 + end, at=at, genes={"SMN1": g1, "SMN2": g2},
                around={"SMN1": (left, after1), "SMN2": (between, after2)})


def windows(w):
    return [dict(window_key="SMN", copy_key=g, contig="chr5", start=1000 + w["at"][g], strand="+", sequence=s,
                 blocks=[[0, 0, 3000]]) for g, s in w["genes"].items()]


def ref_row(w, gene, i, **kw):
    b = w["genes"][gene][i]
    v = dict(build="GRCh38", contig="chr5", start=1000 + w["at"][gene] + i, end=1001 + w["at"][gene] + i, ref=b, alt=FLIP[b], strand="+")
    return dict(dict(specimen_key="s1", locus="SMN", endpoint=E, unit_key=f"{gene}.{i}", resolution="resolved", value="present",
                     variant=v, copy_key=gene, copy_level="physical_copy", dose=1, phase_set="p", haplotypes=["1.1"]), **kw)


def call(w, gene, i, named=True):
    r = ref_row(w, gene, i)
    return dict(specimen_key="s1", locus="SMN", endpoint=E, prediction_key=f"{gene}.{i}", status="called", value="present",
                variant=r["variant"], copy_key=gene if named else None, dose=None, phase_set=None, haplotypes=None,
                resolution="resolved" if named else "partial", qc_flags=None)


def test_a_change_on_both_genes_is_one_unit_and_gene_names_do_not_matter(world):
    w = world
    (wins,) = score.load_windows(windows(w)).values()
    differ = either_gene.differing(wins)
    assert differ == {"SMN1": {1500}, "SMN2": {1500}}
    rows = [ref_row(w, "SMN1", 500), ref_row(w, "SMN2", 500), ref_row(w, "SMN2", 900), ref_row(w, "SMN2", 1500),
            ref_row(w, "SMN1", 2000), ref_row(w, "SMN2", 2000, resolution="out_of_scope", value=None)]
    ref = either_gene.units(wins, differ, rows)
    assert sorted(r["unit_key"] for r in ref if r["value"]) == ["SMN1.500", "SMN2.900"]
    assert either_gene.left_out(wins, differ, rows) == 1
    s1, s2 = (1000 + w["at"][g] for g in ("SMN1", "SMN2"))
    mask = either_gene.open_on_both(wins, [["chr5", s1, s1 + 3000], ["chr5", s2, s2 + 2500]])
    assert mask == [["chr5", s1, s1 + 2500]]
    # found on the other gene's place, under a wrong name; called twice; one false, one outside the mask, one left out
    calls = [call(w, "SMN2", 500), call(w, "SMN1", 500), call(w, "SMN1", 900, False), call(w, "SMN1", 100), call(w, "SMN2", 2800),
             call(w, "SMN1", 1500), call(w, "SMN1", 2000)]
    found, truth, other, left = either_gene.compare(wins, differ, ref, mask, calls)
    assert found == truth == {"SMN1.500", "SMN2.900"} and left == 1
    assert other == {"false_call": 1, "unverified_call": 1, "out_of_scope": 1}


def test_reach_counts_what_only_one_panel_has(world, tmp_path):
    pytest.importorskip("mappy")   # the readout lays the two genes on each other with it
    w = world
    R, at = w["R"], w["at"]
    (tmp_path / "in.fa").write_text(f">GRCh38#0#chr5:1000-{1000 + len(R)}\n{R}\n" + "".join(f">{s}#{h}#c\n{R}\n" for s in "pq" for h in (1, 2)))
    (tmp_path / "genes.tsv").write_text("".join(f"{g}\tchr5\t{1000 + a}\t{1000 + a + 3000}\t+\n" for g, a in at.items()))
    ref = tmp_path / "ref"; ref.mkdir()

    def panel(name, places):   # places in SMN1 that one panel haplotype changes
        d = tmp_path / name; d.mkdir()
        meta = {"source_sha256": arms.sha256(tmp_path / "in.fa"), "arms": {}}
        for arm, changed in places.items():
            p = d / f"{arm}.vcf"
            p.write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tp\tq\n" + "".join(
                f"chr5\t{1001 + at['SMN1'] + i}\t.\t{R[at['SMN1'] + i]}\t{FLIP[R[at['SMN1'] + i]]}\t.\t.\t.\tGT\t1|0\t0|0\n" for i in changed))
            meta["arms"][arm] = {"vcf": p.name, "covered": None, "tools": arms.PRESETS[arm]["tools"], "vcf_sha256": arms.sha256(p),
                                 "covered_sha256": None, "graph_sha256": "g" if arms.PRESETS[arm]["uses_graph"] else None}
        (d / "exports.json").write_text(json.dumps(meta))
        return str(d / "exports.json")
    build = [panel("x", {"A": [400], "B": [400, 800, 2200], "C": [400, 800], "D": [400, 800, 2200]}), panel("keep", {"A": [400, 800]})]
    dump = lambda name, rows: (ref / f"{name}.jsonl").write_text("".join(json.dumps(r) + "\n" for r in rows))  # noqa: E731
    dump("windows_SMN", windows(w)); dump("cohort", [{"specimen_key": "s1"}, {"specimen_key": "s2"}])
    # the person has the panel's changes on SMN2, and one that no panel has; the second person has none
    dump("reference_SMN", [ref_row(w, "SMN2", i) for i in (400, 800, 2200, 2600)])
    dump("masks_SMN", [dict(specimen_key=s, endpoint=E, intervals=[["chr5", 1000 + a, 4000 + a] for a in at.values()]) for s in ("s1", "s2")])
    whole = {g: w["around"][g][0][-500:] + s + w["around"][g][1][:500] for g, s in w["genes"].items()}
    dump("copies_SMN", [dict(specimen_key="s1", sequence=whole["SMN1"]), dict(specimen_key="s1", sequence=change(whole["SMN2"], 900, 1300, 2700, 3100)),
                        dict(specimen_key="s2", sequence=whole["SMN1"])])
    main = lambda *a: either_gene.main([str(x) for x in a])  # noqa: E731
    main("units", ref, tmp_path / "n.json")
    assert json.loads((tmp_path / "n.json").read_text()) == [0, 4]
    main("reach", ref, tmp_path / "in.fa", tmp_path / "genes.tsv", tmp_path / "o.json", "--build", *build, "--build", *build, "--jobs", 2)
    o = json.loads((tmp_path / "o.json").read_text())
    assert (o["people"], o["people_with_a_unit"], o["units"], o["builds"]) == (2, 1, 4, 2)
    assert {a: o["arms"][a]["k31m3"]["build2"]["found"] for a in o["arms"]} == {"A": 0.25, "A-keep": 0.5, "B": 0.75, "C": 0.5, "D": 0.75}
    assert all(not r["build1"]["other_claims"] for a in o["arms"].values() for r in a.values())
    pair = {k: v["largest_only_first"] for k, v in o["pairs"].items()}
    assert pair["B against A"] == 0.5 and pair["B against A-keep"] == 0.25 and o["pairs"]["B against A"]["rules"]["k51m2"]["only_second"] == 0
    assert "s1" not in json.dumps(o)


@pytest.mark.parametrize("a, keep, people, gain, need, result", [
    (0.06, 0.06, 8, 0.04, 0.05, "possible"), (0.06, 0.06, 8, 0.07, 0.07, "stop"), (0.09, 0.03, 8, 0.05, 0.05, "stop"),
    (0.04, 0.09, 8, 0.05, 0.05, "stop"), (0.9, 0.9, 8, None, 1.0, "stop"), (0.09, 0.09, 4, 0.05, 0.05, "too_few_people")])
def test_the_stop_rule(a, keep, people, gain, need, result):
    reach = {"people_with_a_unit": people, "pairs": {f"B against {y}": {"largest_only_first": x} for y, x in (("A", a), ("A-keep", keep))}}
    v = either_gene.verdict(reach, {"smallest_detectable_gain": [{"families": 59, "gain": gain}, {"families": 50, "gain": 0.01}]})
    assert (v["needed"], v["result"], v["families"]) == (need, result, 59)
