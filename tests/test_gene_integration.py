"""Gene benchmark B08: made-up donors go from the eligibility screen through the arms and callers to a checked score."""
import dataclasses
import json
import os
import sys

import pytest

sys.path[:0] = [os.path.dirname(__file__), os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier")]
for m in ("arms", "check_results", "cyp2d6", "eligibility", "smn"):
    pytest.importorskip(f"gene_benchmark.{m}")   # they arrive in separate pull requests
import test_gene_readout as syn  # noqa: E402
from gene_benchmark import arms, bundle, check_results, copy_evidence as ce, cyp2d6, eligibility, schema, score, smn  # noqa: E402

world, named_by_place = syn.world, syn.named_by_place
IDS = {"d1": "NA99990", "d2": "NA99991", "panel": "NA99992"}
E = "smn.small_variant"
NATIVE = {"SMN1": 2, "SMN2": 2, "SMN2delta78": 0, "Total_CN_raw": 4.02, "Full_length_CN_raw": 3.98, "Info": "PASS:Majority",
          "Coverage_MAD": 0.05, "Median_depth": 34.0}
CYRIUS = dict(Coverage_MAD=0.05, Median_depth=35, Total_CN=4, Spacer_CN=2, Total_CN_raw=4.0, Spacer_CN_raw=2.0,
              Variants_called=None, CNV_group="cn2", Genotype="*1/*2", Filter="PASS", Raw_star_allele=[],
              Call_info="unique_match", Exon9_CN=2, CNV_consensus="2,2,2,2,2", d67_snp_call=None, d67_snp_raw=None,
              Variant_raw_count=None)


@pytest.fixture(scope="module")
def people():
    """Identity and eligibility rows for two development donors and one panel donor, all checks reviewed."""
    ids = set(IDS.values())
    rosters = dict(main=ids, extra=set(), hprc=ids, lists=set(), smn_get_rm=ids, cyp2d6_get_rm=ids, mlpa_rows=sorted(ids),
                   parascopy=set())
    reviews = [dict(id="*", endpoint="*", check=c, state="pass", evidence="made up", reason="") for c in eligibility.CHECKS]
    units, _ = eligibility.build_units(rosters, {}, reviews=reviews)
    part = {i: "panel" if k == "panel" else "development" for k, i in IDS.items()}
    identity, rows = eligibility.tables(units, rosters, eligibility.alias_map(), {}, b"k" * 32, "r", part)
    return identity, rows, {k: next(r["specimen_key"] for r in identity if r["source_key"] == i) for k, i in IDS.items()}


def protocol(plan, **kw):
    return dict(kw, run_id="r", plan=plan, contrast=["B+", "A+"], partition="development", replicate=0, seed=1, bootstrap=200,
                alpha=0.05, limits=dict.fromkeys(score.LIMITS))


def scored(b):
    report, ledger = score.score(b)
    assert check_results.check(b, json.loads(json.dumps(report)), ledger) == []
    return report, ledger


def truth(s, endpoint, unit="sample", value=None, variant=None, gene=None, dose=None):
    row = {f: None for f in sum(schema.TABLES["reference"], ())}
    return dict(row, schema_version=schema.SCHEMA_VERSION, run_id="r", specimen_key=s, locus=schema.ENDPOINTS[endpoint][0],
                endpoint=endpoint, unit_key=unit, evidence="synthetic", evidence_group="g", resolution="resolved", value=value,
                variant=variant, dose=dose, copy_key=gene, copy_level="paralog" if gene else "none", version="1",
                callable_mask_id="m", **{"class": "positive"})


def test_reads_become_a_checked_score(world, people, tmp_path):
    d, v1, v2 = world
    identity, eligible, key = people
    # A needs docker, so C's records stand in for it here: this tests the hand-over between modules, not arm A
    meta = json.loads((d / "ex/exports.json").read_text())
    for x in meta["arms"].values():
        x.update(vcf=str(d / "ex" / x["vcf"]), covered=x["covered"] and str(d / "ex" / x["covered"]))
    meta["arms"]["A"] = dict(meta["arms"]["C"], tools=arms.PRESETS["A"]["tools"], graph_sha256=meta["arms"]["B"]["graph_sha256"])
    (tmp_path / "exports.json").write_text(json.dumps(meta))
    pred, ex = [], []
    for s in (key["d1"], key["d2"]):
        syn.cli(d, tmp_path / s, "--specimen", s, exports=tmp_path)
        for arm in ("A_plus", "B_plus", "C_plus", "D"):
            for table, kind in ((pred, "predictions"), (ex, "execution")):
                table += [json.loads(x) for x in (tmp_path / s / f"{arm}.{kind}.jsonl").read_text().splitlines()]
    (tmp_path / "smn.json").write_text(json.dumps({"x": NATIVE, "y": NATIVE}))
    tool = smn.parse_smncopynumbercaller(tmp_path / "smn.json", {"x": key["d1"], "y": key["d2"]}, "r")

    region = "".join((d / "in.fa").read_text().split("\n")[1:2])
    genes = arms.read_genes(str(d / "genes.tsv"), "chr5", syn.START, len(region))
    windows = [dict(window_key="w", copy_key=g.name, contig="chr5", start=syn.START + g.start, strand=g.strand,
                    sequence=region[g.start:g.end], blocks=[[0, 0, syn.L]]) for g in genes]
    alt = next(r["variant"] for r in pred if r["arm"] == "D" and r["copy_key"] == "SMN2" and r["value"] == "present")
    snv = next(r["variant"] for r in pred if r["arm"] == "D" and r["copy_key"] == "SMN1" and r["value"] == "present")
    assert (snv["start"], alt["start"]) == (v1, v2)
    refs, masks = [], []
    for s in (key["d1"], key["d2"]):
        refs += [truth(s, E, "u1", "present", snv, "SMN1", 1), truth(s, E, "u2", "present", alt, "SMN2", 1)]
        masks.append(dict(specimen_key=s, endpoint=E, callable_mask_id="m",
                          intervals=[["chr5", w["start"], w["start"] + syn.L] for w in windows]))
    plan = {E: ["A+", "B+", "C+", "D"]}
    b, left = bundle.build(protocol(plan), identity, eligible, windows, masks, refs, pred + tool, ex + smn.execution_rows(tool))
    assert left["prediction.arm_without_this_endpoint"] == 2 and left["prediction.other_endpoint"] == 8
    assert {c["partition"] for c in b["cohort"]} == {"panel", "development"} and len(b["cohort"]) == 3
    report, _ = scored(b)
    got = {a: x["copy_correct"]["num"] for a, x in report["endpoints"][E]["arms"].items()}
    assert got == {"A+": 4, "B+": 2, "C+": 4, "D": 4}   # path-walk splits the second change in two
    flow = eligibility.outcome_flow([key["d1"], key["d2"]], {r["specimen_key"]: r["status"] for r in b["execution"]
                                                             if r["arm"] == "B+"}, [key["d1"], key["d2"]])
    assert flow["returned"] == report["endpoints"][E]["arms"]["B+"]["executions"]["returned"] == 2
    with pytest.raises(ValueError, match="4 not planned"):   # C+ and D ran but the plan does not name them
        score.score(bundle.build(protocol({E: ["A+", "B+"]}), identity, eligible, windows, masks, refs, pred, ex)[0])
    stranger = [dict(r, specimen_key="nobody") for r in pred[:1]]
    with pytest.raises(ValueError, match="no identity row"):
        bundle.build(protocol(plan), identity, eligible, windows, masks, refs, stranger, ex)


def test_specialist_callers_reach_the_score(people, tmp_path):
    identity, eligible, key = people
    two = {"x": key["d1"], "y": key["d2"]}
    (tmp_path / "smn.json").write_text(json.dumps({"x": NATIVE}))   # the caller returned nothing for the second donor
    tool = smn.parse_smncopynumbercaller(tmp_path / "smn.json", two, "r")
    cn = dict(zip(smn.GENES, (2, 2, 0)))
    b, _ = bundle.build(protocol({"smn.gene_cn": ["S:smncopynumbercaller"]}, counted_by="marker"), identity, eligible, [], [],
                        [dict(truth(s, "smn.gene_cn", value=cn), uncertainty="counted_by_marker") for s in two.values()], tool,
                        smn.execution_rows(tool))
    assert scored(b)[0]["endpoints"]["smn.gene_cn"]["arms"]["S:smncopynumbercaller"]["exact"] == {"num": 1, "den": 2, "value": 0.5}
    with pytest.raises(ValueError, match="same way of counting"):
        bundle.build(dict(b["protocol"], counted_by="location"), identity, eligible, [], [], b["reference"], tool, b["execution"])

    pred, ex, _ = cyp2d6.cyrius_tables(json.dumps({"x": CYRIUS, "y": dict(CYRIUS, Genotype="*1/*4")}), two, "r")
    e = "cyp2d6.diplotype"
    dips = {key["d1"]: [["*2"], ["*1"]], key["d2"]: [["*1"], ["*2"]]}
    gap = {e: {"S:cyrius": [s for s, x in dips.items() if cyp2d6.dictionary_gap("cyrius", x)]}}
    b, _ = bundle.build(protocol({e: ["S:cyrius"]}), identity, eligible, [], [],
                        [truth(s, e, value=x) for s, x in dips.items()], pred, ex, cannot_report=gap)
    assert scored(b)[0]["endpoints"][e]["arms"]["S:cyrius"]["exact"] == {"num": 1, "den": 2, "value": 0.5}


def test_endpoints_with_different_donors_need_their_own_bundle(people):
    identity, eligible, key = people
    rows = [dict(r, eligibility="copy_resolved", exclusion_reason="x", loss="excluded_before_enrollment")
            if (r["specimen_key"], r["endpoint"]) == (key["d2"], E) else r for r in eligible]
    with pytest.raises(ValueError, match="one bundle per endpoint"):
        bundle.build(protocol({E: ["B+"], "smn.gene_cn": ["B+"]}), identity, rows, [], [], [], [], [])


@pytest.mark.parametrize("size,out", [(20, 20), (60, 60), (55, 5), (5, 55)])
def test_both_ends_agree_on_what_is_a_small_variant(size, out):
    """The readout names the endpoint and the matcher checks it; a disagreement would stop a whole scoring run."""
    p = syn.S1 + syn.NEAR
    new = syn.rs(out)
    ref = syn.R[p:p + size]
    new = syn.other(ref[0]) + new[1:-1] + syn.other(ref[-1])
    v = syn.G1[:syn.NEAR] + new + syn.G1[syn.NEAR + size:]
    _, _, rows = syn.run(syn.export([(p, p + size, ref, new)]), syn.sample([v, syn.G1], [syn.G2, syn.G2]))
    assert [r["value"] for r in rows] == ["present"]
    assert rows[0]["endpoint"] == ("smn.sv" if max(size, out) >= 50 else "smn.small_variant")


def test_a_longer_run_is_not_read_as_a_shorter_one():
    """The donor has four extra bases in a run of A; the panel also knows a two-base form, which the donor lacks."""
    at = 900
    g1 = syn.G1[:at] + "C" + "A" * 14 + "G" + syn.G1[at + 16:]
    g2 = syn.change(g1, *syn.PSV)
    region = syn.R[:syn.S1] + g1 + syn.R[syn.S1 + syn.L:syn.S2] + g2 + syn.R[syn.S2 + syn.L:]
    more = lambda n: (syn.S1 + at, syn.S1 + at + 1, "C", "C" + "A" * n)  # noqa: E731
    donor = g1[:at + 1] + "A" * 4 + g1[at + 1:]
    _, _, rows = syn.run(syn.export([more(2)], [more(4)]), syn.sample([donor, g1], [g2, g2]), region=region)
    assert {len(r["variant"]["alt"]) for r in rows if r["value"] == "present"} == {4}
