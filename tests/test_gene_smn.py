"""Gene benchmark B04: SMN specialist adapters and rules. Every sample, count and read here is invented."""
import csv
import gzip
import json
import os
import sys

import pytest

FRONTIER = os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier")
sys.path.insert(0, FRONTIER)
from gene_benchmark import schema, smn  # noqa: E402

TSV_HEAD = ("Sample isSMA isCarrier SMN1_CN SMN2_CN SMN2delta7-8_CN Total_CN_raw Full_length_CN_raw g.27134T>G_CN "
            "SMN1_CN_raw").split()
BED_HEAD = ("#chrom start end locus sample agCN_filter agCN agCN_qual psCN_filter psCN psCN_qual info "
            "homologous_regions").split()


def native(smn1=2, smn2=1, partial=1, total=4.03, full=2.97, info="PASS:Majority", mad=0.05, depth=34.0):
    return {"SMN1": smn1, "SMN2": smn2, "SMN2delta78": partial, "Total_CN_raw": total, "Full_length_CN_raw": full,
            "Info": info, "Coverage_MAD": mad, "Median_depth": depth, "isSMA": smn1 == 0, "isCarrier": smn1 == 1}


def run_json(tmp_path, calls, samples=None):
    p = tmp_path / "out.json"
    p.write_text(json.dumps(calls))
    rows = smn.parse_smncopynumbercaller(p, samples or {k: f"spec_{k}" for k in calls}, "r1")
    return {(r["specimen_key"], r["endpoint"]): r for r in rows}


def one(tmp_path, **kw):
    rows = run_json(tmp_path, {"a": native(**kw)})
    return rows["spec_a", "smn.gene_cn"], rows["spec_a", "smn.block_dosage"]


def cn(x, y, z):
    return dict(zip(smn.GENES, (x, y, z)))


def bed(tmp_path, *segments, name="res.samples.bed"):
    """Each segment is a dict over a good exon 1-8 line of sample a with SMN1 as the main region."""
    base = dict(zip(BED_HEAD, ["chr5", "70925000", "70953100", "SMN1", "a", "PASS", "4", "60.00", "PASS", "3,1", "50,45",
                               "n_psvs=9", "chr5:70049581-70077680:+"]))
    text = "## parascopy cn\n## Parascopy v1.19.2\n" + "\t".join(BED_HEAD) + "\n"
    text += "".join("\t".join(str(v) for v in dict(base, **s).values()) + "\n" for s in segments)
    p = tmp_path / name
    p.write_bytes(gzip.compress(text.encode()) if name.endswith(".gz") else text.encode())
    return p


def run_bed(tmp_path, *segments, **kw):
    rows = {r["endpoint"]: r for r in smn.parse_parascopy(bed(tmp_path, *segments, **kw), {"a": "spec_a"}, "r1")}
    return rows["smn.gene_cn"], rows["smn.block_dosage"]


# ---- SMNCopyNumberCaller ----
def test_counts_dosage_and_unreported_endpoints_stay_separate(tmp_path):
    rows = run_json(tmp_path, {"a": native()})
    assert {e for _, e in rows} == set(smn.ENDPOINTS) == {e for e in schema.ENDPOINTS if e.startswith("smn.")}
    g, d = rows["spec_a", "smn.gene_cn"], rows["spec_a", "smn.block_dosage"]
    assert (g["status"], g["resolution"], g["value"], g["reason_code"]) == ("called", "resolved", cn(2, 1, 1), None)
    assert d["value"] == {"exon1_6": 4.03, "exon7_8": 2.97}   # the measurement, not a rounded count
    for e in ("smn.phase", "smn.small_variant", "smn.sv"):    # SMN1 = 1 or 2 is never turned into a carrier configuration
        assert (rows["spec_a", e]["status"], rows["spec_a", e]["value"]) == ("unsupported", None)
    assert all(r["copy_key"] is None for r in rows.values())
    assert {r["endpoint"]: r["status"] for r in smn.execution_rows(rows.values())}["smn.phase"] == "unsupported"


@pytest.mark.parametrize("info,reason", [("Ambiguous", "sites_ambiguous"), ("SpliceDisagree", "splice_site_disagrees")])
def test_open_components_stay_open(tmp_path, info, reason):
    g, d = one(tmp_path, smn1=None, smn2=None, info=info)
    assert (g["status"], g["resolution"], g["value"], g["reason_code"]) == ("called", "partial", cn(None, None, 1), reason)
    assert d["status"] == "called" and d["resolution"] == "resolved"


def test_no_call_and_range(tmp_path):
    g, _ = one(tmp_path, smn1=None, smn2=None, partial=None, info="FLCNnoCall")
    assert (g["status"], g["value"], g["reason_code"]) == ("no_call", None, "exon7_8_depth_no_call")
    g, _ = one(tmp_path, smn1=0, smn2="3-4", partial=None, info="FLCNnoCall", full=3.5)
    assert (g["value"], g["resolution"]) == (cn(0, None, None), "partial")
    assert g["alternatives"] == [cn(0, 3, None), cn(0, 4, None)]
    g, _ = one(tmp_path, partial=None)
    assert (g["value"], g["reason_code"]) == (cn(2, 1, None), "exon1_6_depth_no_call")


def test_quality_flags_travel_with_the_call(tmp_path):
    g, d = one(tmp_path, mad=0.12, depth=22.0)
    assert g["status"] == "called" and g["qc_flags"] == d["qc_flags"] == ["uneven_coverage", "below_documented_depth"]
    assert one(tmp_path, mad=float("nan"))[0]["qc_flags"] == ["uneven_coverage"]


def test_silent_cap_on_full_length_count_is_flagged(tmp_path):
    # depth says 2 copies over exons 1-6 and 3 over exons 7-8; the caller reports 2 full copies and 0 partial
    g, _ = one(tmp_path, smn1=1, smn2=1, partial=0, total=2.1, full=2.9)
    assert g["reason_code"] == "count_differs_from_depth"


def test_dropped_sample_fails_and_unknown_sample_stops(tmp_path):
    rows = run_json(tmp_path, {"a": native()}, {"a": "spec_a", "b": "spec_b"})
    assert rows["spec_b", "smn.gene_cn"]["status"] == rows["spec_b", "smn.block_dosage"]["status"] == "failed"
    assert rows["spec_b", "smn.phase"]["status"] == "unsupported"
    with pytest.raises(ValueError, match="not in SAMPLES"):
        run_json(tmp_path, {"a": native(), "x": native()}, {"a": "spec_a"})
    with pytest.raises(ValueError, match="same specimen_key"):
        run_json(tmp_path, {"a": native()}, {"a": "s", "b": "s"})


def test_malformed_native_output_stops(tmp_path):
    p = tmp_path / "dup.json"
    p.write_text('{"a": %s, "a": %s}' % ((json.dumps(native()),) * 2))
    with pytest.raises(ValueError, match="duplicate key"):
        smn.parse_smncopynumbercaller(p, {"a": "s"}, "r1")
    for kw, match in ((dict(smn1=-1), "copy number"), (dict(smn1=True), "copy number"), (dict(info="New"), "unknown Info"),
                      (dict(total=float("inf")), "finite")):
        with pytest.raises(ValueError, match=match):
            one(tmp_path, **kw)
    with pytest.raises(ValueError, match="lacks"):
        run_json(tmp_path, {"a": {"SMN1": 2}})


def test_tsv_gives_the_same_values_without_qc(tmp_path):
    p = tmp_path / "out.tsv"
    lines = [["a", "False", "False", "2", "1", "1", "4.03", "2.97", "0", "1.9,2.1"],
             ["b", "True", "False", "0", "3-4", "None", "4.4", "3.5", "None", "0.0,0.0"],
             ["c", "None", "None", "None", "None", "None", "3.4", "2.5", "None", "1.0,1.6"]]
    p.write_text("\n".join("\t".join(x) for x in [TSV_HEAD] + lines) + "\n")
    rows = {(r["specimen_key"], r["endpoint"]): r
            for r in smn.parse_smncopynumbercaller(p, {k: k for k in "abc"}, "r1")}
    a, b, c = (rows[k, "smn.gene_cn"] for k in "abc")
    assert a["value"] == cn(2, 1, 1) and a["qc_flags"] == ["qc_not_reported"]
    assert rows["a", "smn.block_dosage"]["value"] == {"exon1_6": 4.03, "exon7_8": 2.97}
    assert b["alternatives"] == [cn(0, 3, None), cn(0, 4, None)]
    assert c["status"] == "no_call" and c["reason_code"] == "reason_not_reported"
    p.write_text("\n".join("\t".join(x) for x in [TSV_HEAD, lines[0], lines[0]]) + "\n")
    with pytest.raises(ValueError, match="duplicate sample"):
        smn.parse_smncopynumbercaller(p, {"a": "a"}, "r1")


# ---- Parascopy ----
def test_parascopy_maps_counts_by_gene_not_by_column(tmp_path):
    g, d = run_bed(tmp_path, {}, name="res.samples.bed.gz")
    assert (g["value"], g["resolution"], g["reason_code"]) == (cn(3, 1, None), "partial", "partial_copies_not_reported")
    assert (d["value"], d["resolution"]) == ({"exon1_6": 4, "exon7_8": 4}, "resolved")
    flipped = {"start": 70049580, "end": 70077680, "homologous_regions": "chr5:70925001-70953100:+"}
    assert run_bed(tmp_path, flipped)[0]["value"] == cn(1, 3, None)   # main region on SMN2: the first value is SMN2's


def test_parascopy_block_boundary_and_gaps(tmp_path):
    left, right = {"end": 70948000, "agCN": 5, "psCN": "3,2"}, {"start": 70948000, "agCN": 4, "psCN": "3,1"}
    g, d = run_bed(tmp_path, right, left)
    assert d["value"] == {"exon1_6": 5, "exon7_8": 4} and g["value"] == cn(3, 1, None)
    _, d = run_bed(tmp_path, right)
    assert (d["value"], d["reason_code"]) == ({"exon1_6": None, "exon7_8": 4}, "exons_not_covered")
    hole = [{"end": 70951950}, {"start": 70951960}]   # 10 bases of exon 7 have no line
    assert run_bed(tmp_path, *hole)[1]["value"] == {"exon1_6": 4, "exon7_8": None}
    split = 70952000   # a change of count between exons 7 and 8
    g, d = run_bed(tmp_path, {"end": split}, {"start": split, "agCN": 3, "psCN": "2,1"})
    assert d["value"] == {"exon1_6": 4, "exon7_8": None} and "segments_disagree" in d["reason_code"]
    assert g["value"] == cn(None, 1, None)


@pytest.mark.parametrize("change,reason", [
    ({"agCN_filter": "Unknown"}, "aggregate_filter"), ({"agCN": ">8"}, "aggregate_not_a_count"),
    ({"agCN_qual": "12.00"}, "aggregate_low_quality"), ({"homologous_regions": "*"}, "copies_outside_smn1_smn2"),
    ({"homologous_regions": "chr5:70049581-70077680:+,chr5_alt:1-900:+", "psCN": "2,1,1", "psCN_qual": "50,50,50"},
     "copies_outside_smn1_smn2")])
def test_parascopy_aggregate_no_calls(tmp_path, change, reason):
    g, d = run_bed(tmp_path, change)
    assert g["status"] == d["status"] == "no_call" and d["value"] is None and reason in d["reason_code"]


def test_parascopy_total_can_stand_without_gene_counts(tmp_path):
    for change in ({"psCN": "?,?", "psCN_qual": "0,0"}, {"psCN_filter": "NoReliable"}, {"psCN_qual": "5,5"}):
        g, d = run_bed(tmp_path, change)
        assert d["status"] == "called" and g["status"] == "no_call" and g["reason_code"].startswith("gene_cn_uncertain")
    g, _ = run_bed(tmp_path, {"psCN_qual": "50,5"})
    assert g["value"] == cn(3, None, None)


def test_parascopy_wrong_build_stops(tmp_path):
    with pytest.raises(ValueError, match="GRCh38"):
        run_bed(tmp_path, {"start": 70220000, "end": 70249000})   # the GRCh37 place of SMN1


# ---- Paraphase ----
def hifi(tmp_path, name="p.json", **kw):
    call = {"genome_depth": 31.0, "failed_for_coverage": False, "two_copy_haplotypes": [],
            "region_specific_info": {"smn1_cn": 2, "smn2_cn": 1, "smn_del78_cn": 1}}
    p = tmp_path / name
    p.write_text(json.dumps({"smn1": dict(call, **kw)}))
    return p


def run_hifi(tmp_path, **kw):
    return {r["endpoint"]: r for r in smn.parse_paraphase({"s": hifi(tmp_path, **kw)}, "r1")}


def test_paraphase_counts_never_claim_a_location_or_a_dosage(tmp_path):
    rows = run_hifi(tmp_path)
    g = rows["smn.gene_cn"]
    assert (g["value"], g["resolution"], g["qc_flags"], g["copy_key"]) == (cn(2, 1, 1), "resolved", None, None)
    assert all(rows[e]["status"] == "unsupported" for e in smn.ENDPOINTS if e != "smn.gene_cn")


def test_paraphase_open_counts_and_flags(tmp_path):
    g = run_hifi(tmp_path, region_specific_info={"smn1_cn": None, "smn2_cn": 2, "smn_del78_cn": 0})["smn.gene_cn"]
    assert (g["value"], g["resolution"], g["reason_code"]) == (cn(None, 2, 0), "partial", "one_or_two_copies")
    g = run_hifi(tmp_path, genome_depth=12.0, two_copy_haplotypes=["smn1_smn1hap1"])["smn.gene_cn"]
    assert g["qc_flags"] == ["below_documented_depth", "identical_copies_inferred_from_depth"]
    assert run_hifi(tmp_path, genome_depth=None)["smn.gene_cn"]["qc_flags"] == ["qc_not_reported"]
    g = run_hifi(tmp_path, failed_for_coverage=True, region_specific_info={})["smn.gene_cn"]
    assert (g["status"], g["reason_code"]) == ("no_call", "region_coverage_too_low")


def test_paraphase_missing_output_fails(tmp_path):
    empty = tmp_path / "empty.json"
    empty.write_text("{}")
    rows = smn.parse_paraphase({"a": None, "b": empty, "c": hifi(tmp_path)}, "r1")
    assert [r["status"] for r in rows if r["endpoint"] == "smn.gene_cn"] == ["failed", "failed", "called"]


# ---- rules ----
def test_swapped_counts_share_a_total_and_still_differ():
    truth, swap, part = cn(1, 3, 0), cn(3, 1, 0), cn(1, 2, 1)
    assert smn.expected_blocks(truth, True) == smn.expected_blocks(swap, True) == {"exon1_6": 4, "exon7_8": 4}
    assert schema.canonical("smn.gene_cn", truth) != schema.canonical("smn.gene_cn", swap)
    assert smn.expected_blocks(part, True) == {"exon1_6": 4, "exon7_8": 3}   # a partial copy is not a full one
    assert smn.expected_blocks(truth, False) is None and smn.expected_blocks(cn(1, None, 0), True) is None


def test_gray_zone_ignores_the_prediction():
    assert [smn.whole_copies(x, 0.25) for x in (2.25, 2.26, 2.74, 2.75, 0.0)] == [2, None, None, 3, 0]
    for bad in ((float("nan"), 0.25), (float("inf"), 0.25), (-1, 0.25), (2.0, 0.5), (2.0, 0)):
        with pytest.raises(ValueError):
            smn.whole_copies(*bad)


def mol(flank=(), marker=None):
    return {"flank": flank, "marker": marker}


def test_marker_never_places_a_variant():
    r = smn.place_variant({f"m{i}": mol(marker="C") for i in range(9)}, 2)
    assert (r["copy_key"], r["copy_level"], r["reason_code"], r["exon7_marker"]) == (None, "none", "marker_only", "C")
    assert smn.place_variant({"m1": mol()}, 1)["reason_code"] == "no_distinguishing_evidence"


def test_flank_places_and_reports_conversion():
    ok = smn.place_variant({"m1": mol(["SMN1"], "C"), "m2": mol(["SMN1"])}, 2)
    assert (ok["copy_key"], ok["copy_level"], ok["reason_code"]) == ("SMN1", "paralog", None)
    moved = smn.place_variant({"m1": mol(["SMN1"], "T"), "m2": mol(["SMN1"], "T")}, 2)
    assert (moved["copy_key"], moved["exon7_marker"], moved["reason_code"]) == ("SMN1", "T", "marker_disagrees_with_flank")


def test_weak_or_conflicting_flanks_stay_unresolved():
    assert smn.place_variant({"m1": mol(["SMN1"], "C")}, 2)["reason_code"] == "too_few_molecules"
    for m in ({"m1": mol(["SMN1"]), "m2": mol(["SMN2"]), "m3": mol(["SMN1"])}, {"m1": mol(["SMN1", "SMN2"])}):
        r = smn.place_variant(m, 1)
        assert (r["copy_key"], r["reason_code"]) == (None, "conflicting_flanks")
    with pytest.raises(ValueError):
        smn.place_variant({"m1": mol(["SMN3"])}, 1)


# ---- capability table ----
def test_capability_table_matches_the_adapters(tmp_path):
    with open(os.path.join(FRONTIER, "gene_benchmark", "smn_capabilities.csv"), newline="") as fh:
        table = {(r["method"], r["endpoint"]): r for r in csv.DictReader(fh)}
    assert {m for m, _ in table} <= set(schema.ARMS) and {e for _, e in table} <= set(smn.ENDPOINTS)
    p = tmp_path / "out.json"
    p.write_text(json.dumps({"a": native()}))
    rows = smn.parse_smncopynumbercaller(p, {"a": "s"}, "r1") + smn.parse_parascopy(bed(tmp_path, {}), {"a": "s"}, "r1")
    rows += smn.parse_paraphase({"s": hifi(tmp_path)}, "r1")
    assert {(r["arm"], r["endpoint"]) for r in rows} == set(table)
    for r in rows:
        supported = table[r["arm"], r["endpoint"]]["supported"]
        assert (r["status"] == "unsupported") == (supported in ("no", "not built")), (r["arm"], r["endpoint"])
