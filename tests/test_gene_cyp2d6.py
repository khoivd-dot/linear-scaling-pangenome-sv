"""CYP2D6 specialist module. All records are synthetic: copy-number patterns come from published tables, no sample is named."""
import json
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier"))
from gene_benchmark import cyp2d6 as c, schema  # noqa: E402


def rec(genotype="*1/*2", consensus="2,2,2,2,2", exon9=2, group="cn2", flt="PASS", info="unique_match", **kw):
    r = dict(Coverage_MAD=0.05, Median_depth=35, Total_CN=4, Spacer_CN=2, Total_CN_raw=4.0, Spacer_CN_raw=2.0,
             Variants_called=None, CNV_group=group, Genotype=genotype, Filter=flt, Raw_star_allele=[], Call_info=info,
             Exon9_CN=exon9, CNV_consensus=consensus, d67_snp_call=None, d67_snp_raw=None, Variant_raw_count=None)
    return dict(r, **kw)


def cyrius(record, name="a"):
    pred, ex, _ = c.cyrius_tables(json.dumps({name: record}), {"a": "s1"}, "r")
    return {p["endpoint"].split(".")[1]: p for p in pred}


def cn(row):
    return tuple(row["value"][s] for s in c.SEGMENTS)


def aldy(*majors, name="a"):
    """A .aldy file; an empty Major is Aldy's homozygous deletion, which prints no rows."""
    out = "#Sample\tGene\tSolutionID\tMajor\tMinor\tCopy\tAllele\n"
    for i, m in enumerate(majors, 1):
        out += f"#Solution {i}: {m and '*x'}; gene=CYP2D6\n" + (f"{name}\tCYP2D6\t{i}\t{m}\tx\t0\tx\n" if m else "")
    pred, _, _ = c.aldy_tables({"a": out}, {"a": "s1"}, "r")
    return {p["endpoint"].split(".")[1]: p for p in pred}


# ---- locus and dictionary ----
def test_locus_segments_lie_inside_their_genes_and_the_interval():
    iv = c.LOCUS["interval"]
    for seg in c.SEGMENTS:
        for gene, (a, b) in c.LOCUS["segments"][seg].items():
            g = c.LOCUS["genes"][gene]
            assert iv["start"] < g["start"] <= a < b <= g["end"] < iv["end"]
    five_to_three = [c.LOCUS["segments"][s]["CYP2D6"][0] for s in c.SEGMENTS]
    assert five_to_three == sorted(five_to_three, reverse=True)   # minus-strand gene


def test_table_names_are_unambiguous_and_retired_numbers_have_a_target():
    owner = {}
    for star, row in c.STARS.items():
        assert row["current"] in c.STARS
        for s in set(row["signatures"].split("|")) - {"-"}:
            assert owner.setdefault(s, star) == star
    assert c.STARS["36"]["kind"] == c.STARS["4.013"]["kind"] == c.STARS["141"]["kind"] == c.EXON9
    assert c.STARS["4"]["kind"] == c.D6 and c.core("4.031") == "4.013" and c.core("4.021") == "4"


def test_left_align_moves_an_indel_to_its_leftmost_position():
    assert c.left_align(5, "A", "", "GCAAAAT") == (2, "A", "")
    assert c.left_align(3, "CAG", "CTG", "GGGCAGT") == (4, "A", "T")


def test_name_copy_reports_ambiguity_and_novel_combinations():
    assert c.name_copy([])["candidates"] == ["*1"]
    g1846a, p34s = (42128944, "C", "T"), (42130691, "G", "A")   # splice defect of *4; 100C>T
    assert c.name_copy([(42127855, "T", "G")])["candidates"] == ["*7"]
    assert c.name_copy([(42127855, "T", "G"), (42128241, "T", "")])["candidates"] == []        # not in PharmVar
    assert c.name_copy([(42100000, "A", "G")]) == {"candidates": ["*1"], "other_variants": ["42100000:A>G"]}
    assert set(c.name_copy([], unknown=["42127855:T>G"])["candidates"]) == {"*1", "*7"}
    assert "*4" in c.name_copy([g1846a, p34s, (42126610, "C", "G")])["candidates"]
    with pytest.raises(ValueError, match="outside the catalogue"):
        c.name_copy([], unknown=["1:A>C"])


def test_copy_kind_needs_every_segment():
    o = lambda *v: dict(zip(c.SEGMENTS + ("downstream",), v))  # noqa: E731
    d6, d7 = "CYP2D6", "CYP2D7"
    assert c.copy_kind(o(d6, d6, d6, d6, d6)) == c.D6
    assert c.copy_kind(o(d6, d6, d6, d7, d7)) == c.D67
    assert c.copy_kind(o(d6, d6, d6, d7, d6)) == c.D6          # embedded conversion
    assert c.copy_kind(o(d7, d6, d6, d6, d6)) == c.D76
    assert c.copy_kind(o(d6, None, d6, d6, d6)) is None
    assert c.copy_kind(o(d6, d7, d6, d6, d6)) is None


# ---- what may and may not be equal ----
def test_homologs_may_swap_but_tandem_order_and_the_duplicated_allele_may_not():
    row = cyrius(rec("*1/*36+*10", "2,2,3,3,3", 2, "exon9hyb"))["diplotype"]
    lv = lambda t: c.levels(row, t)  # noqa: E731
    assert lv([["*36", "*10"], ["*1"]]) == {"exact": True, "copies": True, "structure": None, "in_options": True}
    assert lv([["*1"], ["*10", "*36"]])["exact"] is False and lv([["*1"], ["*10", "*36"]])["copies"] is True
    dup = cyrius(rec("*1x2/*4", "2,3,3,3,3", 3, "cn3"))["diplotype"]
    other = c.levels(dup, [["*1"], ["*4", "*4"]])               # the opposite allele is duplicated
    assert other["exact"] is False and other["copies"] is False and other["structure"] is True


def test_deletion_against_duplication_shows_in_exact_but_not_in_copies():
    row = cyrius(rec("*1/*1"))["diplotype"]
    assert c.levels(row, [["*5"], ["*1", "*1"]]) == {"exact": False, "copies": True, "structure": False, "in_options": False}


# ---- Cyrius ----
@pytest.mark.parametrize("genotype,consensus,exon9,group,want", [   # published patterns: 5'UTR, intron 2, intron 6, exon 9
    ("*1/*36+*10", "2,2,3,3,3", 2, "exon9hyb", (3, 3, 3, 2)),
    ("*1/*36x2+*10", "2,2,4,4,4", 2, "exon9hyb_exon9hyb", (4, 4, 4, 2)),
    ("*13+*2/*1", "2,3,3,3,2", 3, "dup_star13intron1", (2, 3, 3, 3)),
    ("*2x2/*4", "2,3,3,3,3", 3, "cn3", (3, 3, 3, 3))])
def test_cyrius_region_copy_number(genotype, consensus, exon9, group, want):
    out = cyrius(rec(genotype, consensus, exon9, group))
    assert cn(out["region_cn"]) == want and out["region_cn"]["resolution"] == "resolved"
    assert out["diplotype"]["resolution"] == "partial" and "arrangement_by_convention" in out["diplotype"]["qc_flags"]


def test_cyrius_structure_of_hybrids():
    assert cyrius(rec("*1/*36+*10", "2,2,3,3,3", 2, "exon9hyb"))["structure"]["value"] == [[c.D6], [c.D67, c.D6]]
    conv = cyrius(rec("*1/*36", "2,2,2,2,2", 1, "cn2"))["structure"]
    assert conv["value"] == [[c.D6], [c.D6]] and conv["resolution"] == "resolved"        # conversion, no extra copy
    mixed = cyrius(rec("*36/*36+*10", "2,2,3,3,3", 1, "exon9hyb"))["structure"]
    assert mixed["value"] is None and mixed["resolution"] == "unresolved" and len(mixed["alternatives"]) > 1
    blind = cyrius(rec("*1/*36+*10", "2,2,3,3,3", 2, "exon9hyb", Spacer_CN=None))["structure"]
    assert len(blind["alternatives"]) == 2
    assert cyrius(rec("*5/*68+*4", "2,1,1,1,2", 1, "star5_star68"))["structure"]["value"] == [["deletion"], [c.D67, c.D6]]


def test_cyrius_alternatives_and_unassigned_copies_stay_visible():
    two = cyrius(rec("*1/*46;*43/*45", flt="More_than_one_possible_genotype", info="more_than_one_match"))["diplotype"]
    assert two["value"] is None and two["alternatives"] == [[["*1"], ["*46"]], [["*43"], ["*45"]]]
    un = cyrius(rec("*1_*2_*4", "2,3,3,3,3", 3, "cn3", "Not_assigned_to_haplotypes"))["diplotype"]
    assert un["value"] is None and un["resolution"] == "unresolved"
    assert c.levels(un, [["*4", "*1"], ["*2"]]) == {"exact": None, "copies": None, "structure": None, "in_options": True}
    drop = cyrius(rec("*1/*4", info="pick_common_allele", Raw_star_allele=["*1_*4", "*10_*74"]))["diplotype"]
    assert drop["value"] == [["*1"], ["*4"]] and drop["alternatives"] == [[["*10"], ["*74"]]]
    assert drop["resolution"] == "partial" and "rarer_alternatives_dropped_by_tool" in drop["qc_flags"]


def test_cyrius_no_call_keeps_the_copy_number_it_measured():
    out = cyrius(rec(None, "2,4,None,4,4", 4, "cn4", None, "no_match"))
    assert out["region_cn"]["value"]["intron6"] is None and out["region_cn"]["resolution"] == "partial"
    assert (out["diplotype"]["status"], out["diplotype"]["reason_code"]) == ("no_call", "no_star_match")
    none = cyrius(rec(None, None, None, None, None, None, Total_CN=None))
    assert {r["status"] for r in none.values()} == {"no_call"}


def test_cyrius_low_quality_is_flagged_and_an_unstated_retirement_is_not_applied():
    assert "uneven_coverage" in cyrius(rec(Coverage_MAD=0.2))["region_cn"]["qc_flags"]
    assert "LowQ_high_CN" in cyrius(rec("*1x3/*2x3", "2,6,6,6,6", 6, "cn6", "LowQ_high_CN"))["diplotype"]["qc_flags"]
    r = cyrius(rec("*1/*57", exon9=1))["diplotype"]
    assert r["alternatives"] == [[["*1"], ["*57"]], [["*1"], ["*36"]]] and "unmapped:*57" in r["qc_flags"]


@pytest.mark.parametrize("genotype", ["*1", "*1/*2/*3", "1/2", "*1/", "*1/*999", "*1_*2/*3", "*1x0/*2", ""])
def test_cyrius_malformed_genotype_is_an_error_not_a_no_call(genotype):
    with pytest.raises(ValueError):
        cyrius(rec(genotype))


# ---- denominators ----
def test_missing_duplicate_and_unknown_samples():
    one = json.dumps({"a": rec()})
    pred, ex, _ = c.cyrius_tables(one, {"a": "s1", "b": "s2"}, "r")
    lost = [e for e in ex if e["specimen_key"] == "s2" and e["endpoint"] in c.CALLED]
    assert len(ex) == 10 and {(e["status"], e["reason_code"]) for e in lost} == {("failed", "no_output_record")}
    assert {e["status"] for e in ex if e["endpoint"] in c.NOT_CALLED} == {"unsupported"}
    with pytest.raises(ValueError, match="duplicate key"):
        c.cyrius_tables(one[:-1] + ", " + one[1:], {"a": "s1"}, "r")
    with pytest.raises(ValueError, match="share a specimen_key"):
        c.cyrius_tables(one, {"a": "s1", "b": "s1"}, "r")
    with pytest.raises(ValueError, match="never submitted"):
        cyrius(rec(), name="zz")


def test_replicate_reaches_every_row():
    pred, ex, _ = c.cyrius_tables(json.dumps({"a": rec()}), {"a": "s1", "b": "s2"}, "r", 1)
    assert {r["replicate"] for r in pred + ex} == {1}


# ---- Aldy ----
def test_aldy_solutions():
    one = aldy("*1/*4.021")
    assert one["diplotype"]["value"] == [["*1"], ["*4"]] and one["diplotype"]["resolution"] == "resolved"
    assert cn(one["region_cn"]) == (2, 2, 2, 2) and one["region_cn"]["qc_flags"] == ["derived_from_diplotype"]
    two = aldy("*1/*4+*68", "*2/*4")
    assert two["diplotype"]["value"] is None and len(two["diplotype"]["alternatives"]) == 2
    assert cn(two["region_cn"]) == (None, 2, 2, 2)                 # only the 5' end differs between the solutions
    assert aldy()["diplotype"]["reason_code"] == "no_solution"
    assert aldy("")["diplotype"]["value"] == [["*5"], ["*5"]] and cn(aldy("")["region_cn"]) == (0, 0, 0, 0)


def test_aldy_novel_and_retired_alleles_are_not_folded_into_known_ones():
    new = aldy("*1/*4+rs123")["diplotype"]
    assert new["value"] == [["*1"], ["*4+rs123"]] and "novel_functional_variant" in new["qc_flags"]
    assert c.levels(new, [["*1"], ["*4"]])["exact"] is False
    old = aldy("*1/*78+*2")
    assert old["diplotype"]["value"] == [["*1"], ["*13", "*2"]] and "renamed:*78" in old["diplotype"]["qc_flags"]
    assert old["structure"]["value"] == [[c.D6], [c.D76, c.D6]] and cn(old["region_cn"]) == (2, 2, 3, 3)


def test_aldy_bad_files():
    head = "#Sample\tGene\tSolutionID\tMajor\tMinor\tCopy\tAllele\n#Solution 1: *1; gene=CYP2D6\n"
    with pytest.raises(ValueError, match="truncated"):
        c.parse_aldy(head)
    with pytest.raises(ValueError, match="malformed"):
        c.parse_aldy(head + "a\tCYP2C19\t1\t*1/*2\tx\t0\tx\n")
    with pytest.raises(ValueError, match="another sample"):
        aldy("*1/*2", name="b")


def test_dictionary_gap_names_what_a_tool_can_never_report():
    assert c.dictionary_gap("cyrius", [["*1"], ["*150"]]) == ["*150"]
    assert c.dictionary_gap("aldy", [["*186"], ["*4.013", "*4"]]) == ["*186"]


# ---- private output ----
def test_output_refuses_a_git_checkout_and_never_overwrites(tmp_path):
    tables = c.cyrius_tables(json.dumps({"a": rec()}), {"a": "s1"}, "r")
    c.write_private(str(tmp_path / "out"), *tables)
    rows = [json.loads(x) for x in open(tmp_path / "out" / "prediction.jsonl")]
    native = json.loads(open(tmp_path / "out" / "native.jsonl").read())
    schema.validate_table("prediction", rows)
    assert {r["native_digest"] for r in rows} == {native["native_digest"]} == {c.digest(native["record"])}
    with pytest.raises(FileExistsError):
        c.write_private(str(tmp_path / "out"), *tables)
    (tmp_path / "repo" / ".git").mkdir(parents=True)
    with pytest.raises(SystemExit, match="Git checkout"):
        c.write_private(str(tmp_path / "repo" / "x" / "y"), *tables)
