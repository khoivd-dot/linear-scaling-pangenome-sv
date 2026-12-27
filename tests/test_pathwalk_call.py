"""Frontier E1: pathwalk_call.py calls each haplotype path against GRCh38 by colinear chaining.

Tiny hand-made GFAs; expected records are worked out by hand from the node sequences.
The reference path GRCh38#0#chr1:1000-1100 starts at 1000, so POS = 1000 + 0-based offset + 1.
"""
import json
import os
import random
import sys

import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
import pathwalk_call  # noqa: E402

REF = "GRCh38#0#chr1:1000-1100"


def gfa(tmp_path, segs, paths):
    lines = ["H\tVN:Z:1.0"] + [f"S\t{n}\t{s}" for n, s in segs.items()]
    edges = set()
    for steps in paths.values():
        st = steps.split(",")
        edges.update(zip(st, st[1:]))
    lines += [f"L\t{a[:-1]}\t{a[-1]}\t{b[:-1]}\t{b[-1]}\t0M" for a, b in sorted(edges)]
    lines += [f"P\t{n}\t{s}\t*" for n, s in paths.items()]
    p = tmp_path / "g.gfa"
    p.write_text("\n".join(lines) + "\n")
    return str(p)


def call(tmp_path, segs, paths, *args):
    out = tmp_path / "out.vcf"
    pathwalk_call.main([gfa(tmp_path, segs, paths), str(out), *args])
    head = [l for l in out.read_text().splitlines() if l.startswith("#CHROM")][0].split("\t")
    body = [l.split("\t") for l in out.read_text().splitlines() if not l.startswith("#")]
    return head[9:], [f[:2] + f[3:5] + f[9:] for f in body]


SEGS = {"1": "ACGTACGT", "2": "A", "3": "G", "4": "TTGCATGC"}


def test_snp_bubble_phased_per_sample(tmp_path):
    samples, recs = call(tmp_path, SEGS, {
        REF: "1+,2+,4+", "S1#1#c": "1+,3+,4+", "S1#2#c": "1+,2+,4+", "S2#1#c": "1+,2+,4+", "S2#2#c": "1+,3+,4+"})
    assert samples == ["S1", "S2"]
    assert recs == [["chr1", "1009", "A", "G", "1|0", "0|1"]]


def test_insertion(tmp_path):
    _, recs = call(tmp_path, dict(SEGS, **{"5": "CCC"}), {REF: "1+,4+", "S1#1#c": "1+,5+,4+", "S1#2#c": "1+,4+"})
    assert recs == [["chr1", "1008", "T", "TCCC", "1|0"]]


def test_deletion_is_left_aligned(tmp_path):
    # R = ACGTACGT GT TTGCATGC; deleting the GT at offsets 8-9 equals deleting offsets 6-7 (anchor C at 5)
    _, recs = call(tmp_path, dict(SEGS, **{"6": "GT"}), {REF: "1+,6+,4+", "S1#1#c": "1+,4+", "S1#2#c": "1+,4+"})
    assert recs == [["chr1", "1006", "CGT", "C", "1|1"]]


LOOP = {"1": "AAAAC", "2": "GATTACA", "3": "C", "4": "T", "5": "CCTGG", "6": "TTTTG", "7": "GGGAA"}


def test_looping_reference_places_variant_in_second_copy(tmp_path):
    # GRCh38 walks the collapsed paralog (nodes 2, 3, 5) twice: copy A at offsets 5-18, copy B at 23-36.
    # The haplotype's C>T is in copy B (offset 30, POS 1031); the first reference visit of node 3 is 1013.
    # vg deconstruct on this graph reports the whole loop as one site (POS 6) and gives the nested
    # C>T site no genotype (CONFLICT), so the call survives only if that loop-sized site is kept.
    _, recs = call(tmp_path, LOOP, {REF: "1+,2+,3+,5+,6+,2+,3+,5+,7+", "S1#1#c": "1+,2+,3+,5+,6+,2+,4+,5+,7+"})
    assert recs == [["chr1", "1031", "C", "T", "1|."]]


def test_refill_reads_a_collapsed_reference_tail_from_the_haplotype(tmp_path):
    # GRCh38 ends by re-walking copy A (offsets 23-36); the haplotype passes those nodes once, then a
    # private node. Plain: only copy A's C>T (1013). --refill-ends: copy B's (1031) too.
    paths = {REF: "1+,2+,3+,5+,6+,2+,3+,5+", "S1#1#c": "1+,2+,4+,5+,6+,7+"}
    assert call(tmp_path, LOOP, paths)[1] == [["chr1", "1013", "C", "T", "1|."]]
    assert call(tmp_path, LOOP, paths, "--refill-ends")[1] == [["chr1", "1013", "C", "T", "1|."],
                                                                ["chr1", "1031", "C", "T", "1|."]]


def test_chain_stays_colinear_when_a_segment_moves(tmp_path):
    # R = u1 X u2 u3, H = u1 u2 X u3: the heavier colinear chain u1 u2 u3 gives X deleted after u1
    # and inserted after u2; following H's order back to R's X would drop u2 instead.
    segs = {"u1": "GGGGA", "X": "CTCTAG", "u2": "TTCATTCATC", "u3": "AAGGT"}
    _, recs = call(tmp_path, segs, {REF: "u1+,X+,u2+,u3+", "S1#1#c": "u1+,u2+,X+,u3+"})
    assert recs == [["chr1", "1005", "ACTCTAG", "A", "1|."], ["chr1", "1021", "C", "CCTCTAG", "1|."]]


def test_reverse_oriented_haplotype_path(tmp_path):
    # the same haplotype as the SNP test, stored on the other strand
    _, recs = call(tmp_path, SEGS, {REF: "1+,2+,4+", "S1#1#c": "4-,3-,1-", "S1#2#c": "1+,2+,4+"})
    assert recs == [["chr1", "1009", "A", "G", "1|0"]]


def test_long_insertion_is_one_sequence_resolved_record(tmp_path):
    ins = "ACGGTC" * 10  # 60 bp ending in C, so it cannot shift left past the anchor T
    _, recs = call(tmp_path, dict(SEGS, **{"5": ins}), {REF: "1+,4+", "S1#1#c": "1+,5+,4+", "S1#2#c": "1+,4+"})
    assert recs == [["chr1", "1008", "T", "T" + ins, "1|0"]]


def test_large_interval_goes_through_mappy(tmp_path):
    pytest.importorskip("mappy")
    rnd = random.Random(7)
    X = "".join(rnd.choice("ACGT") for _ in range(1500))
    snp = "A" if X[50] != "A" else "C"
    ins = "".join(rnd.choice("ACGT") for _ in range(59)) + ("G" if X[1449] != "G" else "T")
    Y = X[:50] + snp + X[51:1450] + ins + X[1450:]
    segs = {"1": "ACGTACGTACGTACGTACGT", "X": X, "Y": Y, "4": "TTGCATGC"}
    _, recs = call(tmp_path, segs, {REF: "1+,X+,4+", "S1#1#c": "1+,Y+,4+"})
    # SNP at offset 20 + 50, insertion after offset 20 + 1449 (its last base differs from the anchor)
    assert recs == [["chr1", "1071", X[50], snp, "1|."], ["chr1", "2470", X[1449], X[1449] + ins, "1|."]]


def test_inverted_block_is_called_in_place(tmp_path):
    # SMN (E1b): every haplotype carries GRCh38's ~141 kb SERF1B-SMN2 block inverted. The haplotype walks the
    # block's nodes in reverse, so they give no anchors; mappy's only hit across the gap is on the reverse
    # strand. The SNP inside the inverted block belongs at its GRCh38 position, not in one replacement record.
    pytest.importorskip("mappy")
    rnd = random.Random(11)
    rs = lambda n: "".join(rnd.choice("ACGT") for _ in range(n))  # noqa: E731
    segs = {"1": rs(2000), "a": rs(700), "s": "A", "t": "G", "b": rs(799), "4": rs(2000)}
    _, recs = call(tmp_path, segs, {REF: "1+,a+,s+,b+,4+", "S1#1#c": "1+,b-,t-,a-,4+"})
    assert recs == [["chr1", "3701", "A", "G", "1|."]]


def test_stitched_reference_without_range_takes_region_start(tmp_path):
    # the overlap-aware stitch names the reference GRCh38#0#chr1 (no subrange), so the offset must be given
    paths = {"GRCh38#0#chr1": "1+,2+,4+", "S1#1#c": "1+,3+,4+", "S1#2#c": "1+,2+,4+"}
    _, recs = call(tmp_path, SEGS, paths, "--region-start", "1000")
    assert recs == [["chr1", "1009", "A", "G", "1|0"]]


def test_reference_without_range_or_region_start_is_refused(tmp_path):
    # writing offset-0 positions scored nothing for E3 arm C (FRONTIER_E3.md, Deviations 1)
    with pytest.raises(SystemExit, match="region-start"):
        call(tmp_path, SEGS, {"GRCh38#0#chr1": "1+,2+,4+", "S1#1#c": "1+,3+,4+"})


def test_region_start_must_agree_with_a_ranged_reference(tmp_path):
    _, recs = call(tmp_path, SEGS, {REF: "1+,2+,4+", "S1#1#c": "1+,3+,4+"}, "--region-start", "1000")
    assert recs == [["chr1", "1009", "A", "G", "1|."]]
    with pytest.raises(SystemExit, match="region-start"):
        call(tmp_path, SEGS, {REF: "1+,2+,4+", "S1#1#c": "1+,3+,4+"}, "--region-start", "2000")


def test_calls_on_an_overlap_aware_stitched_graph_land_on_grch38(tmp_path):
    # two chunks of chr21:1000-1100 stitched as the Tier 4 chunked arms are; S1#1 carries a SNP at chr21:1071
    sys.path.insert(0, ROOT)
    from pipeline.merge.gfa import GfaGraph, Header, Path, Segment
    from pipeline.merge.merge_graphs import overlap_aware_stitch
    ref = "ACGTTGCAAGCT" * 9   # 108 bp; the region uses the first 100
    hap = ref[:70] + ("A" if ref[70] != "A" else "C") + ref[71:]

    def chunk(cid, lo, hi, cuts):   # shared nodes between cuts; the SNP base is its own node when cuts hold 70, 71
        g = GfaGraph(); g.headers.append(Header("1.1"))
        bounds = [lo] + cuts + [hi]
        rsteps, hsteps = [], []
        for i, (a, b) in enumerate(zip(bounds, bounds[1:])):
            if ref[a:b] == hap[a:b]:
                g.segments[f"{cid}_{i}"] = Segment(f"{cid}_{i}", ref[a:b]); rsteps.append(f"{cid}_{i}+"); hsteps.append(f"{cid}_{i}+")
            else:
                for tag, seq, st in (("r", ref, rsteps), ("h", hap, hsteps)):
                    g.segments[f"{cid}_{i}{tag}"] = Segment(f"{cid}_{i}{tag}", seq[a:b]); st.append(f"{cid}_{i}{tag}+")
        for name, st in ((f"GRCh38#0#chr21:{1000 + lo}-{1000 + hi}", rsteps), (f"S1#1#ctg:{lo}-{hi}", hsteps)):
            g.paths[name] = Path(name, st)
        return cid, g

    merged, br = overlap_aware_stitch([chunk("chunk_0001", 0, 60, []), chunk("chunk_0002", 40, 100, [70, 71])])
    assert [b["status"] for b in br] == ["PASS"] and "GRCh38#0#chr21" in merged.paths
    p = tmp_path / "stitched.gfa"; merged.write_gfa(str(p))
    out = tmp_path / "out.vcf"
    pathwalk_call.main([str(p), str(out), "--region-start", "1000"])
    body = [l.split("\t") for l in out.read_text().splitlines() if not l.startswith("#")]
    assert [f[:2] + f[3:5] for f in body] == [["chr21", "1071", ref[70], hap[70]]]


def test_guide_example_runs_as_written(tmp_path):
    guide = open(os.path.join(ROOT, "docs", "methods", "PATHWALK_GUIDE.md")).read()
    graph, records = [b.split("```")[0] for b in guide.split("```text\n")[1:]]
    src, out = tmp_path / "example.gfa", tmp_path / "example.vcf"
    src.write_text(graph)
    pathwalk_call.main([str(src), str(out)])
    assert [x for x in out.read_text().splitlines() if x[0] != "#"] == records.splitlines()


def test_audit_counts_visits_like_the_filter(tmp_path):
    """Node 2 is crossed three times forward and three times reverse: under a limit of 5 the filter keeps it, over 2 it does not."""
    gfa = tmp_path / "a.gfa"
    steps = "1+,2+,2-,2+,2-,2+,2-,3+"
    gfa.write_text("S\t1\tACGTACGTAC\nS\t2\tGATTACAGG\nS\t3\tCCTTGGAACC\n"
                   f"P\tGRCh38#0#chr1:0-74\t{steps}\t*\nP\tS#1#c\t{steps}\t*\n")
    for limit, n in ((5, 0), (2, 1)):
        out = tmp_path / "a.json"
        pathwalk_call.main([str(gfa), str(tmp_path / "a.vcf"), "--audit", str(out), "--max-ref-visits", str(limit)])
        assert json.load(open(out))["counts"]["reference_nodes_over_max_visits"] == n


def test_missing_outside_what_was_compared(tmp_path, capsys):
    """The second haplotype starts behind node 2, so nobody looked at its first bases. Only its 0 there changes."""
    segs = {"1": "ACGTACGTAC", "2": "T", "3": "G", "4": "CCATGGATCC", "5": "A", "6": "C", "7": "GGATTACAGG"}
    paths = {REF: "1+,2+,4+,5+,7+", "S#1#a": "1+,3+,4+,6+,7+", "S#2#b": "4+,5+,7+"}
    plain = call(tmp_path, segs, paths)
    assert plain[1] == [["chr1", "1011", "T", "G", "1|0"], ["chr1", "1022", "A", "C", "1|0"]]
    assert "1 of 2 haplotypes, 11 bases in all. A 0 there means not looked at" in capsys.readouterr().err
    assert call(tmp_path, segs, paths, "--missing-outside")[1] == [["chr1", "1011", "T", "G", "1|."], ["chr1", "1022", "A", "C", "1|0"]]
    assert capsys.readouterr().err.rstrip().endswith("1 of 2 haplotypes, 11 bases in all")


def test_a_record_at_the_edge_is_outside(tmp_path):
    """The deletion begins one base before the second haplotype does."""
    segs = {"1": "ACGTACGTAG", "2": "C", "3": "CATT", "4": "GGATTACAGG"}
    paths = {REF: "1+,2+,3+,4+", "S#1#a": "1+,2+,4+", "S#2#b": "3+,4+"}
    assert call(tmp_path, segs, paths, "--missing-outside")[1] == [["chr1", "1011", "CCATT", "C", "1|."]]


def test_stretches_that_touch_are_one():
    assert pathwalk_call.merged([(5, 9), (0, 5), (12, 14), (6, 8)]) == [[0, 9], [12, 14]]
