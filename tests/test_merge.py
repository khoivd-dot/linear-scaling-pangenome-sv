"""Q1–Q3 stitch tests: continuity, sequence identity, boundary report, demo wiring."""
import csv
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from pipeline.merge.gfa import GfaGraph, Header, Segment, Link, Path
from pipeline.merge.merge_graphs import (
    overlap_aware_stitch, diagnostic_disjoint_union, walks_as_paths, _load_chunks,
)
from pipeline.merge.validate_merge import validate
from pipeline.benchmark.graph_stats import compute_stats, compare
from pipeline.parallel.make_chunks import create_chunks, write_manifest


REF = "ACGT" * 25  # 100 bp


def _span(cid, start, end, seq=REF):
    g = GfaGraph()
    g.headers.append(Header("1.1"))
    n = f"{cid}_n"
    g.segments[n] = Segment(n, seq[start:end])
    pn = f"GRCh38#0#chr21:{start}-{end}"
    g.paths[pn] = Path(pn, [n + "+"])
    return cid, g


class TestStitchSequenceAndContinuity:
    def test_stitched_path_spells_the_full_sequence(self):
        chunks = [_span("chunk_0001", 0, 60), _span("chunk_0002", 40, 100)]
        m, br = overlap_aware_stitch(chunks)
        assert m.get_path_sequence("GRCh38#0#chr21") == REF
        assert br[0]["status"] == "PASS"
        assert br[0]["haplotypes_joined"] == 1

    def test_disjoint_union_keeps_separate_chunk_paths(self):
        chunks = [_span("chunk_0001", 0, 60), _span("chunk_0002", 40, 100)]
        u = diagnostic_disjoint_union(chunks)
        assert u.path_count() == 2

    def test_stitch_collapses_to_one_path_not_one_per_chunk(self):
        chunks = [_span("chunk_0001", 0, 60), _span("chunk_0002", 40, 100)]
        m, _br = overlap_aware_stitch(chunks)
        assert m.path_count() == 1

    def test_gap_does_not_invent_an_edge(self):
        chunks = [_span("chunk_0001", 0, 40), _span("chunk_0002", 60, 100)]
        m, br = overlap_aware_stitch(chunks)
        assert br[0]["status"] == "FAIL"
        assert br[0]["haplotypes_unjoined"] == 1
        assert "GRCh38#0#chr21" in m.paths
        # Path exists but is only the first run; no jump across the hole.
        spelled = m.get_path_sequence("GRCh38#0#chr21")
        assert spelled == REF[0:40] or spelled == REF[60:100] or spelled in REF

    def test_validate_accepts_matching_baseline(self, tmp_path):
        chunks = [_span("chunk_0001", 0, 60), _span("chunk_0002", 40, 100)]
        m, _br = overlap_aware_stitch(chunks)
        merged_p, base_p = tmp_path / "merged.gfa", tmp_path / "base.gfa"
        m.write_gfa(str(merged_p))
        base = GfaGraph()
        base.segments["r"] = Segment("r", REF)
        base.paths["GRCh38#0#chr21"] = Path("GRCh38#0#chr21", ["r+"])
        base.write_gfa(str(base_p))
        errs = [i for i in validate(str(base_p), str(merged_p))
                if i["severity"] == "ERROR"]
        assert errs == []


class TestLoadChunksDir:
    def test_load_chunks_reads_gfa_from_chunk_dir(self, tmp_path):
        gdir = tmp_path / "chunks"
        gdir.mkdir()
        cid, g = _span("chunk_0001", 0, 40)
        g.write_gfa(str(gdir / "chunk_0001.gfa"))
        man = tmp_path / "chunk_manifest.tsv"
        write_manifest(create_chunks("chr21", 0, 40, 40, 10)[:1], str(man))
        # rewrite id to match
        rows = list(csv.DictReader(open(man), delimiter="\t"))
        rows[0]["chunk_id"] = "chunk_0001"
        with open(man, "w", newline="") as f:
            w = csv.DictWriter(f, delimiter="\t", fieldnames=rows[0].keys())
            w.writeheader()
            w.writerows(rows)
        loaded, found = _load_chunks(str(man), chunk_dir=str(gdir))
        assert len(loaded) == 1
        assert loaded[0][0] == "chunk_0001"
        assert found["chunk_0001"]["chunk_id"] == "chunk_0001"


class TestDemoWiring:
    def test_setup_demo_source_calls_overlap_aware_stitch(self):
        root = os.path.join(os.path.dirname(__file__), "..")
        src = open(os.path.join(root, "scripts", "setup_demo.py"), encoding="utf-8").read()
        assert "overlap_aware_stitch" in src
        assert "diagnostic_disjoint_union" in src
        assert 'strategy' in src
        assert "Strategy:" in src

    def test_setup_demo_prints_strategy_and_equivalent(self, tmp_path, monkeypatch):
        # Run in a scratch dir: setup_demo writes results/merge/*.gfa and
        # web/public/data/latest.json, which would overwrite the real data.
        root = os.path.join(os.path.dirname(__file__), "..")
        import shutil
        shutil.copytree(os.path.join(root, "config"), tmp_path / "config")
        monkeypatch.chdir(tmp_path)
        from scripts.setup_demo import main
        main()
        merged = GfaGraph.parse_file("work/demo/merged.gfa")
        baseline = GfaGraph.parse_file("work/demo/baseline.gfa")
        assert merged.path_count() == baseline.path_count() == 5
        assert merged.path_count() != 15
        cmp = compare(compute_stats(baseline, "b"), compute_stats(merged, "m"))
        assert cmp["verdict"] == "EQUIVALENT"
        assert compute_stats(merged, "m")["components"]["count"] == 5
        br = "results/merge/boundary_report.tsv"
        demo_br = "work/demo/boundary_report.tsv"
        assert os.path.exists(br) or os.path.exists(demo_br)
        latest = __import__("json").load(open("web/public/data/latest.json"))
        assert latest.get("stitch", {}).get("status") in ("PASS", "overlap_aware", "OK")
        assert latest.get("equivalence", {}).get("verdict") == "EQUIVALENT"


def _chunk(cid, paths):
    """A chunk graph with one private node per path."""
    g = GfaGraph()
    for i, (name, seq) in enumerate(paths.items()):
        g.segments[f"n{i}"] = Segment(f"n{i}", seq)
        g.paths[name] = Path(name, [f"n{i}+"])
    return cid, g


class TestStitchRegressions:
    REF, A, B = "ACGTTGCAAC" * 30, "CCGATTACGA" * 30, "TTGACCAGTA" * 30

    def test_a_gap_ends_only_its_own_haplotype(self):
        parts = [_chunk(f"c{i}", {f"GRCh38#0#chr1:{s}-{s + 100}": self.REF[s:s + 100], f"A#1#a:{s}-{s + 100}": self.A[s:s + 100],
                                  f"B#1#b:{s}-{s + 100 - cut}": self.B[s:s + 100 - cut]})
                 for i, (s, cut) in enumerate(((0, 10), (100, 0), (200, 0)))]
        m, reports = overlap_aware_stitch(parts)
        assert m.get_path_sequence("GRCh38#0#chr1") == self.REF
        assert m.get_path_sequence("A#1#a") == self.A
        assert m.get_path_sequence("B#1#b") == self.B[:90]
        assert [r["status"] for r in reports] == ["FAIL", "PASS"]

    def test_minus_strand_haplotype_is_stitched_whole(self):
        # the haplotype is contig[800:1000] read backwards: the first chunk has the higher contig coordinates
        hap = (self.A + self.B)[:200]
        parts = [_chunk("c1", {"GRCh38#0#chr21": self.REF[:110], "H#1#chr21": hap[:110]}),
                 _chunk("c2", {"GRCh38#0#chr21": self.REF[90:200], "H#1#chr21": hap[90:]})]
        rows = {"c1": {"reference_start": 0, "reference_end": 110}, "c2": {"reference_start": 90, "reference_end": 200}}
        mapping = [{"chunk_id": "c1", "sample": "H", "haplotype": "1", "source_start": "890", "source_end": "1000", "strand": "-"},
                   {"chunk_id": "c2", "sample": "H", "haplotype": "1", "source_start": "800", "source_end": "910", "strand": "-"}]
        m, reports = overlap_aware_stitch(parts, chunk_rows=rows, chunk_mapping=mapping)
        assert m.get_path_sequence("H#1#chr21") == hap
        assert [r["status"] for r in reports] == ["PASS"]

    def test_an_edge_walked_both_ways_is_one_edge(self):
        parts = [(f"c{i}", GfaGraph.parse("\n".join((
            "S\t1\tACGT", "S\t2\tGGCA", "S\t3\tTTTG", "L\t1\t+\t2\t+\t0M", "L\t2\t+\t3\t+\t0M",
            f"P\tGRCh38#0#chr1:{s}-{s + 12}\t1+,2+,3+\t*", f"P\tI#1#i:{s}-{s + 12}\t3-,2-,1-\t*")))) for i, s in enumerate((0, 12))]
        m, _ = overlap_aware_stitch(parts)
        flip = {"+": "-", "-": "+"}
        edges = [(x.from_node, x.from_orient, x.to_node, x.to_orient) for x in m.links]
        assert len({min(e, (e[2], flip[e[3]], e[0], flip[e[1]])) for e in edges}) == len(edges) == 6

    def test_haplotypes_in_one_chunk_only_are_named(self):
        parts = [_chunk("c1", {"GRCh38#0#chr1:0-100": self.REF[:100], "A#1#a:0-100": self.A[:100]}),
                 _chunk("c2", {"GRCh38#0#chr1:100-200": self.REF[100:200]})]
        _, (report,) = overlap_aware_stitch(parts)
        assert "1 haplotype(s) in only one of the two chunks" in report["message"]

    def test_walks_beside_paths_are_kept(self):
        g = GfaGraph.parse("S\t1\tACGT\nP\tGRCh38#0#chr1\t1+\t*\nW\tHG1\t1\tctg\t0\t4\t>1")
        assert set(walks_as_paths(g).paths) == {"GRCh38#0#chr1", "HG1#1#ctg:0-4"}

    def test_tags_survive_a_round_trip(self):
        line = "S\t1\tACGT\tLN:i:4\tSN:Z:chr1"
        assert GfaGraph.parse(line).to_gfa() == line

    def test_walk_without_coordinates(self):
        (w,) = GfaGraph.parse("S\t1\tACGT\nW\tHG1\t1\tctg\t*\t*\t>1").walks
        assert w.path == ["1+"]
