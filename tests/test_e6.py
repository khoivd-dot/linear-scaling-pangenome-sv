"""Frontier E6 helpers (pipeline/benchmark/frontier/e6.py)."""
import json
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier"))
import e6  # noqa: E402

PANCAT = """# Intersection of paths: ["HG1#1#CTG", "GRCH38#0#CHR17"]
## HG1#1#CTG\t2000
## GRCH38#0#CHR17\t3000
# Path name\tPosition\tOperation\tNodeA\tNodeB\tBreakpointA\tBreakpointB
HG1#1#CTG\t10\tS\t1\t2\t20\t10
HG1#1#CTG\t30\tM\t3\t4\t30\t40
GRCH38#0#CHR17\t5\tS\t5\t6\t9\t5
# Distance: 3 (E=120, S=2, M=1, SP=0).
"""


def write(tmp_path, name, text):
    p = tmp_path / name
    p.write_text(text)
    return str(p)


def test_rename_drops_subrange_only(tmp_path):
    src = write(tmp_path, "a.gfa", "H\tVN:Z:1.0\nS\t1\tACGT\nP\tHG1#1#CTG_rc:100-200\t1+\t*\nP\tGRCh38#0#chr17\t1+\t*\n")
    dst = str(tmp_path / "b.gfa")
    assert e6.rename(src, dst) == 2
    lines = open(dst).read().splitlines()
    assert lines[2] == "P\tHG1#1#CTG_rc\t1+\t*" and lines[3] == "P\tGRCh38#0#chr17\t1+\t*"
    assert lines[1] == "S\t1\tACGT"


def test_rename_refuses_walks_and_collisions(tmp_path):
    with pytest.raises(SystemExit):
        e6.rename(write(tmp_path, "w.gfa", "S\t1\tA\nW\tHG1\t1\tCTG\t0\t1\t>1\n"), str(tmp_path / "o.gfa"))
    with pytest.raises(SystemExit):
        e6.rename(write(tmp_path, "c.gfa", "S\t1\tA\nP\tX#1#C:0-1\t1+\t*\nP\tX#1#C:5-6\t1+\t*\n"), str(tmp_path / "o.gfa"))
    with pytest.raises(SystemExit):
        e6.rename(write(tmp_path, "n.gfa", "S\t1\tA\n"), str(tmp_path / "o.gfa"))




def test_parse_good(tmp_path):
    r = e6.parse(write(tmp_path, "p.tsv", PANCAT), min_paths=2)
    assert (r["D"], r["E"], r["S"], r["M"], r["n_paths"]) == (3, 120, 2, 1, 2)
    assert r["problems"] == []
    assert r["per_path"] == {"HG1#1#CTG": 2, "GRCH38#0#CHR17": 1}
    assert r["compared_bp"] == 5000 and r["D_per_mb"] == 600.0
    assert r["median_path_D_per_mb"] == pytest.approx(666.667, abs=1e-3)   # 1000 and 333.3 per Mb
    assert r["paths_with_no_edit"] == 0


@pytest.mark.parametrize("text, problem", [
    (PANCAT.replace("# Distance", "# Error: the two paths representing X have different lengths: 1 and 2.\n# Distance"),
     "different lengths"),
    (PANCAT.replace("E=120", "E=0"), "E = 0"),
    (PANCAT.replace("# Distance: 3 (E=120, S=2, M=1, SP=0).\n", ""), "no distance line"),
    (PANCAT.replace("# Distance: 3", "# Distance: 4"), "edit rows"),
])
def test_parse_flags_silent_failures(tmp_path, text, problem):
    r = e6.parse(write(tmp_path, "p.tsv", text), min_paths=2)
    assert any(problem in p for p in r["problems"]), r["problems"]


def test_parse_min_paths(tmp_path):
    r = e6.parse(write(tmp_path, "p.tsv", PANCAT), min_paths=3)
    assert any("shared paths" in p for p in r["problems"])
    with pytest.raises(SystemExit):
        e6.main(["parse", write(tmp_path, "q.tsv", PANCAT), str(tmp_path / "o.json"), "--min-paths", "3"])


def test_sparse_fraction_matches_pggb_auto():
    assert e6.sparse_fraction(101) == pytest.approx(0.45695, abs=1e-4)   # 100 haplotypes + GRCh38
    assert e6.sparse_fraction(41) == pytest.approx(0.90576, abs=1e-4)
    assert e6.sparse_fraction(10) == 1.0


def t4(rep, f1):
    hap = {"all": {"f1_sd": f1, "n_sd": 10}}
    g = {"cost": {"cpu_s": 1, "sum_wall_s": 2, "max_wall_s": 2, "max_peak_rss_mb": 3}, "chunks": 1,
         "stats": {"nodes": 5, "total_bp": 6},
         "path_revisit_share": {"GRCh38#0#chr17:1-2": 0.1, "A#1#c": 0.2, "A#2#c": 0.4},
         "truth_a10k": {"all": {"sd": {"f1": f1, "tp_comp": 5, "fp": 1}},
                        "per_hap": {"A#1": hap, "A#2": {"all": {"f1_sd": 0, "n_sd": 0}}}},
         "truth_pathwalk_refill": {"all": {"sd": {"f1": 0.0, "tp_comp": 0, "fp": 0}}, "per_hap": {"A#1": hap}}}
    return {"n_haplotypes": 100, "pggb": "p98k311", "rep": rep,
            "graphs": {"r17.mono": g, "r17.monox": g, "r17.windows0": dict(g, chunks=3, peak_rss_mb_after_stitch=9)}}


def test_summary(tmp_path):
    d = tmp_path / "pc"; d.mkdir()
    (d / "mono_rep1_vs_rep2.json").write_text(json.dumps({"D": 3}))
    r1 = write(tmp_path, "r1.json", json.dumps(t4("1", 0.9)))
    r2 = write(tmp_path, "r2.json", json.dumps(t4("2", 0.8)))
    out = e6.summary(e6.argparse.Namespace(out=str(tmp_path / "s.json"), pancat=str(d), rep1=r1, rep2=r2, e3=None))
    assert out["x_auto_fraction"] == pytest.approx(0.457, abs=1e-3)
    m = out["graphs"]["rep1"]["mono"]
    assert m["in_sd_f1_deconstruct_a10k"] == {"pooled": 0.9, "median_per_hap": 0.9, "haplotypes": 1}
    assert m["in_sd_f1_pathwalk_refill"] == {"invalid": "no calls scored (0 TP, 0 FP)"}   # silent zero flagged
    assert m["path_revisit_share"] == {"reference": 0.1, "median_haplotype": 0.3}
    assert out["graphs"]["rep2"]["windows0"]["peak_rss_mb_after_stitch"] == 9
    assert out["edit_distance"] == {"mono_rep1_vs_rep2": {"D": 3}}
