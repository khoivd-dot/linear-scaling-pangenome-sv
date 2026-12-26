"""The rules of the trial of vg's own option against path-walk (pipeline/benchmark/frontier/region_screen/region_cluster.py), on invented numbers."""
import json
import sys
import types
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "pipeline/benchmark/frontier/region_screen"))
import region_cluster as rc  # noqa: E402


def region(tmp_path, name, **kept):
    (tmp_path / name).mkdir()
    arms = {rc.LETTERS[a]: {"segments": {"matches_source": n, "altered": 1}} for a, n in kept.items()}
    (tmp_path / name / "reconstruct.json").write_text(json.dumps({"totals": {"segments_source_differs": 1000}, "arms": arms}))
    return str(tmp_path / name)


def test_a_panel_is_genotyped_if_it_keeps_nearly_as_much_as_path_walk_and_nowhere_less_than_the_standard(tmp_path):
    dirs = [region(tmp_path, "r1", standard=980, cluster=979, plain=985, pathwalk_exact=1000),
            region(tmp_path, "r2", standard=930, cluster=1000, plain=990, pathwalk_exact=1000),
            region(tmp_path, "r3", standard=950, cluster=1000, plain=995, pathwalk_exact=1000)]
    got = rc.gate(dirs)
    assert got["kept_percent"] == {"standard": 95.33, "cluster": 99.3, "plain": 99.0, "pathwalk_exact": 100.0}
    assert got["genotype"] == ["plain"]      # cluster keeps more in all, but one piece less than the standard export in r1
    with pytest.raises(SystemExit):
        rc.gate(dirs[:2])


def tables(tmp_path, run, wrong, arm=None, gone=0):
    """Three regions. n wrong and n missed changes among 100 cost n points of F1. In a run with a new panel, `gone` records of S1 are not scored."""
    paths = []
    for i, n in enumerate(wrong):
        paths.append(tmp_path / f"{run}{i}.tsv")
        rows = [(f"r{i}", p, a, "called", t, t - k, k, t - k, k) for p, t in (("S1", 100 - gone), ("S2", 100), ("few", 10))
                for a, k in (("pathwalk_exact", 0), ("standard", 5), *([(arm, n)] if arm else []))]
        paths[-1].write_text("\n".join("\t".join(map(str, r)) for r in [("region", "person", "arm", "status", "truth_records", "tp_truth", "fn", "tp_call", "fp"), *rows]) + "\n")
    return paths


@pytest.mark.parametrize("wrong, answer", [((0, 0, 0), "as good here"), ((2, 2, 2), "worse here"), ((0, 0, 1.5), "open"), ((0, 1, 1), "open")])
def test_the_answer_needs_the_mean_and_every_region(tmp_path, wrong, answer):
    wrong = [int(2 * n) for n in wrong]   # half points: 200 changes a person
    old, new = tables(tmp_path, "old", (0, 0, 0)), tables(tmp_path, "new", wrong, "cluster")
    for p in new + old:
        rows = [x.split("\t") for x in p.read_text().splitlines()]
        for x in rows[1:]:
            if x[1] != "few":
                x[5], x[7] = str(int(x[5]) + 100), str(int(x[7]) + 100)
        p.write_text("\n".join("\t".join(x) for x in rows) + "\n")
    got = rc.verdict({"old": old, "cluster": new})
    assert got["new"]["cluster"]["answer"] == answer and got["people"] == {"r0": 2, "r1": 2, "r2": 2}
    assert got["f1"] == {"pathwalk_exact": {"r0": 100, "r1": 100, "r2": 100}, "standard": {"r0": 97.5, "r1": 97.5, "r2": 97.5}}


def test_a_panel_gains_nothing_from_changes_that_it_takes_out_of_the_score(tmp_path):
    old = tables(tmp_path, "old", (0, 0, 0))
    got = rc.verdict({"old": old, "plain": tables(tmp_path, "new", (0, 0, 0), "plain", gone=10), "cluster": tables(tmp_path, "c", (0, 0, 0), "cluster")})["new"]
    assert got["plain"]["against_pathwalk"]["answer"] == "as good here" and got["plain"]["answer"] == "open"
    assert got["plain"]["truth_records_gone"] == {"r0": 10, "r1": 10, "r2": 10} and got["plain"]["with_records_gone_as_missed"]["mean"] == -2.632
    assert got["cluster"]["answer"] == "as good here" and got["cluster"]["truth_records_gone"] == {"r0": 0, "r1": 0, "r2": 0}
    more = rc.verdict({"old": tables(tmp_path, "o", (0, 0, 0), gone=5), "cluster": tables(tmp_path, "d", (0, 0, 0), "cluster")})["new"]["cluster"]
    assert more["truth_records_gone"] == {"r0": 0, "r1": 0, "r2": 0} and more["truth_records_gained"] == {"r0": 5, "r1": 5, "r2": 5}


def test_the_standard_export_is_still_the_same_command(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "pipeline/benchmark/tier3"))
    monkeypatch.setitem(sys.modules, "pysam", types.ModuleType("pysam"))   # imported there, not needed here, and CI has none
    monkeypatch.setitem(sys.modules, "score_vs_truth", None)   # so that later tests get their own copy, with the real pysam
    del sys.modules["score_vs_truth"]
    import score_vs_truth as sv
    ran = []
    monkeypatch.setattr(sv, "docker", lambda cmd, mounts: ran.append(" ".join(cmd.split())) or "")
    gfa = str(tmp_path / "g.gfa")
    sv.graph_vcf(gfa, str(tmp_path / "a.vcf"), "chr1", 0, None)
    rc.main(["export", gfa, str(tmp_path / "b.vcf"), "chr1", "0", "--cluster", "0.9"])
    rc.main(["export", gfa, str(tmp_path / "c.vcf"), "chr1", "0"])
    vg = "vg deconstruct -P GRCh38 -a {}" + gfa + " 2>/dev/null > /tmp/d.vcf && vcfbub -l 0 -a {} --input /tmp/d.vcf > /tmp/b.vcf && {} /tmp/b.vcf 2>/dev/null"
    assert ran == [vg.format("", 100000, "vcfwave -I 1000"), vg.format("-L 0.9 ", 10000, "cat"), vg.format("", 10000, "cat")]
