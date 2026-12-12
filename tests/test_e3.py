import json
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "tier4"))
import e3_offdiag  # noqa: E402
import sets  # noqa: E402

REF = "GRCh38#0#chr17:45400000-46600000"
H1, H2 = "S1#1#ctg1:0-305000", "S1#2#ctg2:0-300000"


def mm2(path, qname, qlen, cigar, strand="+"):
    with open(path, "w") as fh:
        fh.write("\t".join(map(str, [qname, qlen, 0, qlen, strand, REF, 300000, 0, 300000, 1, 1, 60,
                                     "tp:A:P", f"cg:Z:{cigar}"])) + "\n")


def rec(q, qs, qe, t, ts, te):
    return "\t".join(map(str, [q, 0, qs, qe, "+", t, 0, ts, te, qe - qs, qe - qs, 60])) + "\n"


def setup(tmp):
    proj = tmp / "proj"
    proj.mkdir()
    mm2(proj / e3_offdiag.proj_name(H1), H1, 305000, "100000=5000I200000=")
    mm2(proj / e3_offdiag.proj_name(H2), H2, 300000, "300000=")
    paf = tmp / "aln.paf"
    paf.write_text(rec(H1, 0, 100000, H2, 0, 100000)            # collinear
                   + rec(H1, 150000, 200000, H2, 0, 50000)       # h1 mid 175000 -> 170000 vs 25000: 145 kb apart
                   + rec(H1, 101000, 103000, H2, 101000, 103000)  # inside the 5 kb insertion: no projection
                   + rec(REF, 0, 50000, H2, 0, 50000))          # GRCh38 vs haplotype, collinear
    return paf, proj


def test_projection_blocks_and_insertions(tmp_path):
    paf, proj = setup(tmp_path)
    f = e3_offdiag.hap_to_ref(e3_offdiag.chained_alignment(str(proj / e3_offdiag.proj_name(H1))))
    assert f(50) == 50 and f(200000) == 195000 and f(102000) is None
    small = e3_offdiag.hap_to_ref(e3_offdiag.chained_alignment(str(proj / e3_offdiag.proj_name(H1))), max_gap=10000)
    assert small(102000) == 100000


def test_offdiag_counts(tmp_path):
    paf, proj = setup(tmp_path)
    r = e3_offdiag.count(str(paf), str(proj))
    assert r["records"] == 4 and r["missing_projection"] == []
    assert r["all"]["aligned_bp"] == 202000 and r["all"]["unprojected_bp"] == 2000
    assert r["all"]["offdiag_bp_d25000"] == 50000 and r["all"]["offdiag_bp_d100000"] == 50000
    assert r["all"]["offdiag_bp_d400000"] == 0
    assert r["hap-ref"]["aligned_bp"] == 50000 and r["hap-ref"]["offdiag_bp_d100000"] == 0
    assert r["go_no_go"]["verdict"] == "go"


def test_missing_projection_is_unprojected(tmp_path):
    paf, proj = setup(tmp_path)
    os.remove(proj / e3_offdiag.proj_name(H2))
    r = e3_offdiag.count(str(paf), str(proj))
    assert r["missing_projection"] == [H2] and r["all"]["offdiag_bp_d100000"] == 0


def test_cli(tmp_path):
    paf, proj = setup(tmp_path)
    out = tmp_path / "o.json"
    subprocess.run([sys.executable, os.path.join(ROOT, "pipeline", "benchmark", "frontier", "e3_offdiag.py"),
                    str(paf), str(proj), str(out)], check=True, capture_output=True)
    assert json.load(open(out))["offdiag_records_d100000"] == 1


def test_e3_set():
    pre = sets.prefixes("e3", 40)
    assert len(pre) == 40 and pre[0] == "HG00673#1"
    rows = sets.haps("e3", 40)
    assert sum(r["region"] == "r17" for r in rows) == 40 and sum(r["region"] == "r22" for r in rows) == 40
    assert sets.strategies("e3", 40) == [("r17", "mono"), ("r22", "mono")]


def test_empty_projection_is_unprojected(tmp_path):
    paf, proj = setup(tmp_path)
    (proj / e3_offdiag.proj_name(H2)).write_text("")
    r = e3_offdiag.count(str(paf), str(proj))
    assert r["missing_projection"] == [H2]
