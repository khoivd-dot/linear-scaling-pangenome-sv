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
    st = sets.strategies("e3", 40)
    assert ("r17", "F") in st and ("r22", "windows0") in st and ("r17", "Mk311") in st and len(st) == 11
    assert all(os.path.exists(sets.manifest(r, s)) for r, s in st)
    assert sets.scored("e3", 40, "r17")[0] == "HG00673#1" and len(sets.scored("e3", 40, "r17")) == 40
    assert sets.E3_PAF_ARMS["Mk311"] == "M" and sets.E3_K["Mk79"] == 79


def test_empty_projection_is_unprojected(tmp_path):
    paf, proj = setup(tmp_path)
    (proj / e3_offdiag.proj_name(H2)).write_text("")
    r = e3_offdiag.count(str(paf), str(proj))
    assert r["missing_projection"] == [H2]


import e3_paf_filter  # noqa: E402
import e3_labels  # noqa: E402


def test_positional_filter_drops_offdiag_keeps_unprojected(tmp_path):
    paf, proj = setup(tmp_path)
    out, st = tmp_path / "f.paf", tmp_path / "f.json"
    r = e3_paf_filter.positional(str(paf), str(proj), str(out), str(st))
    kept = out.read_text().splitlines()
    assert len(kept) == 3 and r["dropped_records"] == 1 and r["dropped_bp"] == 50000
    assert r["unprojected_kept_bp"] == 2000
    assert all("150000\t200000" not in line for line in kept)


def test_reciprocal_filter(tmp_path):
    def rr(q, qs, qe, t, ts, te, m):
        return "\t".join(map(str, [q, 0, qs, qe, "+", t, 0, ts, te, m, qe - qs, 60])) + "\n"
    paf = tmp_path / "r.paf"
    paf.write_text(rr(H1, 0, 100000, H2, 0, 100000, 99000)          # best for its intervals
                   + rr(H1, 20000, 80000, H2, 150000, 210000, 50000)  # query inside the best one: dropped
                   + rr(H1, 150000, 200000, H2, 30000, 80000, 40000)  # target inside the best one: dropped
                   + rr(H1, 200000, 250000, H2, 200000, 250000, 49000)
                   + rr(H1, 200000, 250000, H2, 260000, 300000, 49000)  # tie: both kept
                   + rr(H2, 0, 100000, H1, 0, 100000, 10))             # other pair direction: untouched
    out, st = tmp_path / "o.paf", tmp_path / "o.json"
    r = e3_paf_filter.reciprocal(str(paf), str(out), str(st))
    assert r["dropped_records"] == 2 and r["kept_records"] == 4


def test_mapt_label(tmp_path):
    import gzip
    p = tmp_path / "a_vs_GRCh38.chain.gz"
    with gzip.open(p, "wt") as fh:   # target = assembly contig, query = GRCh38 (as the HPRC MC chains)
        fh.write("chain 100 ctg 2000000 + 0 1000000 chr17 83257441 + 45000000 46000000 1\n1000000\n\n")
        # MAPT (45,894,527-46,028,334) on the minus strand: rc coordinates of 45.85-46.05 Mb
        fh.write("chain 50 ctg 2000000 + 1000000 1200000 chr17 83257441 - 37207441 37407441 2\n200000\n\n")
    c = e3_labels.mapt_strand_bp(str(p), "ctg")
    assert c["+"] == 105473 and c["-"] == 133807
    assert e3_labels.label(c, "+") == "H2"
    assert e3_labels.label({"+": 133807}, "+") == "H1" and e3_labels.label({"+": 100}, "+") == "unclear"


def _graph(f1s, n_sd=10, rv=0.02):
    ph = {h: {"all": {"f1_sd": v, "f1_other": 0.9, "n_sd": n_sd, "n_other": 50}} for h, v in f1s.items()}
    return {"truth_pathwalk_refill": {"per_hap": ph}, "stats": {"total_bp": 1000},
            "path_revisit_share": {"GRCh38#0#chr17:0-1": 0.01, **{f"{h}#c:0-1": rv for h in f1s}}}


def test_analyse_rules_and_verdict():
    import e3_analyse
    people = [f"P{i}#{h}" for i in range(6) for h in (1, 2)]
    m = {h: 0.60 for h in people}
    f = {h: 0.70 for h in people}
    s = {"pggb": "p95k79", "graphs": {"r17.mono": _graph(m), "r17.F": _graph(f, rv=0.01), "r22.mono": _graph(m), "r22.F": _graph(m)}}
    plant = {"planted": 300, "callers": {"M": {"all": {"wrong_copy": 20}}, "F": {"all": {"wrong_copy": 10}}}}
    other = {"graphs": {"r17.mono": _graph({h: 0.76 for h in people})}}
    st = {"r17": {"mc_F": {"qc_gate": {"pass": True}}}}
    r = e3_analyse.analyse(s, {"P0#1": "H2"}, stats=st, spot=s, plant=plant, other=other)
    assert r["arms"]["r17.F"]["pathwalk_refill.f1_sd"]["median"] == 0.1
    assert r["arms"]["r17.F"]["pathwalk_refill.f1_sd"]["ci95_mean"] == [0.1, 0.1]
    assert all(v is True for v in r["rules"].values()), r["rules"]
    assert r["verdict"].startswith("claim survives")
    assert r["closes_most_of_gap"] is True   # 0.10 >= 0.16 / 2
    assert r["graph"]["r17.F"]["final_hap_revisit_median"] == 0.01
    assert r["h2_only_gain"] is False
    # planted check fails -> "agrees better with alignment-based truth"
    plant["callers"]["F"]["all"]["wrong_copy"] = 30
    assert e3_analyse.analyse(s, stats=st, spot=s, plant=plant)["verdict"].startswith("agrees better")
    st["r17"]["mc_F"]["qc_gate"]["pass"] = False
    assert e3_analyse.analyse(s, stats=st, spot=s, plant=plant)["verdict"].startswith("no claim (QC gate")
    # no spot or planted results yet -> pending; secondary setting -> no rules
    assert e3_analyse.analyse(s)["verdict"] == "pending"
    assert e3_analyse.analyse(dict(s, pggb="p98k311"))["rules"].startswith("not applied")


def test_cigar_aligned_pair():
    # 10 kb match, 40 kb insertion in the query, 10 kb match: the query midpoint (30 kb) is inside the insertion,
    # aligned to target base 10 kb, not the target midpoint (10 kb of a 20 kb interval happens to coincide here)
    r = {"qs": 0, "qe": 60000, "ts": 0, "te": 20000, "strand": "+", "cg": "10000=40000I10000="}
    assert e3_offdiag.aligned_pair(r) == (30000, 10000)
    r = {"qs": 0, "qe": 20000, "ts": 100, "te": 60100, "strand": "+", "cg": "5000=40000D15000="}
    assert e3_offdiag.aligned_pair(r) == (10000, 100 + 45000 + 5000)   # target midpoint would be 30100
    r = {"qs": 0, "qe": 1000, "ts": 0, "te": 1000, "strand": "-", "cg": "1000="}
    assert e3_offdiag.aligned_pair(r) == (499, 500)


def test_mc_projection(tmp_path):
    import gzip
    import e3_mcproj
    # contig ctgA (+), two chains to chr17: forward block 0-1000 -> 45,400,000; reverse block 2000-3000
    chains = tmp_path / "chains"
    chains.mkdir()
    with gzip.open(chains / "ASM1_vs_GRCh38.chain.gz", "wt") as fh:
        fh.write("chain 100 ctgA 5000 + 0 1000 chr17 83257441 + 45400000 45401000 1\n1000\n\n")
        fh.write(f"chain 50 ctgA 5000 + 2000 3000 chr17 83257441 - {83257441 - 45601000} {83257441 - 45600000} 2\n1000\n\n")
    haps = tmp_path / "haps.tsv"
    haps.write_text("region\tsample\thap\tassembly\tcontig\tstrand\turl\nr17\tS\t1\tASM1\tctgA\t+\tx\n")
    M = e3_mcproj.McProjection(str(chains), str(haps), "r17")
    f = M("S#1#ctgA:0-5000")
    assert f(10) == 10 and f(1500) is None
    assert f(2000) == 200999 and f(2999) == 200000   # reverse chain: GRCh38 offset falls as the contig rises
    g = M("S#1#ctgA_rc:0-5000")   # reverse-complemented contig: slice position p is contig base 4999 - p
    assert g(4989) == 10
