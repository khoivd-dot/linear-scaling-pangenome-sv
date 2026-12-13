import gzip
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
import e2b  # noqa: E402

S0 = 45_400_000   # r17 start


def test_project_forward_and_insertion():
    rec = (100, 140, "+", "GRCh38#0#chr17", 1000, 1035, "10=5I25=")
    assert e2b.project(rec, [100, 109, 112, 115, 139]) == [1000, 1009, None, 1010, 1034]


def test_project_reverse_strand():
    # query 100..140 on '-': query offset 139 is the first aligned base (target 1000), offset 100 the last
    rec = (100, 140, "-", "GRCh38#0#chr17", 1000, 1040, "40=")
    assert e2b.project(rec, [139, 100, 120]) == [1000, 1039, 1019]


def test_project_deletion_skips_target():
    rec = (0, 20, "+", "GRCh38#0#chr17", 0, 30, "10=10D10=")
    assert e2b.project(rec, [9, 10]) == [9, 20]


def test_clusters_need_two_haplotypes():
    a = [("chr17", 100, "A#1"), ("chr17", 200, "B#1")]
    assert e2b.clusters(a) == 1
    # a second locus seen by only one haplotype (misassembly) does not count
    assert e2b.clusters(a + [("chr17", 900_000, "C#1")]) == 1
    assert e2b.clusters(a + [("chr17", 900_000, "C#1"), ("chr17", 905_000, "D#2")]) == 2
    assert e2b.clusters(a + [("chr1", 100, "C#1"), ("chr1", 150, "D#1")]) == 2
    assert e2b.clusters([]) == 0


def test_holder_handles_small_overlaps():
    recs = [(0, 100, "+", "t", 0, 100, "100="), (95, 200, "+", "t", 0, 105, "105=")]
    starts = [r[0] for r in recs]
    assert e2b.holder(recs, starts, 50) == 0 and e2b.holder(recs, starts, 97) == 1
    assert e2b.holder(recs, starts, 250) is None


def test_end_to_end_paralog_node_gets_L2(tmp_path):
    # GRCh38 path over r17: nodes 1 (10 kb) 2 (5 kb) 3 (10 kb). Haplotypes A#1 and B#1 each carry node 2 twice:
    # once in place and once 500 kb away on the same contig (a paralogous copy collapsed onto node 2).
    seq = {1: 10_000, 2: 5_000, 3: 10_000, 4: 1_000}
    gfa = ["H\tVN:Z:1.0\n"] + [f"S\t{n}\t{'A' * L}\n" for n, L in seq.items()]
    gfa.append(f"P\tGRCh38#0#chr17:{S0}-{S0 + 25_000}\t1+,2+,3+\t*\n")
    for h in ("A", "B"):
        gfa.append(f"W\t{h}\t1\tctg{h}\t0\t26000\t>1>2>3>4\n")
        gfa.append(f"W\t{h}\t1\tctg{h}\t500000\t505000\t>2\n")
    g = tmp_path / "x.gfa"; g.write_text("".join(gfa))
    pre = str(tmp_path / "r17")
    e2b.main(["nodes", "r17", f"cat {g}", pre])
    with gzip.open(pre + ".trav.tsv.gz", "rt") as fh:
        trav = fh.read().splitlines()[1:]
    assert len(trav) == 8   # 2 haplotypes x (3 in place + 1 copy); node 4 is not a locus node
    paf = tmp_path / "c.paf"
    with open(paf, "w") as fh:
        for h in ("A", "B"):
            fh.write("\t".join(map(str, [f"{h}#1#ctg{h}", 10**6, 0, 25_000, "+", "GRCh38#0#chr17", 83 * 10**6,
                                         S0, S0 + 25_000, 25_000, 25_000, 60, "cg:Z:25000="])) + "\n")
            fh.write("\t".join(map(str, [f"{h}#1#ctg{h}", 10**6, 500_000, 505_000, "+", "GRCh38#0#chr17", 83 * 10**6,
                                         S0 + 700_000, S0 + 705_000, 5_000, 5_000, 60, "cg:Z:5000="])) + "\n")
    out = tmp_path / "w.tsv"
    e2b.main(["consistency", "r17", pre, str(paf), str(out)])
    rows = {int(r.split("\t")[1]): r.split("\t") for r in out.read_text().splitlines()[1:]}
    assert rows[S0][4] == "0"            # window 0: node 1 only, one locus
    assert rows[S0 + 10_000][4] == "5000"  # node 2 (in window 1) has traversals at two loci, each from 2 haplotypes
    st = json.load(open(tmp_path / "w.json"))
    assert st["projected"] == 8 and st.get("unprojected_no_record", 0) == 0
