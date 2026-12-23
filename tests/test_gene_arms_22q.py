"""The helpers of arms_22q.sh on made-up files: which intervals, whole paths, and what two exports share."""
import os
import sys

import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
pysam = pytest.importorskip("pysam")
from gene_benchmark import arms_22q as q  # noqa: E402

REF, HAP = "ACGTTGCAAC" * 6, "TTGACCATGA" * 5
TABLE = "region\tsample\thap\tassembly\tcontig\tstrand\turl\n"


def line(hap, a, b, size=None):
    return f"S1#{hap}#C{hap}.1:{a}-{b}: 3 calls, anchored 5/{size or b - a} bp\n"


@pytest.fixture
def files(tmp_path):
    rows = ""
    for h in "12":
        fa = tmp_path / f"a{h}.fa"
        fa.write_text(f">S1#{h}#C{h}.1\n{HAP}\n")
        pysam.tabix_compress(str(fa), f"{fa}.gz")
        pysam.faidx(f"{fa}.gz")
        rows += f"r22\tS1\t{h}\tx\tC{h}.1\t+\t{fa}.gz\n"
    (tmp_path / "haps.tsv").write_text(TABLE + rows)
    (tmp_path / "ref.fa").write_text(f">chr22\n{REF}\n")
    (tmp_path / "log").write_text(line(1, 5, 25) + line(2, 0, 30) + "/x/pathwalk.vcf: 6 records, 1 samples\n")
    return tmp_path


def test_input_is_rebuilt_from_the_saved_log(files):
    out = files / "out.fa"
    q.main(["fasta", *(str(files / x) for x in ("log", "haps.tsv", "ref.fa")), str(out), "--start", "10", "--end", "40"])
    assert q.arms.read_fasta(str(out)) == {"GRCh38#0#chr22:10-40": REF[10:40], "S1#1#C1.1:5-25": HAP[5:25], "S1#2#C2.1:0-30": HAP[:30]}


@pytest.mark.parametrize("log", [line(1, 5, 25), line(1, 5, 25) + line(2, 0, 30, 31), ""])
def test_a_log_of_another_graph_is_refused(files, log):
    (files / "log").write_text(log)
    with pytest.raises(SystemExit, match="FATAL"):
        q.intervals(files / "log", files / "haps.tsv")


def test_paths_and_shared_calls_are_counted(tmp_path):
    source = tmp_path / "s.fa"
    source.write_text(">GRCh38#0#chr22:100-110\nACGTACGTAC\n>S1#1#c:0-10\nACGTTCGTAC\n>S1#2#c:0-10\nACGTACGTAC\n")
    gfa = "H\tVN:Z:1.0\nS\t1\tACGT\nS\t2\tA\nS\t3\tT\nS\t4\tCGTAC\n" + "".join(f"L\t{a}\t+\t{b}\t+\t0M\n" for a, b in ("12", "13", "24", "34"))
    way = {"GRCh38#0#chr22:100-110": "1+,2+,4+", "S1#1#c:0-10": "1+,3+,4+", "S1#2#c:0-10": "1+,2+,4+"}
    write = lambda w: (tmp_path / "g.gfa").write_text(gfa + "".join(f"P\t{n}\t{p}\t*\n" for n, p in w.items()))  # noqa: E731
    write(way)
    assert q.paths(source, tmp_path / "g.gfa") == {"input_sequences": 3, "graph_paths": 3, "paths_that_spell_their_input": 3, "passed": True}
    write(dict(way, **{"S1#1#c:0-10": "1+,2+,4+"}))
    assert not q.paths(source, tmp_path / "g.gfa")["passed"]
    head = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    row = lambda p, r, a, gt: f"chr22\t{p}\t.\t{r}\t{a}\t60\tPASS\t.\tGT\t{gt}\n"  # noqa: E731
    (tmp_path / "old.vcf").write_text(head + row(105, "A", "T", "1|1"))
    (tmp_path / "new.vcf").write_text(head + row(105, "A", "T", "1|0") + row(107, "G", "C", "0|1"))
    got = q.compare(source, tmp_path / "old.vcf", tmp_path / "new.vcf")
    assert (got["saved"], got["new"], got["shared"], got["identical_files"]) == (2, 2, 1, False)
