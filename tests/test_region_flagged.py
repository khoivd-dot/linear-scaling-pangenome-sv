import random
import sys
from pathlib import Path

import pytest

pytest.importorskip("mappy")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "pipeline/benchmark/frontier/region_screen"))
import region_flagged as rf  # noqa: E402

COMP = str.maketrans("ACGT", "TGCA")


def test_marked_stretches_leave_the_truth_on_both_strands(tmp_path, capsys):
    rng = random.Random(5)
    R = "".join(rng.choice("ACGT") for _ in range(100_000))
    extra = "".join(rng.choice("ACGT") for _ in range(300))
    hap = R[:40_000] + extra + R[40_000:70_000] + R[70_200:]          # 300 bases more at 40,000 and 200 fewer at 70,000
    (tmp_path / "region.fa").write_text(f">GRCh38#0#chr1:1000-101000\n{R}\n")
    seq, flags = tmp_path / "seq", tmp_path / "flags"
    seq.mkdir(); flags.mkdir()
    n, at = len(hap), 5_000                                           # the window begins at 5,000 of its contig
    (seq / "0.fa").write_text(f">P#1#c1:{at}-{at + n}\n{hap}\n")
    (seq / "1.fa").write_text(f">P#2#c2_rc:{at}-{at + n}\n{hap}\n")   # turned round when it was cut
    (seq / "2.fa").write_text(f">Q#1#c3:{at}-{at + n}\n{hap}\n")      # nobody has marks for Q
    (seq / "3.fa").write_text(f">Q#2#c4:{at}-{at + n}\n{hap}\n")
    spans = [(10_000, 11_000), (40_100, 40_200), (69_900, 70_500)]    # on the haplotype: plain, inside the 300, over the 200
    row = lambda c, s, e: f"P#x#{c}\t{at + s}\t{at + e}\tErr\n"       # noqa: E731
    (flags / "P_1.bed").write_text("track\n" + "".join(row("c1", *x) for x in spans) + row("c9", 0, n))
    (flags / "P_2.bed").write_text("".join(row("c2", n - e, n - s) for s, e in spans))
    for who in "PQ":
        for h in "12":
            (tmp_path / f"r_{who}_{h}.vcf").write_text("x\n")
            (tmp_path / f"r_{who}_{h}.bed").write_text("chr1\t2000\t100000\n")
    rf.main(tmp_path / "region.fa", str(seq), str(flags), str(tmp_path / "r"), str(tmp_path / "f"))
    for h in "12":
        got = [tuple(map(int, x.split()[1:])) for x in (tmp_path / f"f_P_{h}.bed").read_text().splitlines()]
        want = [(2_000, 11_000), (12_000, 41_000), (41_000, 70_600), (71_400, 100_000)]
        assert len(got) == 4 and all(abs(x - y) <= 12 for a, b in zip(got, want) for x, y in zip(a, b))
        assert got[1][1] < got[2][0]                                   # what GRCh38 lacks still marks its place
    assert not list(tmp_path.glob("f_Q*")) and capsys.readouterr().out.startswith("1 people with the files, 1.8")


def test_cutting():
    assert rf.without([(0, 10), (20, 30)], [(5, 6), (9, 22), (30, 40)]) == [(0, 5), (6, 9), (22, 30)]
    assert rf.without([(0, 10)], [(0, 10)]) == []
