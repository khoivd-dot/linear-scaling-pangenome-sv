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


def test_a_change_written_at_another_place_in_a_repeat_is_the_same_change():
    R = "GGCAAAATTG"
    assert q.left_aligned(R, (6, 8, "AT", "T")) == q.left_aligned(R, (2, 4, "CA", "C")) == (3, 4, "")
    assert q.left_aligned(R, (6, 7, "A", "AA")) == q.left_aligned(R, (2, 3, "C", "CA")) == (3, 3, "A")
    assert q.left_aligned(R, (6, 7, "A", "G")) == (6, 7, "G")


def test_rebuild_counts_changes_by_zone_without_names(tmp_path):
    import random
    rnd = random.Random(4)
    ref = "".join(rnd.choice("ACGT") for _ in range(3000))
    hap = lambda *at: "".join("ACGT"[("ACGT".index(b) + 1) % 4] if i in at else b for i, b in enumerate(ref))  # noqa: E731
    one, two = hap(500, 1500, 2500), hap(1500)
    source = tmp_path / "s.fa"
    source.write_text(f">GRCh38#0#chr22:1000-4000\n{ref}\n>S1#1#c:0-3000\n{one}\n>S1#2#c:0-3000\n{two}\n")
    head = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    row = {i: f"chr22\t{1001 + i}\t.\t{ref[i]}\t{one[i]}\t60\tPASS\t.\tGT\t{gt}\n" for i, gt in ((500, "1|0"), (1500, "1|1"), (2500, "1|0"))}
    saved, new = tmp_path / "saved", tmp_path / "new"
    saved.mkdir(); new.mkdir()
    for f, keep in ((saved / "deconstruct.vcf", (500, 1500)), (new / "A.vcf", (500, 1500, 2500)),
                    (saved / "pathwalk.vcf", (500, 1500, 2500)), (new / "B.vcf", (500, 1500, 2500))):
        f.write_text(head + "".join(row[i] for i in keep))
    (new / "reconstruct_rows.tsv").write_text("arm\tsample\thap\tstart0\tend0\treason\nB\tS1\t1\t2400\t2600\taltered\n"
                                              "B\tS1\t1\t1400\t1500\tgenotype_missing\nB\tS1\t1\t3400\t3500\tmatches_source\n")
    (tmp_path / "sd.bed").write_text("chr22\t3400\t3600\nchr22\t2450\t2550\nchr9\t1\t9999\n")
    got = q.rebuild(source, saved, new, tmp_path / "sd.bed")
    a = got["calls_as_written"]["A"]
    assert a == got["calls_left_aligned"]["A"] and a["all"] == {"saved": 3, "new": 4, "shared": 3, "share": 0.75}
    assert a["sd_interior"] == {"saved": 2, "new": 3, "shared": 2, "share": 0.6667} and a["non_sd"]["share"] == 1.0
    assert got["calls_as_written"]["B"]["all"]["share"] == 1.0
    assert got["segments"]["status_saved_then_new"]["A overlaps_sd"] == {"misrepresented|verified": 1, "verified|verified": 2}
    assert got["segments"]["source_differs"] == 4
    assert got["new_build_not_verified_by_zone"] == {"B": {"overlaps_sd": {"misrepresented reference_bp": 200, "misrepresented segments": 1},
                                                          "non_sd": {"unresolved reference_bp": 100, "unresolved segments": 1}}}
    assert (got["region_bp"], got["region_bp_in_segdups"]) == (3000, 300) and "S1" not in str(got)


def test_rebuild_joins_overlapping_duplications_before_it_calls_a_change_an_edge(tmp_path):
    import random
    rnd = random.Random(5)
    ref = "".join(rnd.choice("ACGT") for _ in range(3000))
    (tmp_path / "s.fa").write_text(f">GRCh38#0#chr22:1000-4000\n{ref}\n>S1#1#c:0-3000\n{ref[:1500] + ref[1520:]}\n")
    for name in ("saved/deconstruct.vcf", "saved/pathwalk.vcf", "new/A.vcf", "new/B.vcf"):
        (tmp_path / name).parent.mkdir(exist_ok=True)
        (tmp_path / name).write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
                                     f"chr22\t2500\t.\t{ref[1499:1520]}\t{ref[1499]}\t60\tPASS\t.\tGT\t1|.\n")
    (tmp_path / "new" / "reconstruct_rows.tsv").write_text("arm\tsample\thap\tstart0\tend0\treason\n")
    (tmp_path / "sd.bed").write_text("chr22\t2400\t2510\nchr22\t2505\t2600\n")   # neither holds the deleted 20 bases alone
    got = q.rebuild(tmp_path / "s.fa", tmp_path / "saved", tmp_path / "new", tmp_path / "sd.bed")
    assert "sd_interior" in got["calls_as_written"]["A"] and "sd_boundary" not in got["calls_as_written"]["A"]
