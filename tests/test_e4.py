import gzip
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
import e4  # noqa: E402

T = "GRCh38#0#chr22"


def rec(q, qs, qe, ts, te, strand="+", t=T, mq=60):
    return "\t".join(map(str, [q, 10**8, qs, qe, strand, t, 50_818_468, ts, te, qe - qs, qe - qs, mq])) + "\n"


def copies(lines, win=10_000):
    by = e4.parse_paf(lines)
    return {h: e4.window_copies(e4.merge_copies(r), win) for h, r in by.items()}


def test_single_copy_is_one():
    c = copies([rec("A#1#c", 0, 30_000, 1_000_000, 1_030_000)])["A#1"]
    assert c == {("chr22", 100): 1, ("chr22", 101): 1, ("chr22", 102): 1}


def test_insertion_flanks_stay_one_copy():
    # a 15 kb insertion in the haplotype: two records, query gap 15 kb > merge gap would split them if the
    # target were ignored; the targets abut, so they merge only if the query gap is < 10 kb ...
    lines = [rec("A#1#c", 0, 20_000, 1_000_000, 1_020_000), rec("A#1#c", 35_000, 55_000, 1_020_000, 1_040_000)]
    c = copies(lines)["A#1"]
    # ... they do not merge (query gap 15 kb), but target depth is still 1 everywhere: not an excess copy
    assert set(c.values()) == {1}


def test_split_chain_merges():
    lines = [rec("A#1#c", 0, 20_000, 1_000_000, 1_020_000), rec("A#1#c", 25_000, 45_000, 1_023_000, 1_043_000)]
    assert len(e4.merge_copies(e4.parse_paf(lines)["A#1"])) == 1


def test_duplication_counts_two():
    # two distant pieces of the same contig both land on the same GRCh38 interval: two copies
    lines = [rec("A#1#c", 0, 30_000, 1_000_000, 1_030_000), rec("A#1#c", 500_000, 530_000, 1_000_000, 1_030_000)]
    c = copies(lines)["A#1"]
    assert c[("chr22", 101)] == 2


def test_partial_second_copy_below_median_is_one():
    # second copy covers only 3 kb of a 10 kb window: median depth is 1
    lines = [rec("A#1#c", 0, 10_000, 1_000_000, 1_010_000), rec("B#1#d", 0, 1, 0, 1),
             rec("A#1#x", 0, 3_000, 1_000_000, 1_003_000)]
    assert copies(lines)["A#1"][("chr22", 100)] == 1


def test_short_coverage_is_not_covered():
    c = copies([rec("A#1#c", 0, 900, 1_000_000, 1_000_900)])["A#1"]
    assert c == {}


def test_other_targets_ignored():
    assert e4.parse_paf([rec("A#1#c", 0, 10, 0, 10, t="GRCh38#0#chr1")]) == {}


def test_panel_excludes_refs_and_label_people():
    by = {"GRCh38#0": [], "CHM13#0": [], "HG00673#1": [], "HG00097#1": [], "HG00097#2": []}
    assert e4.panel(by, {"HG00673"}) == ["HG00097#1", "HG00097#2"]


def test_excess_map_share_and_min_haps(tmp_path):
    lines = []
    for i in range(60):   # 60 haplotypes cover window 100, 15 of them twice
        lines.append(rec(f"P{i}#1#c", 0, 10_000, 1_000_000, 1_010_000))
        if i < 15:
            lines.append(rec(f"P{i}#1#c", 900_000, 910_000, 1_000_000, 1_010_000))
    by = e4.parse_paf(lines)
    acc = e4.excess_map(by, sorted(by))
    assert acc[("chr22", 100)] == [60, 15]
    out = tmp_path / "m.tsv"
    e4.write_map(out, acc, e4.mapq_map(by, sorted(by)), 10_000)
    row = out.read_text().splitlines()[1].split("\t")
    assert row[5] == "0.2500" and row[6] == "60.00"
    acc[("chr22", 100)] = [49, 10]
    e4.write_map(out, acc, {}, 10_000)
    assert out.read_text().splitlines()[1].split("\t")[5] == "NA"


def write_vcf(path, positions):
    with gzip.open(path, "wt") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for p in positions:
            fh.write(f"chr22\t{p}\t.\tA\tC\t60\tPASS\t.\n")


def test_labels_count_only_callable_windows(tmp_path):
    truth = tmp_path / "truth"; truth.mkdir()
    work = tmp_path / "work"
    s0 = 18_600_000
    # S1#1 callable over the first two windows only; window 2 has a FN that must not count
    (truth / "r22_S1_1.bed").write_text(f"chr22\t{s0}\t{s0 + 20_000}\n")
    d = work / "truvari_all_S1_1"; d.mkdir(parents=True)
    write_vcf(d / "fn.vcf.gz", [s0 + 5, s0 + 25_000])
    write_vcf(d / "fp.vcf.gz", [s0 + 10_001])
    write_vcf(d / "tp-base.vcf.gz", [s0 + 6, s0 + 7])
    write_vcf(d / "tp-comp.vcf.gz", [s0 + 6])
    out = tmp_path / "l.tsv"
    e4.main(["labels", str(work), str(truth), "r22", str(out), "--haps", "S1#1"])
    rows = [l.split("\t") for l in out.read_text().splitlines()[1:]]
    assert len(rows) == 290
    assert rows[0][2:] == ["1", "2", "1", "1", "0"]
    assert rows[1][2:] == ["1", "0", "0", "0", "1"]
    assert rows[2][2:] == ["0", "0", "0", "0", "0"]


def test_labels_refuse_missing_work_dir(tmp_path):
    truth = tmp_path / "t"; truth.mkdir()
    (truth / "r22_S1_1.bed").write_text("")
    try:
        e4.main(["labels", str(tmp_path / "w"), str(truth), "r22", str(tmp_path / "o"), "--haps", "S1#1"])
    except SystemExit as e:
        assert "missing" in str(e)
    else:
        raise AssertionError("expected a refusal")


def test_dryrun_scorable_needs_haps_and_truth(tmp_path):
    truth = tmp_path / "truth"; truth.mkdir()
    s0 = 17_000_000 + 28_400_000  # r17 starts at 45.4 Mb
    haps = []
    for i in range(20):
        (truth / f"r17_S{i}_1.bed").write_text(f"chr17\t{s0}\t{s0 + 10_000}\n")
        (truth / f"r17_S{i}_1.vcf").write_text("#h\n" + "".join(f"chr17\t{s0 + 1 + j}\t.\tA\tC\n" for j in range(3)))
        haps.append(f"S{i}#1")
    sd = tmp_path / "sd.bed"; sd.write_text(f"chr17\t{s0}\t{s0 + 5_000}\n")
    out = tmp_path / "d.json"
    e4.main(["dryrun", str(truth), "r17", str(out), "--haps", *haps, "--segdups", str(sd)])
    d = json.loads(out.read_text())
    w0 = d["windows"][0]
    assert (w0["n_haps"], w0["truth_records"], w0["segdup_fraction"], w0["scorable"]) == (20, 60, 0.5, True)
    assert d["windows"][1]["scorable"] is False
    assert d["summary"]["sd_ge_half"] == {"windows": 1, "scorable": 1}


def test_pick_small_two_per_superpop_seeded():
    full = [f"{s}#{h}" for s in ("Y1", "Y2", "Y3", "C1", "C2", "G1", "G2", "M1") for h in (1, 2)] + ["Z1#1"]
    pop = {"Y1": "YRI", "Y2": "YRI", "Y3": "LWK", "C1": "CHB", "C2": "JPT", "G1": "GBR", "G2": "FIN",
           "M1": "MXL", "Z1": "YRI"}
    p1 = e4.pick_small(full, pop)
    assert p1 == e4.pick_small(full, pop)          # seeded
    assert "Z1" not in p1                          # one haplotype only
    assert sum(s.startswith("Y") for s in p1) == 2 and {"C1", "C2", "G1", "G2", "M1"} <= set(p1)


def test_direct_tandem_duplication_counts_two():
    # head-to-tail: query runs on, target steps back to the start of the previous record
    lines = [rec("A#1#c", 0, 20_000, 1_000_000, 1_020_000), rec("A#1#c", 20_000, 40_000, 1_000_000, 1_020_000)]
    assert copies(lines)["A#1"][("chr22", 101)] == 2


def test_reverse_strand_split_chain_merges():
    lines = [rec("A#1#c", 0, 20_000, 1_030_000, 1_050_000, "-"), rec("A#1#c", 22_000, 42_000, 1_005_000, 1_028_000, "-")]
    assert len(e4.merge_copies(e4.parse_paf(lines)["A#1"])) == 1


def test_small_overlap_still_collinear():
    lines = [rec("A#1#c", 0, 20_000, 1_000_000, 1_020_000), rec("A#1#c", 20_500, 40_000, 1_019_500, 1_039_000)]
    assert len(e4.merge_copies(e4.parse_paf(lines)["A#1"])) == 1


def test_map_refuses_a_short_paf(tmp_path):
    paf = tmp_path / "p.paf"; paf.write_text(rec("A#1#c", 0, 20_000, 1_000_000, 1_020_000))
    try:
        e4.main(["map", str(paf), str(tmp_path / "m"), "--min-paf-haps", "460"])
    except SystemExit as e:
        assert "FATAL" in str(e)
    else:
        raise AssertionError("expected a refusal")
