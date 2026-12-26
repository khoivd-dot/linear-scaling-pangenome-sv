"""PanGenie's genotypes back to sequence and to one spelling (pipeline/benchmark/frontier/region_calls.py), on invented sequence."""
import gzip
import json
import os
import random
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "pipeline/benchmark/frontier"))
import region_calls as rc  # noqa: E402

R = "ACGTTGCATCGGTTACCGATCATAGGCTTACGATTACAGAT"
RTG = os.environ.get("RTG") or shutil.which("rtg")


def test_edits_go_into_the_sequence_and_touching_ones_are_refused():
    assert rc.apply("AACCGGTT", [(6, 6, "A"), (2, 4, ""), (5, 6, "T")]) == "AAGTATT"
    assert rc.apply("AACCGGTT", [(2, 5, ""), (4, 6, "T")]) is None
    assert rc.record("AACCGGTT", 4, 4, "TT") == (3, "C", "CTT")
    assert rc.record("AACCGGTT", 2, 4, "") == (1, "ACC", "A")
    assert rc.record("AACCGGTT", 2, 3, "G") == (2, "C", "G")


def whole(R, seq, cigar, start=0, end=None):
    return lambda *_: [rc.Hit(seq, start, end or len(R), tuple(cigar), 60_000, 60)]


def test_one_long_allele_and_its_pieces_get_the_same_spelling():
    seq = R[:5] + "A" + R[6:20] + R[23:]                      # G5A and three bases deleted
    one, pieces = [(4, 25, seq[4:22])], [(5, 6, "A"), (20, 23, "")]
    aligned = whole(R, seq, [(0, 20), (2, 3), (0, len(R) - 23)])
    n = Counter()
    got = [rc.spell(R, e, n, aligned) for e in (one, pieces)]
    assert got[0] == got[1] == {(5, R[5], "A"), (19, R[19:23], R[19])} and n["edits_in_own_spelling"] == 0


def test_a_bubble_the_alignment_does_not_cover_keeps_its_own_allele():
    seq = R[:5] + "A" + R[6:30] + "TT" + R[31:]
    n = Counter()                                             # the alignment ends at base 20
    got = rc.spell(R, [(5, 6, "A"), (30, 31, "TT")], n, whole(R, seq, [(0, 20)], 0, 20))
    assert got == {(5, R[5], "A"), (30, R[30], "TT")} and n["edits_in_own_spelling"] == 1


def test_one_change_the_alignment_places_elsewhere_does_not_spoil_the_others():
    """A base more in a run of T that the alignment ends in: it lies behind the alignment's end there, and inside for the genotype."""
    S = R + "TTTTTTTT" + R
    edits = [(4, 12, "TACTTCGG"), (45, 45, "T")]              # one allele that holds two changed bases, and the insertion
    seq, n = rc.apply(S, edits), Counter()
    got = rc.spell(S, edits, n, whole(S, seq, [(0, 47)], 0, 47))
    assert got == {(5, "G", "A"), (7, "A", "T"), (44, "T", "TT")} and n["edits_in_own_spelling"] == 1


def test_variants_that_do_not_give_back_the_sequence_are_not_used():
    n = Counter()
    got = rc.spell(R, [(5, 6, "A")], n, whole(R, R, [(0, len(R))]))   # an alignment that saw no difference
    assert got == {(5, R[5], "A")} and n["edits_in_own_spelling"] == 1


def test_a_missing_genotype_is_counted_and_gives_no_variant(tmp_path):
    f = tmp_path / "g.vcf"
    f.write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                 "c\t106\t.\tG\tA,T\t.\t.\t.\tGT:GQ\t1/2:9\nc\t111\t.\tG\tC\t.\t.\t.\tGT\t./.\nc\t112\t.\tG\tC\t.\t.\t.\tGT\t0/1\n")
    n = Counter()
    assert rc.chosen(str(f), 100, n) == ([(5, 6, "A")], [(5, 6, "T"), (11, 12, "C")])
    assert n == {"bubbles": 3, "bubbles_without_a_genotype": 1}


def test_two_variants_of_one_haplotype_at_one_base_are_both_kept():
    lines = rc.diploid("c", 100, {(5, "G", "A"), (5, "G", "GTT"), (9, "C", "T")}, {(5, "G", "A"), (9, "C", "G")})
    assert [(x.split("\t")[1], x.split("\t")[4], x.split()[-1]) for x in lines] == [
        ("106", "A", "1|1"), ("106", "GTT", "1|0"), ("110", "T,G", "1|2")]


def test_stretches_that_vcfeval_gave_up_on_are_read_from_its_message():
    text = "Evaluation too complex (5001 unresolved paths, 32 iterations) at reference region chr7:101-250. Variants in this region"
    assert rc.too_complex(text) == {(99, 251)}


def test_a_stretch_grows_to_whole_records_and_no_further():
    records = {(100, 229), (225, 226), (240, 241), (90, 95), (400, 401)}
    assert rc.whole({(99, 202)}, records) == [(99, 230)]          # the deletion that starts inside and ends outside; 225 lies in it
    assert rc.whole({(150, 152)}, records) == [(99, 230)]
    assert rc.whole({(99, 202), (300, 310)}, records) == [(99, 230), (300, 310)]
    assert rc.whole(set(), records) == []


def test_a_record_that_reaches_out_of_a_stretch_is_left_out_for_every_arm(tmp_path, monkeypatch):
    """vcfeval gives up on the stretch in one arm only. The deletion of 30 bases starts in it and ends behind it."""
    pytest.importorskip("pysam")
    (tmp_path / "ref.fa.fai").write_text("chr1\t500\t6\t60\t61\n")
    ref = "".join(random.Random(4).choice("ACGT") for _ in range(400))
    truth = ({rc.record(ref, 101, 131, ""), rc.record(ref, 300, 301, "A" if ref[300] != "A" else "C")}, {rc.record(ref, 110, 111, "A" if ref[110] != "A" else "C")})

    def vcfeval(command, **_):
        """Judges every truth record that touches the BED, but in the arm `gives_up` none that starts in the stretch 101 to 111."""
        if command[1] != "vcfeval":
            return subprocess.CompletedProcess(command, 0, "", "")
        get = lambda x: command[command.index(x) + 1]  # noqa: E731
        bed = [tuple(map(int, x.split("\t")[1:3])) for x in open(get("-e"))]
        out, up = Path(get("-o")), get("-c").endswith("gives_up.vcf.gz")
        out.mkdir(exist_ok=True)
        with gzip.open(get("-b"), "rt") as fh, gzip.open(out / "fn.vcf.gz", "wt") as fn, gzip.open(out / "tp-baseline.vcf.gz", "wt"):
            for line in fh:
                f = line.split("\t")
                if line[0] != "#" and any(s < int(f[1]) - 1 + len(f[3]) and int(f[1]) - 1 < e for s, e in bed) and not (up and 101 <= int(f[1]) <= 111):
                    fn.write(line)
        return subprocess.CompletedProcess(command, 0, "", "Evaluation too complex (50001 unresolved paths) at reference region chr1:101-111. Variants" if up else "")

    monkeypatch.setattr(rc.subprocess, "run", vcfeval)
    d, everything = rc.Data(str(tmp_path), "chr1", 0, ref, [], ["S"], "t"), [("chr1", 0, 400)]
    got, left_out = rc.compare(d, truth, {"fine": truth, "gives_up": truth}, everything, everything, "rtg", str(tmp_path / "tmp"))
    assert {a: x["fn"] for a, (x, _) in got.items()} == {"fine": 1, "gives_up": 1}   # the changed base at 300 alone
    assert left_out == 33                                                             # 99 to 132: the deletion and a base on each side


def test_large_changes_match_by_place_size_and_sequence_once_per_haplotype():
    rnd = random.Random(5)
    new = lambda n: "".join(rnd.choice("ACGT") for _ in range(n))  # noqa: E731
    ref, ins, dup = new(20_000), new(1_500), None
    dup = ref[9_000:9_300]
    at = lambda *e: rc.record(ref, *e)  # noqa: E731
    truth = [{at(5_000, 5_000, ins), at(9_300, 9_300, dup), at(15_000, 15_052, "")}, {at(5_000, 5_000, ins)}]
    # the insertion 300 bases away and a tenth shorter on one haplotype only, the deletion 4 bases shorter and in two pieces
    calls = [{at(5_300, 5_300, ins[:1_350]), at(15_000, 15_020, ""), at(15_030, 15_058, ""), at(12_000, 12_000, new(80))}, set()]
    got = rc.shares(rc.large(ref, truth, calls, lambda x: True))
    assert got["truth"] == {"1 to 10 kb": {"insertion": {"all": 2, "matched": 1}},
                            "50 bases to 1 kb": {"deletion": {"all": 1, "matched": 1}, "duplication": {"all": 1, "matched": 0}}}
    assert got["calls"] == {"1 to 10 kb": {"insertion": {"all": 1, "matched": 1}}, "50 bases to 1 kb": {"insertion": {"all": 1, "matched": 0}}}
    assert not rc.large(ref, truth, calls, lambda x: False)
    assert rc.same_event(rc.Event(0, 0, "insertion", 60, ins[:60]), rc.Event(0, 0, "insertion", 60, ins[60:120])) is None


# ---------------------------------------------------------------- the whole route, with minimap2 and vcfeval
START, SIZE = 1000, 160_000


def world(tmp_path, seed=1):
    """A window with a duplication inside, one person, and a panel that writes neighbouring variants as one allele or apart."""
    rnd = random.Random(seed)
    ref = [rnd.choice("ACGT") for _ in range(SIZE)]
    ref[90_000:110_000] = [b if rnd.random() > 0.01 else rnd.choice("ACGT") for b in ref[40_000:60_000]]
    ref = "".join(ref)
    haps = [], []
    for p in range(2_000, SIZE - 2_000, 400):
        kind, both = rnd.random(), rnd.random() < 0.4
        v = ((p, p + 1, rnd.choice([b for b in "ACGT" if b != ref[p]])) if kind < 0.7 else
             (p, p, "".join(rnd.choice("ACGT") for _ in range(rnd.choice((2, 30, 200))))) if kind < 0.85 else
             (p, p + rnd.choice((2, 30, 200)), ""))
        v = rc.trim(*rc.record(ref, *v))
        for h in ((0, 1) if both else (rnd.randrange(2),)):
            haps[h].append(v)
    haps[0].append((50_350, 50_356, "")); haps[1].append((50_352, 50_359, ""))   # two deletions that overlap, one on each chromosome
    w = tmp_path / "work"
    for x in ("panels", "geno", "truth"):
        (w / x).mkdir(parents=True)
    (w / "region.fa").write_text(f">GRCh38#0#chrT:{START}-{START + SIZE}\n{ref}\n")
    (w / "ref.fa").write_text(f">chrT\n{'N' * START}{ref}{'N' * 500}\n")
    head = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
    for h, edits in enumerate(haps, 1):
        (w / f"truth/r_P_{h}.bed").write_text(f"chrT\t{START}\t{START + SIZE}\n")
        rows = [rc.record(ref, *e) for e in edits]
        (w / f"truth/r_P_{h}.vcf").write_text(head + "P\n" + "".join(f"chrT\t{START + p + 1}\t.\t{r}\t{a}\t.\t.\t.\tGT\t1\n" for p, r, a in rows))
        (tmp_path / f"h{h}.fa").write_text(f">P#{h}#c:0-9\n{rc.apply(ref, edits)}\n")
    for arm, span in (("standard", 400), ("mc", 1600)):       # bubbles of one variant, and of four
        rows = []
        for s in range(1_900, SIZE - 2_000, span):
            e = min(s + span - 10, SIZE - 1_000)
            seqs = [rc.apply(ref[s:e], [(a - s, b - s, x) for a, b, x in h if s <= a and b <= e]) for h in haps]
            alts = sorted({x for x in seqs} - {ref[s:e]})
            if alts:
                gt = "/".join(str(([ref[s:e]] + alts).index(x)) for x in sorted(seqs, key=lambda x: ([ref[s:e]] + alts).index(x)))
                rows.append(f"chrT\t{START + s + 1}\t.\t{ref[s:e]}\t{','.join(alts)}\t.\t.\t.\tGT\t{gt}\n")
        (w / f"panels/{arm}.vcf").write_text(head + "X\n" + "".join(rows))
        (w / f"geno/P_{arm}.vcf").write_text(head + "P\n" + "".join(rows))
    (tmp_path / "sd.bed").write_text(f"chrT\t{START + 40_000}\t{START + 60_000}\nchrT\t{START + 90_000}\t{START + 110_000}\n")
    return w


@pytest.mark.skipif(not RTG, reason="rtg is not installed")
def test_right_genotypes_score_100_in_every_arm_whatever_the_size_of_its_bubbles(tmp_path, monkeypatch):
    pysam = pytest.importorskip("pysam"); pytest.importorskip("mappy")
    w = world(tmp_path)
    pysam.faidx(str(w / "ref.fa"))
    subprocess.run([RTG, "format", "-o", w / "sdf", w / "ref.fa"], check=True, capture_output=True)
    base = [str(w), "R", str(tmp_path / "sd.bed")]
    rc.main(["truth", str(w / "region.fa"), str(w / "truth/w"), str(tmp_path / "h1.fa"), str(tmp_path / "h2.fa")])
    for h in "12":                                            # judged where the assembly aligns in one piece
        shutil.copy(w / f"truth/w_P_{h}.bed", w / f"truth/r_P_{h}.bed")
    rc.main(["score", *base, str(tmp_path / "out"), "--rtg", RTG, "--arms", "standard,mc,pathwalk"])
    rows = [x.split("\t") for x in (tmp_path / "out/table.tsv").read_text().splitlines()[1:]]
    got = {r[2]: r[3:] for r in rows}
    n = int(got["mc"][2])
    assert n > 60 and got["mc"][1] == str(n) and got["mc"][3] == got["mc"][5] == "0" and got["standard"] == got["mc"]
    arms = json.loads((tmp_path / "out/score.json").read_text())["arms"]
    for size in arms["mc"]["found_by_vcfeval"].values():
        assert size["all"] == size["matched"] > 0
    for side in arms["mc"]["tolerant_rule"].values():
        assert {k: v["all"] - v["matched"] for k, v in side["50 bases to 1 kb"].items()} == {"deletion": 0, "insertion": 0}
    assert got["pathwalk"] == ["failed", str(n), "0", str(n), "0", "0"]     # no genotype file: no calls, and it is said
    rc.main(["score", *base, str(tmp_path / "out2"), "--rtg", RTG, "--arms", "mc,standard_keep", "--not-built", "standard_keep"])
    rows = [x.split("\t") for x in (tmp_path / "out2/table.tsv").read_text().splitlines()[1:]]
    assert {r[2]: r[3:] for r in rows} == {"mc": got["mc"], "standard_keep": ["not_built", str(n), "0", "0", "0", "0"]}
    # three people, one after another and side by side: the same files, and a progress file that names nobody
    for other in "QS":
        for x in [*w.glob("truth/*_P_*"), *w.glob("geno/P_*")]:
            shutil.copy(x, x.with_name(x.name.replace("P_", other + "_")))
    (w / "geno/S_mc.vcf").unlink()
    for jobs in "13":
        monkeypatch.setenv("REGION_CALLS_PROGRESS", str(tmp_path / f"progress{jobs}"))
        rc.main(["score", *base, str(tmp_path / f"jobs{jobs}"), "--rtg", RTG, "--arms", "standard,mc", "--jobs", jobs])
        assert (tmp_path / f"progress{jobs}").read_text().count("person done") == 3
    monkeypatch.delenv("REGION_CALLS_PROGRESS")
    one, three = ([(tmp_path / d / f).read_bytes() for f in ("table.tsv", "score.json")] for d in ("jobs1", "jobs3"))
    assert one == three and one[0].count(b"\n") == 7 and b"\tS\tmc\tfailed\t" in one[0]
    assert "stretches too complex" in (tmp_path / "progress3").read_text() and not (tmp_path / "jobs3/tmp").exists()
    for x in [*w.glob("truth/*_[QS]_*"), *w.glob("geno/[QS]_*")]:
        x.unlink()
    with pytest.raises(SystemExit, match="has files of it"):
        rc.main(["score", *base, str(tmp_path / "out2"), "--rtg", RTG, "--arms", "mc", "--not-built", "mc"])
    def people():
        rc.main(["people", *base, str(tmp_path / "people.json"), "--rtg", RTG])
        return json.loads((tmp_path / "people.json").read_text())
    alone = people()
    assert alone["people_who_count"] == 1 and not alone["passes"] and '"P"' not in json.dumps(alone)       # 15 are needed
    whole = alone["judged_share_of_duplicated_bases"]
    bed = (w / "truth/r_P_1.bed").read_text()
    (w / "truth/r_P_1.bed").write_text(f"chrT\t{START}\t{START + 58_000}\n")                              # 18 of the 40 kb in the two copies
    monkeypatch.setattr(rc.region_score, "MIN_PEOPLE", 1)
    less = people()
    assert whole > 0.9 and 0.35 < less["judged_share_of_duplicated_bases"] <= 0.45
    assert less["people_who_count"] == 1 and not less["passes"]
    (w / "truth/r_P_1.bed").write_text("")
    assert people()["people_who_count"] == 0
    rc.main(["score", *base, str(tmp_path / "out3"), "--rtg", RTG, "--arms", "mc"])
    assert len((tmp_path / "out3/table.tsv").read_text().splitlines()) == 1                                  # nobody to judge, no row
    (w / "truth/r_P_1.bed").write_text(bed)
    assert people()["passes"]
    rc.main(["check", *base, str(tmp_path / "check.json"), "--rtg", RTG, "--arms", "standard,mc", "--own", "truth/w"])
    out = json.loads((tmp_path / "check.json").read_text())
    assert out["passes"] and out["own_truth_against_the_published_alignment"]["f1"] == 100
    assert out["own_truth_against_the_published_alignment"]["people"] == 1 and not (tmp_path / "check_tmp").exists()
    rc.main(["check", *base, str(tmp_path / "check.json"), "--rtg", RTG, "--arms", "mc", "--own", "truth/nobody"])
    out = json.loads((tmp_path / "check.json").read_text())
    assert out["passes"] and out["own_truth_against_the_published_alignment"]["people"] == 0
    assert '"P"' not in json.dumps(out)
