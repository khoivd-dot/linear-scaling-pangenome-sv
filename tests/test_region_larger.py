import json
import os
import random
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier", "region_screen"))
import region_larger as w  # noqa: E402

A, B, C, D, E = (5, "A", "T"), (6, "C", "G"), (7, "G", "T"), (95, "T", "C"), (9, "A", "G")
R = "chr1:0-100"
MORE = [f"N{i}" for i in range(30)]


def hap(changes=(), judged=((0, 100),), crosses=True):
    return {"judged": judged, "changes": changes, "crosses": crosses}


def files(tmp_path, people, ten):
    folder = tmp_path / "t" / R.replace(":", "_") / "truth"
    folder.mkdir(parents=True); (tmp_path / "haps").mkdir()
    panel = tmp_path / "p" / R.replace(":", "_") / "cut" / "pathwalk_exact"
    panel.mkdir(parents=True); (panel / "uncut.vcf").write_text("##x\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP0\tP1\n")
    for who, two in people.items():
        for h, x in zip("12", two):
            (tmp_path / "haps" / f"{who}_{h}.json").write_text(json.dumps({R: x}))
    for who, two in ten.items():
        for h, rows in zip("12", two):
            (folder / f"r_{who}_{h}.vcf").write_text("#\n" + "".join(f"chr1\t{p}\t.\t{r}\t{a}\n" for p, r, a in rows))
            (folder / f"r_{who}_{h}.bed").write_text("chr1\t0\t90\n")
    (tmp_path / "more").write_text("\n".join(MORE)); (tmp_path / "r").write_text(json.dumps({"regions": [R]}))
    w.count(*(str(tmp_path / x) for x in ("r", "more", "haps", "p", "t", "out")))
    return json.loads((tmp_path / "out").read_text())


def test_count(tmp_path):
    people = {n: [hap(), hap()] for n in ["P0", "P1", *MORE]}
    people["P1"] = [hap(), hap([A], crosses=False)]      # in our panel, whatever the alignment says about crossing
    people["N3"] = [hap([B, E]), hap()]
    people["N4"] = [hap([C]), hap(crosses=False)]        # cannot enter
    people["X"] = [hap([A, B]), hap([A, C, D])]          # D: the trial did not judge that place
    got = files(tmp_path, people, {"X": ([A], [A, B])})
    row = got["regions"][R]
    assert row["true"] == 3 and row["haplotypes"] == {"40": 4, "100": 62}
    assert row["percent_in_none"] == {"40": 66.67, "60": 55.56, "80": 44.44, "100": 33.33}    # B stays missing with chance 2/3, then 1/3
    assert row["with_the_trials_truth"] == {"true": 2, "percent_in_none": {"40": 50, "60": 33.33, "80": 16.67, "100": 0}}
    assert row["offered_and_in_none_of_the_ten"] == {"40": 0, "100": 1} and row["panel_people_who_cross_by_the_alignments"] == 1
    assert got["answer"] == "find the reason first" and "N3" not in json.dumps(got)


def test_check_comes_before_the_new_people(tmp_path):
    many = [(i, "A", "T") for i in range(1, 21)]
    people = {n: [hap(), hap()] for n in MORE} | {"P0": [hap(many[:18]), hap()], "P1": [hap(), hap()], "X": [hap(many), hap()]}
    files(tmp_path, people, {"X": (many, [])})
    for n in MORE:
        for h in "12":
            os.remove(tmp_path / "haps" / f"{n}_{h}.json")
    where = [str(tmp_path / x) for x in ("r", "haps", "p", "t", "check")]
    w.check(*where)                                                          # 10% in none, everybody crosses
    got = json.loads((tmp_path / "check").read_text())
    assert got["panel_people_who_cross_percent"] == 100 and got["mean_percent_in_none_at_40"] == 10
    for bad in ([hap(many[:18]), hap(crosses=False)], [hap(many[:10]), hap()]):   # one of two does not cross; half in none
        (tmp_path / "haps" / "P0_1.json").write_text(json.dumps({R: bad[0]})); (tmp_path / "haps" / "P0_2.json").write_text(json.dumps({R: bad[1]}))
        with pytest.raises(SystemExit, match="stopped"):
            w.check(*where)


def test_nobody_lends_to_their_own_truth(tmp_path):
    with pytest.raises(AssertionError):
        files(tmp_path, {n: [hap(), hap()] for n in ["P0", "P1", *MORE]}, {"N3": ([A], [])})


@pytest.mark.parametrize("shares, answer", [([(10, 7), (10, 8), (10, 9)], "build"), ([(10, 1), (10, 9.5), (10, 9.5)], "stop"), ([(10, 8.5)] * 3, "stop"),
                                            ([(5, 1)] * 3, "find the reason first"), ([(16, 9)] * 3, "find the reason first")])
def test_answer(shares, answer):
    rows = {i: {k: v for k in ("percent_in_none",) for v in [{40: a, 60: a, 80: b, 100: b}]} for i, (a, b) in enumerate(shares)}
    for r in rows.values():
        r["with_the_trials_truth"] = dict(r)
    assert w.summary(rows)["answer"] == answer


def test_take(tmp_path):
    pysam = pytest.importorskip("pysam")
    import truth_calls
    rng = random.Random(3)
    ref = "".join(rng.choices("ACGT", k=400_000))
    fa = tmp_path / "g.fa"; fa.write_text(f">chr1\n{ref}\n"); pysam.faidx(str(fa))
    (tmp_path / "r").write_text('{"regions": ["chr1:150000-250000"]}')
    (tmp_path / "w").write_text('{"regions": {"chr1:150000-250000": {"window": "chr1:105000-295000"}}}')

    def run(*parts):
        """parts: (contig, reference start, length, bases clipped before it, reverse)"""
        bam = str(tmp_path / "x.bam")
        with pysam.AlignmentFile(bam, "wb", reference_names=["chr1"], reference_lengths=[len(ref)]) as fh:
            for name, at, n, clip, back in sorted(parts, key=lambda x: x[1]):
                q = list(ref[at:at + n])
                if at <= 200_000 < at + n:
                    q[200_000 - at] = "A" if q[200_000 - at] != "A" else "C"
                a = pysam.AlignedSegment(fh.header); a.query_name, a.reference_id, a.reference_start, a.mapping_quality, a.is_reverse = name, 0, at, 60, back
                a.query_sequence = "".join(q); a.cigartuples = ([(5, clip)] if clip else []) + [(0, n)]
                fh.write(a)
        pysam.index(bam)
        w.take(bam, str(fa), str(tmp_path / "r"), str(tmp_path / "w"), str(tmp_path / "h"))
        got = json.loads((tmp_path / "h.json").read_text())["chr1:150000-250000"]
        truth_calls.main([bam, str(fa), "chr1", "150000", "250000", str(tmp_path / "t")])
        assert [tuple(x) for x in got["changes"]] == [(int(f[1]), f[3], f[4]) for f in w.records(str(tmp_path / "t.vcf"))]
        with open(tmp_path / "t.bed") as fh:
            assert got["judged"] == [list(map(int, x.split()[1:])) for x in fh]
        return got
    whole = run(("c", 50_000, 300_000, 0, False))
    assert whole["crosses"] and len(whole["changes"]) == 1
    assert run(("c", 50_000, 130_000, 0, True), ("c", 190_000, 150_000, 140_000, True))["crosses"]            # one contig in two pieces
    assert not run(("c", 50_000, 130_000, 0, False), ("c", 190_000, 150_000, 900_000, False))["crosses"]      # far too much between them
    assert not run(("c", 50_000, 130_000, 0, False), ("d", 190_000, 150_000, 140_000, False))["crosses"]      # two contigs
    assert not run(("c", 50_000, 130_000, 0, False), ("c", 190_000, 150_000, 140_000, True))["crosses"]       # two strands
    twice = run(("c", 50_000, 300_000, 0, False), ("d", 100_000, 120_000, 0, False))                          # one end twice
    assert not twice["crosses"] and twice["changes"] == []
