import csv
import gzip
import json
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("pysam")
HERE = Path(__file__).resolve().parents[1] / "pipeline/benchmark/frontier/region_screen"
sys.path.insert(0, str(HERE))
import region_people as rp  # noqa: E402

COMP = str.maketrans("ACGT", "TGCA")
rng = random.Random(3)


def rand(n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def test_clear_end_steps_over_duplications_and_gaps():
    seq = "A" * 400_000
    seq = seq[:250_000] + "N" * 10 + seq[250_010:]
    of = lambda a, b: seq[a:b]
    assert rp.clear_end(200_000, 1, [], of) == (200_000, 245_000)
    assert rp.clear_end(210_000, 1, [], of) == (250_010, 295_010)
    assert rp.clear_end(200_000, 1, [(230_000, 260_000)], of) == (260_000, 305_000)
    assert rp.clear_end(300_000, -1, [], of) == (255_000, 300_000)
    assert rp.clear_end(290_000, -1, [(190_000, 195_000)], of) == (205_000, 250_000)
    assert rp.clear_end(30_000, -1, [], of) is None          # too near the chromosome's start
    assert rp.clear_end(380_000, 1, [], of) is None


def test_chains_on_both_strands(tmp_path):
    p = tmp_path / "x.gz"
    with gzip.open(p, "wt") as fh:   # the assembly is the first sequence of a chain, GRCh38 the second
        fh.write("##matrix\nchain 9 ctgA 5000 + 100 400 chr1 1000 + 200 490 1\n100 10 0\n190\n\n"
                 "chain 5 ctgB 5000 + 0 100 chr1 1000 - 500 600 2\n100\n\nchain 5 ctgC 5000 + 0 100 chr2 1000 + 200 300 3\n100\n")
    assert rp.in_chains(p, "chr1", 250, 350) == {"ctgA": [100, 150, 260]}
    assert rp.in_chains(p, "chr1", 400, 420) == {"ctgA": [20, 310, 330], "ctgB": [20, 80, 100]}


def build(tmp_path):
    """A chromosome with two unlike copies of 30 kb, and four haplotypes: like it, reversed, with a gap, and on two contigs."""
    copy = rand(30_000)
    other = "".join(("A" if x != "A" else "C") if i % 100 == 50 else x for i, x in enumerate(copy))
    left, mid, right = rand(120_000), rand(20_000), rand(120_000)
    ref = left + copy + mid + other + right
    a, b = len(left), len(left) + 80_000
    (tmp_path / "ref.fa").write_text(f">chr1\n{ref}\n")
    with gzip.open(tmp_path / "sd.bed.gz", "wt") as fh:
        fh.write(f"#x\nchr1\t{a}\t{a + 30_000}\nchr1\t{b - 30_000}\t{b}\n")
    n = len(ref)
    full = f"chain 9 {{c}} {n} + 0 {n} chr1 {n} {{s}} 0 {n} 1\n{n}\n"
    broken = f"chain 9 u {b} + 0 {b} chr1 {n} + 0 {b} 1\n{b}\n\nchain 9 v {n - b} + 0 {n - b} chr1 {n} + {b} {n} 2\n{n - b}\n"
    haps = {("P", "1"): ({"u": ref}, full.format(c="u", s="+"), a, "u"),
            ("P", "2"): ({"u": ref.translate(COMP)[::-1]}, full.format(c="u", s="-"), n - b, "u"),
            ("Q", "1"): ({"u": ref[:a + 40_000] + "N" * 100 + ref[a + 40_100:]}, full.format(c="u", s="+"), a, "u"),
            ("Q", "2"): ({"u": ref[:b], "v": ref[b:]}, broken, a, "u")}
    rows = []
    for (s, h), (seqs, chain, at, contig) in haps.items():
        d = tmp_path / f"{s}{h}"
        (d / "annotation/chains/minigraph-cactus").mkdir(parents=True)
        (d / "annotation/segdups").mkdir()
        (d / "asm.fa").write_text("".join(f">{s}#{h}#{c}\n{x}\n" for c, x in seqs.items()))
        subprocess.run(["bgzip", d / "asm.fa"], check=True)
        subprocess.run(["samtools", "faidx", d / "asm.fa.gz"], check=True)
        with gzip.open(d / "annotation/chains/minigraph-cactus/asm_vs_GRCh38.chain.gz", "wt") as fh:
            fh.write(chain)
        (d / "annotation/segdups/asm.segdups_eichler.bed").write_text(
            "#chr1\tstart1\tend1\taln_len\n" + "".join(f"{s}#{h}#{contig}\t{x}\t{x + 30_000}\t{30_000}\n" for x in (at, at + 50_000))
            + f"{s}#{h}#{contig}\t0\t9000\t9000\n")
        rows.append(["r", s, h, "asm", "u", "+", str(d / "asm.fa.gz")])
    with open(tmp_path / "haps.tsv", "w", newline="") as fh:
        csv.writer(fh, delimiter="\t").writerows([["region", "sample", "hap", "assembly", "contig", "strand", "url"], *rows])
    return ref, a, b


@pytest.mark.skipif(not all(map(shutil.which, ("cc", "minimap2", "samtools", "bgzip"))), reason="needs cc, minimap2 and samtools")
def test_people_who_cross_and_their_share(tmp_path, monkeypatch):
    ref, a, b = build(tmp_path)
    region = f"chr1:{a}-{b}"
    monkeypatch.setattr(rp, "CONTROLS", {})
    (tmp_path / "screen.json").write_text(json.dumps({"draw": {"g": [region]}, "draw_disease": {"g": [region, "chr1:10000-20000"]}}))
    run = lambda *x: rp.main([str(v) for v in x])
    t = tmp_path
    run("windows", t / "screen.json", t / "ref.fa", t / "sd.bed.gz", t / "w.json")
    win = json.loads((t / "w.json").read_text())
    assert win["windows"] == {region: ["chr1", a - 45_000, b + 45_000], "chr1:10000-20000": None}
    subprocess.run(["cc", "-O2", "-DBITS=20", "-o", t / "uw", HERE / "unique_words.c"], check=True)
    for i in range(4):
        run("person", t / "w.json", t / "ref.fa", t / "haps.tsv", i, t / "out", "--unique-words", t / "uw", "--tmp", t)
    got = [json.loads((t / f"out/{i}.json").read_text())[region] for i in range(4)]
    assert [g["why"] for g in got] == [None, None, "a gap (N) between the ends", "the ends lie on different contigs"]
    # one difference in every 100 bases: 61 of 100 lie under a word that holds a difference
    for g in got[:2]:
        assert g["duplicated"] == 60_000 and g["length"] == b - a + 90_000
        assert g["readable"] / g["duplicated"] == pytest.approx(0.61, abs=0.01)
    # without HPRC's chains and lists, zipped or not: the same sequences and reasons
    for d in ("P1", "P2", "Q1", "Q2"):
        (t / d / "annotation").rename(t / d / "hidden")
    subprocess.run(f"gzip -dc {t}/P2/asm.fa.gz > {t}/P2/asm.fasta", shell=True, check=True)
    (t / "haps2.tsv").write_text((t / "haps.tsv").read_text().replace("P2/asm.fa.gz", "P2/asm.fasta"))
    for i in range(4):
        run("person", t / "w.json", t / "ref.fa", t / "haps2.tsv", i, t / "plain", "--no-chains", "--tmp", t)
    plain = [json.loads((t / f"plain/{i}.json").read_text())[region] for i in range(4)]
    assert [g["why"] for g in plain] == [g["why"] for g in got] and "readable" not in plain[0]
    seq = "seq/" + region.replace(":", "_")
    assert all((t / "plain" / seq / f"{i}.fa").read_text() == (t / "out" / seq / f"{i}.fa").read_text() for i in range(2))
    for d in ("P1", "P2", "Q1", "Q2"):
        (t / d / "hidden").rename(t / d / "annotation")
    # a second list of regions: what is measured stays, and nothing is fetched when nothing is new
    kept = json.loads((t / "out/0.json").read_text())
    kept[region]["length"] = -1
    (t / "out/0.json").write_text(json.dumps(kept))
    inner = f"chr1:{a}-{a + 30_000}"
    (t / "w2.json").write_text(json.dumps({**win, "windows": {**win["windows"], inner: ["chr1", a - 45_000, b + 45_000]}}))
    run("person", t / "w2.json", t / "ref.fa", t / "haps.tsv", 0, t / "out", "--unique-words", t / "uw", "--tmp", t)
    more = json.loads((t / "out/0.json").read_text())
    assert more[region] == kept[region] and more[inner] == got[0]
    monkeypatch.setattr(rp.subprocess, "run", lambda *x, **k: pytest.fail("nothing is new"))
    run("person", t / "w2.json", t / "ref.fa", t / "haps.tsv", 0, t / "out", "--unique-words", t / "uw", "--tmp", t)
    monkeypatch.undo()
    monkeypatch.setattr(rp, "CONTROLS", {})
    monkeypatch.setattr(rp, "WANTED", {"draw": 11, "draw_disease": 2})
    (t / "out/0.json").write_text(json.dumps({region: got[0]}))
    run("input", t / "w.json", t / "ref.fa", t / "haps.tsv", t / "out", region, t / "in.fa")
    seqs = (t / "in.fa").read_text().split(">")[1:]
    assert [s.split("\n")[0].split(":")[0] for s in seqs] == ["GRCh38#0#chr1", "P#1#u", "P#2#u_rc"]
    assert len({"".join(s.split("\n")[1:]) for s in seqs}) == 1          # the reversed one is turned round
    run("summary", t / "w.json", t / "haps.tsv", t / "out", t / "sum.json")
    assert json.loads((t / "sum.json").read_text())["regions"][region]["passes"] is False
    monkeypatch.setattr(rp, "PEOPLE", 1)
    monkeypatch.setattr(rp, "WANTED", {"draw": 1, "draw_disease": 1})
    run("summary", t / "w.json", t / "haps.tsv", t / "out", t / "sum.json")
    out = json.loads((t / "sum.json").read_text())
    x = out["regions"][region]
    assert x["passes"] and x["people_with_both_haplotypes"] == 1 and x["haplotypes_that_cross"] == 2
    assert out["use"] == {"draw, g": [region], "draw_disease, g": [None]}   # among the first four drawn, and the next one fails
    assert "P#" not in json.dumps(out)


def test_the_disease_set_avoids_the_first_four_drawn_and_not_later_ones(monkeypatch):
    names = list("abcdefg")
    cross = {"why": None, "length": 9, "in_grch38": 9, "duplicated": 10}
    results = [{**{n: {**cross, "readable": 5} for n in names}, "a": {**cross, "readable": 1}} for _ in range(2)]
    monkeypatch.setattr(rp, "WANTED", {"draw": 11, "draw_disease": 2})
    monkeypatch.setattr(rp, "PEOPLE", 1)
    win = {"windows": {n: ["chr1", 0, 9] for n in names}, "lists": {"draw, g": names, "draw_disease, g": ["b", "f", "g"]}}
    use = rp.summary(win, [{"sample": "P", "hap": h} for h in "12"], results)["use"]
    assert use["draw, g"] == ["b", "c", "d", "e", "f", "g"]   # a fails and is replaced; all are looked at, so the group stays short
    assert use["draw_disease, g"] == ["f", "g"]                                                    # f is in both sets


def test_a_larger_study_keeps_the_regions_of_the_first_and_goes_on_in_the_drawn_order():
    """On the published counts: the first eleven of each group are those of the study with ten a group."""
    results = HERE.parents[3] / "docs/results"
    screen, had = (json.loads((results / f"region_{x}.json").read_text()) for x in ("screen", "people"))
    for group, order in screen["draw"].items():
        first = [r for r in order[:24] if had["regions"][r]["passes"]][:11]
        assert had["use"][f"draw, {group}"][:11] == first
    assert rp.WANTED["draw"] is None and rp.CHECKED["draw"] is None   # all that pass are listed, so none is left out in between


def test_the_study_takes_the_first_of_each_group_without_the_development_region(capsys, tmp_path):
    windows = {r: f"chr1:0-{n}" for r, n in zip("abcdefgh", (9, 5, 7, 6, 9, 8, 3, 4))}
    totals = {"regions": {f"chr1:{r}": {"window": w} for r, w in windows.items()},
              "use": {"draw, x": ["chr1:a", "chr1:b", "chr1:c"], "draw, y": ["chr1:e", "chr1:f"], "draw_disease, x": ["chr1:c", "chr1:g"],
                      "draw_disease, y": [None, "chr1:h"]}}
    assert rp.study(totals, [1, 1]) == ["chr1:f", "chr1:c", "chr1:b", "chr1:h", "chr1:g"]   # longest first, c once
    assert rp.study(totals, [2, 2]) == rp.study(totals, [1, 1]) and "draw, y: only 1 of 2" in capsys.readouterr().err
    assert rp.study(totals, [1, 1], ["chr1:b"]) == ["chr1:f", "chr1:c", "chr1:h", "chr1:g"]   # the next of the group takes its place
    assert rp.study(totals, [1, 1], only_random=True) == ["chr1:f", "chr1:b"]                  # c is third in the order and here for its gene
    assert rp.study(totals, [1, 1], ["chr1:b"], True) == ["chr1:f", "chr1:c"]                  # and random once b is out
    with pytest.raises(SystemExit):
        rp.study(totals, [1])
    (tmp_path / "t.json").write_text(json.dumps(totals))
    judged = [{"region": f"chr1:{r}", "passes": r != "b"} for r in "bcfgh"]
    run = lambda x: ((tmp_path / "j.json").write_text(json.dumps(x)), rp.main(["study", str(tmp_path / "t.json"), "1", "1", "--judged", str(tmp_path / "j.json")]))  # noqa: E731
    run(judged)
    assert capsys.readouterr().out.split() == ["chr1:f", "chr1:c", "chr1:h", "chr1:g"]
    with pytest.raises(SystemExit, match="chr1:c"):
        run(judged[:1] + judged[2:])   # c would take b's place and was never judged
