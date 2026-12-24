"""The SMN and CYP2D6 development pilot's helpers, on invented people and sequence."""
import json
import os
import random
import subprocess
import sys

import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
pysam = pytest.importorskip("pysam")
pytest.importorskip("mappy")
from gene_benchmark import copy_evidence as ce, locus_pilot as pilot  # noqa: E402
from pathwalk_call import revcomp  # noqa: E402

rnd = random.Random(5)
rs = lambda n: "".join(rnd.choices("ACGT", k=n))  # noqa: E731


def person(name, role, family=None, **kw):
    return dict(sample=name, family_cluster=family or "F" + name, role=role, reads="" if role == "panel" else "x.cram",
                partition="panel" if role == "panel" else "development", **kw)


PEOPLE = [person("p", "panel"), person("t", "thresholds"), person("s", "test")]
HAPS = [dict(locus=x, sample="p", hap=h, contig="c", url="u") for x in pilot.LOCI for h in "12"]


def test_check_accepts_separate_roles_and_refuses_any_mix():
    assert pilot.check(PEOPLE, HAPS) == []
    bad = lambda people=PEOPLE, haps=HAPS: pilot.check(people, haps)  # noqa: E731
    assert bad([*PEOPLE, person("t", "test")])                                        # both roles at once
    assert bad([*PEOPLE, person("u", "test", "Ft")]) == ["a family is in more than one role"]
    assert bad([*PEOPLE, person("u", "panel", "Fs")])                                 # a test person's relative in the panel
    assert bad(PEOPLE[:2]) == ["a role has nobody"]
    assert bad(haps=[*HAPS, dict(HAPS[0], sample="s")]) and bad(haps=HAPS[1:])        # a test person in the graph; a haplotype short
    assert bad([dict(PEOPLE[0], partition="development"), *PEOPLE[1:]]) == ["partition and role disagree"]


def test_controls_keep_their_distance_and_avoid_duplications():
    mb = 1_000_000
    w = pilot.control_windows(20 * mb, 10 * mb, 11 * mb, [(12 * mb + 5, 12 * mb + 9)])
    assert len(w) == pilot.CONTROLS and all(b - a == pilot.CONTROL_BP for a, b in w)
    assert all(b <= 9 * mb or a >= 12 * mb for a, b in w) and (12 * mb, 12 * mb + pilot.CONTROL_BP) not in w
    with pytest.raises(SystemExit):
        pilot.control_windows(3 * mb, mb, 2 * mb, [])


def test_every_candidate_rule_is_valid(tmp_path):
    pilot.rules(tmp_path)
    got = [json.loads(p.read_text()) for p in tmp_path.iterdir()]
    assert len(got) == len(pilot.K) * len(pilot.MOLECULES) and all(ce.Rule(**r) for r in got)


@pytest.fixture
def genome(tmp_path, monkeypatch):
    gene = rs(3000)
    chrom = rs(2_000_000)
    other = gene[:1400] + ("A" if gene[1400] != "A" else "C") + gene[1401:]
    s = 1_000_000
    chrom = chrom[:s + 5000] + gene + rs(4000) + other + chrom[s + 15000:]
    locus = {"chrom": "chr5", "start": s, "end": s + 20_000, "convertible": {"SMN1": s + 6400},
             "genes": {"SMN1": [s + 5000, s + 8000, "+"], "SMN2": [s + 12000, s + 15000, "+"]}}
    monkeypatch.setattr(pilot, "LOCI", {"SMN": locus})
    monkeypatch.setattr(pilot, "CONTROL_STEP", 100_000)
    far = revcomp(gene[100:200])   # part of the gene, on the other strand of another chromosome
    fa = tmp_path / "g.fa"
    fa.write_text(f">chr5\n{chrom}\n>chr9\n{rs(500)}{far}{rs(500)}\n>chr5_X_alt\n{gene}\n>HLA-A\n{gene}\n")
    (tmp_path / "sd.bed").write_text("chr5\t0\t10\n")
    pilot.setup("SMN", str(fa), str(tmp_path / "sd.bed"), str(tmp_path / "SMN"))
    return fa, chrom, gene, other


def test_setup_and_genome_count(genome, tmp_path):
    fa, chrom, gene, other = genome
    n = max(pilot.K) - 1
    conv = (tmp_path / "SMN" / "convertible.fa").read_text().replace("\n", "")
    assert gene[1400 - n:1400] + gene[1400] in conv and gene[1400 - n:1400] + other[1400] in conv   # the base as each gene has it
    regions = (tmp_path / "SMN" / "regions.txt").read_text().split()
    assert len(regions) == 1 + pilot.CONTROLS + 1 and regions[-1] == "chr5_X_alt"
    want = {31: ce.kmers(gene, 31), 51: ce.kmers(gene, 51)}
    for k, v in want.items():
        (tmp_path / f"w{k}").write_text("\n".join(v))
    pilot.count(str(fa), str(tmp_path / "found"), [str(tmp_path / f"w{k}") for k in want], [str(tmp_path / "SMN" / "keep.bed")])
    for k in want:   # the locus itself, its alternate version and the HLA record do not count as elsewhere
        assert set((tmp_path / "found" / f"found.k{k}.txt").read_text().split()) == ce.kmers(gene[100:200], k)


def test_a_gene_kmer_that_lies_in_a_control_window_marks_no_gene():
    r = random.Random(6)
    rs = lambda n: "".join(r.choice("ACGT") for _ in range(n))  # noqa: E731
    one = rs(3000); two = "".join("ACGT"[("ACGT".index(c) + 1) % 4] if i % 150 == 60 else c for i, c in enumerate(one))
    region = rs(500) + one + rs(500) + two + rs(500)
    genes = [ce.Gene("SMN1", 500, 3500, "+"), ce.Gene("SMN2", 4000, 7000, "+")]
    ex = {("P", h): {"calls": [], "missing": [], "unphased": [], "unusable": []} for h in "12"}
    piece = one[30:100]
    p = ce.prepare(region, genes, ex, ce.Rule(k=31, min_molecules=2, **pilot.FIXED), controls=(rs(2000) + piece + rs(2000), rs(4000)))
    dup = ce.kmers(piece, 31)
    assert "SMN1" in p["markers"].genes.values() and not dup & set(p["markers"].genes) and not dup & p["controls"]


def test_totals_add_people_and_drop_what_describes_one(tmp_path):
    for who, n in (("a", 2), ("b", 3)):
        d = tmp_path / "in" / "build1" / "k31m2" / who
        d.mkdir(parents=True)
        (d / "matched.json").write_text(json.dumps({"readout": {"B+": {
            "panel": {"copies": 4}, "reasons": {"gene_resolved": n}, "rule_sha256": "x", "gene_depth": {"SMN1": {"copies": n}}}}}))
    pilot.totals(str(tmp_path / "in"), str(tmp_path / "out.json"))
    text = (tmp_path / "out.json").read_text()
    assert json.loads(text)["readouts"]["build1/k31m2"]["B+"]["reasons"] == {"gene_resolved": 5} and "depth" not in text


@pytest.mark.parametrize("arm, kept, veto", [("B+", 49, False), ("B+", 50, True), ("D", 0, True)])
def test_the_veto_of_unnamed_copies_ends_when_a_gene_loses_over_half_of_its_markers(tmp_path, arm, kept, veto):
    """Also on one build and at one k only. D decides nothing, and a gene without markers either way does not count."""
    for b in "12":
        for k in pilot.K:
            for m in pilot.MOLECULES:
                x = {a: {"panel": {"kmers_that_mark": {"SMN1": 80, "SMN2": 0}, "kmers_that_mark_without_the_veto": {"SMN1": 100, "SMN2": 0}}}
                     for a in ("A+", "B+", "C+", "D")}
                if (b, k) == ("2", pilot.K[-1]):
                    x[arm]["panel"]["kmers_that_mark"]["SMN1"] = kept
                (tmp_path / f"SMN{b}.k{k}m{m}.json").write_text(json.dumps({"arms": x}))
    pilot.panels("SMN", str(tmp_path), str(tmp_path / "out.json"))
    r = json.loads((tmp_path / "out.json").read_text())
    assert r["unnamed_copies_keep_their_veto"] is veto and r["lowest_share_of_markers_kept"][0] == (kept / 100 if arm == "B+" else 0.8)
    (tmp_path / f"SMN1.k{pilot.K[0]}m{pilot.MOLECULES[0]}.json").unlink()
    with pytest.raises(SystemExit, match="17 panel files"):
        pilot.panels("SMN", str(tmp_path), str(tmp_path / "out.json"))


def test_unknown_share_counts_dropped_partly_unknown_and_joined_records(tmp_path, monkeypatch):
    """Gene of 100 bases, two haplotypes. A marks two neighbouring records of haplotype 2; B compared it from 60 on."""
    (tmp_path / "in.fa").write_text(">GRCh38#0#chr5:1000-1400\n" + "ACGT" * 100 + "\n>p#1#c:0-400\n" + "ACGT" * 100 + "\n>p#2#c:0-400\n" + "ACGT" * 100 + "\n")
    (tmp_path / "genes.tsv").write_text("G1\tchr5\t1100\t1200\t+\nG2\tchr5\t1290\t1390\t+\n")
    head = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tp\n"
    rec = "chr5\t{}\t.\tA\tC\t.\t.\t.\tGT\t{}\n"
    (tmp_path / "A.vcf").write_text(head + "".join(rec.format(p + 1, g) for p, g in ((1080, "1|0"), (1120, "0|."), (1160, "0|."), (1180, "1|0"))))
    (tmp_path / "B.vcf").write_text(head + rec.format(1081, "1|0"))
    (tmp_path / "e.json").write_text(json.dumps({"arms": {a: {"vcf": a + ".vcf"} for a in "AB"}}))
    ex = {a: pilot.arms.read_export(str(tmp_path / f"{a}.vcf"), "chr5", 1000, 400) for a in "AB"}
    cov = {"A": None, "B": {("p", "1"): [(0, 400)], ("p", "2"): [(160, 290)]}}
    monkeypatch.setattr(pilot.arms, "matched", lambda *_: ([], {}, ex, cov))
    pilot.unknown(str(tmp_path / "in.fa"), str(tmp_path / "e.json"), str(tmp_path / "genes.tsv"), str(tmp_path / "o.json"))
    r = json.loads((tmp_path / "o.json").read_text())["arms"]
    assert r["A"]["genes"]["G1"] == {"copies": 2, "copies_dropped": 0, "copies_partly_unknown": 1, "bp": 200, "unknown_bp": 2, "joined_unknown_bp": 41}
    assert (r["A"]["unknown_share"], r["A"]["joined_unknown_share"]) == (0.005, 0.1025)
    assert r["B"]["genes"]["G1"]["unknown_bp"] == 60 and r["B"]["genes"]["G2"]["copies_dropped"] == 1
    assert r["B"]["unknown_share"] == r["B"]["joined_unknown_share"] == 0.4


def cut(tmp_path, locus, contig, start=0, end=0):
    """one_hap for one contig, at a locus with this GRCh38 sequence."""
    if subprocess.run(["which", "minimap2"], capture_output=True).returncode:
        pytest.skip("needs minimap2")
    pilot.write_ends(str(tmp_path / "ends.fa"), locus)
    (tmp_path / "c").write_text(f">p#1#c\n{contig}\n")
    pysam.faidx(str(tmp_path / "c"))
    row = dict(sample="p", hap="1", contig="c", start=str(start), end=str(end), url=str(tmp_path / "c"))
    return pilot.one_hap("SMN", str(tmp_path / "ends.fa"), len(locus), str(tmp_path), row)


@pytest.mark.parametrize("flip", [False, True])
def test_a_haplotype_is_cut_at_the_two_ends_whatever_lies_between(genome, tmp_path, flip):
    _, chrom, *_ = genome
    s = 1_000_000
    left, block, mid, right = chrom[s:s + 60_000], chrom[s + 60_000:s + 130_000], chrom[s + 130_000:s + 160_000], chrom[s + 160_000:s + 220_000]
    locus = left + block + mid + block + right      # a duplicated block, as at SMN
    for middle in (block + mid + block, revcomp(block + mid + block), block, revcomp(block), block + mid + revcomp(block)):
        want = left + middle + right
        contig = chrom[s - 9_000:s] + want + chrom[s + 220_000:s + 227_000]
        name, seq = cut(tmp_path, locus, revcomp(contig) if flip else contig)
        assert (name, seq) == (f"p#1#c{'_rc' if flip else ''}:9000-{9000 + len(want)}", want)


def test_a_contig_that_stops_short_or_holds_an_end_twice_fails(genome, tmp_path):
    _, chrom, *_ = genome
    s, n = 1_000_000, 200_000
    locus = chrom[s:s + n]
    assert cut(tmp_path, locus, chrom[s - 9_000:s + 140_000]) == (None, "the right end of the locus is not on the contig")
    assert cut(tmp_path, locus, locus + chrom[s:s + 50_000]) == (None, "the left end of the locus is on the contig more than once")
    assert cut(tmp_path, locus, locus[:150_000] + revcomp(locus[150_000:])) == (None, "the two ends of the locus lie on different strands")
    assert "bp apart" in cut(tmp_path, locus, locus[:45_000] + locus[-45_000:])[1]


@pytest.mark.parametrize("flip", [False, True])
def test_only_the_contig_around_the_genes_is_used_and_the_names_keep_the_contigs_positions(genome, tmp_path, monkeypatch, flip):
    _, chrom, *_ = genome
    s, a, b, n = 1_000_000, 700_000, 1_250_000, 100_000
    contig = chrom[a:b]
    start, end = s + 45_000 - a, s + 49_000 - a
    if flip:
        contig, start, end = revcomp(contig), len(contig) - end, len(contig) - start
    whole = cut(tmp_path, chrom[s:s + n], contig, start, end)
    monkeypatch.setattr(pilot, "AROUND_BP", 80_000)
    assert len(pilot.fetch(str(tmp_path / "c"), "c", start, end)[3]) == 164_000
    assert cut(tmp_path, chrom[s:s + n], contig, start, end) == whole == (
        f"p#1#c{'_rc' if flip else ''}:{s - a}-{s - a + n}", chrom[s:s + n])


def test_the_input_stops_when_a_cut_moves_or_an_end_is_duplicated(tmp_path, monkeypatch):
    if subprocess.run(["which", "minimap2"], capture_output=True).returncode:
        pytest.skip("needs minimap2")
    chrom, s, n = rs(2_000_000), 1_000_000, 100_000
    monkeypatch.setattr(pilot, "LOCI", {"SMN": {"chrom": "chr5", "start": s, "end": s + n, "genes": {"SMN1": [s + 40_000, s + 50_000, "+"]}, "convertible": {}}})
    monkeypatch.setattr(pilot, "CONTROL_STEP", 100_000)
    (tmp_path / "g.fa").write_text(f">chr5\n{chrom}\n")
    (tmp_path / "c.fa").write_text(f">p#1#c\n{chrom[s - 7_000:s + n + 9_000]}\n")
    for x in ("g.fa", "c.fa"):
        pysam.faidx(str(tmp_path / x))
    (tmp_path / "haps.tsv").write_text("\t".join(pilot.HAPS_COLUMNS) + f"\nSMN\tp\t1\tc\t47000\t57000\t{tmp_path / 'c.fa'}\n")
    run = lambda *x: pilot.fasta("SMN", str(tmp_path / "haps.tsv"), str(tmp_path / "g.fa"), str(tmp_path), str(tmp_path / "in.fa"), *x)  # noqa: E731
    cuts = tmp_path / "cuts.tsv"
    cuts.write_text("locus\tsample\thap\tstart\tend\nSMN\tp\t1\t7050\t107000\n")
    run(str(cuts))
    assert f">p#1#c:7000-{7000 + n}\n" in (tmp_path / "in.fa").read_text()
    (tmp_path / "in.fa").unlink()
    cuts.write_text("locus\tsample\thap\tstart\tend\nSMN\tp\t1\t7000\t108000\n")
    with pytest.raises(SystemExit, match=r"(?s)1 of 1 cuts differ.*\+0 and -1000 bp"):
        run(str(cuts))
    assert not (tmp_path / "in.fa").exists()
    for bed, ok in (("30000\t60000", True), ("90000\t99000", False)):
        a, b = (s + int(x) for x in bed.split("\t"))
        (tmp_path / "sd.bed").write_text(f"chr5\t{a}\t{b}\n")
        if ok:
            pilot.setup("SMN", str(tmp_path / "g.fa"), str(tmp_path / "sd.bed"), str(tmp_path / "x"))
        else:
            with pytest.raises(SystemExit, match="overlaps a segmental duplication"):
                pilot.setup("SMN", str(tmp_path / "g.fa"), str(tmp_path / "sd.bed"), str(tmp_path / "x"))
