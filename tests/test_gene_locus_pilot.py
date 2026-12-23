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


def test_totals_add_people_and_drop_what_describes_one(tmp_path):
    for who, n in (("a", 2), ("b", 3)):
        d = tmp_path / "in" / "build1" / "k31m2" / who
        d.mkdir(parents=True)
        (d / "matched.json").write_text(json.dumps({"readout": {"B+": {
            "panel": {"copies": 4}, "reasons": {"gene_resolved": n}, "rule_sha256": "x", "gene_depth": {"SMN1": {"copies": n}}}}}))
    pilot.totals(str(tmp_path / "in"), str(tmp_path / "out.json"))
    text = (tmp_path / "out.json").read_text()
    assert json.loads(text)["readouts"]["build1/k31m2"]["B+"]["reasons"] == {"gene_resolved": 5} and "depth" not in text


def test_a_haplotype_is_cut_at_the_locus_and_one_that_stops_short_fails(genome, tmp_path):
    if subprocess.run(["which", "minimap2"], capture_output=True).returncode:
        pytest.skip("needs minimap2")
    fa, chrom, *_ = genome
    s = 1_000_000
    region = tmp_path / "r.fa"
    region.write_text(f">GRCh38#0#chr5:{s}-{s + 20000}\n{chrom[s:s + 20000]}\n")
    for name, seq in (("whole", revcomp(chrom[s - 9000:s + 27000])), ("short", chrom[s - 9000:s + 14000])):
        (tmp_path / name).write_text(f">p#1#{name}\n{seq}\n")
        pysam.faidx(str(tmp_path / name))
    row = lambda c: dict(sample="p", hap="1", contig=c, start="12000", end="15000", url=str(tmp_path / c))  # noqa: E731
    name, seq = pilot.one_hap("SMN", str(region), str(tmp_path), row("whole"))
    assert seq == chrom[s:s + 20000] and name == "p#1#whole_rc:9000-29000"
    assert pilot.one_hap("SMN", str(region), str(tmp_path), row("short"))[0] is None


@pytest.mark.parametrize("flip", [False, True])
def test_only_the_contig_around_the_genes_is_used_and_the_names_keep_the_contigs_positions(genome, tmp_path, monkeypatch, flip):
    if subprocess.run(["which", "minimap2"], capture_output=True).returncode:
        pytest.skip("needs minimap2")
    fa, chrom, *_ = genome
    s, a, b = 1_000_000, 900_000, 1_050_000
    region = tmp_path / "r.fa"
    region.write_text(f">GRCh38#0#chr5:{s}-{s + 20000}\n{chrom[s:s + 20000]}\n")
    contig = chrom[a:b]
    (tmp_path / "c").write_text(f">p#1#c\n{revcomp(contig) if flip else contig}\n")
    pysam.faidx(str(tmp_path / "c"))
    genes = (s + 5000 - a, s + 9000 - a)
    start, end = (b - a - genes[1], b - a - genes[0]) if flip else genes
    row = dict(sample="p", hap="1", contig="c", start=str(start), end=str(end), url=str(tmp_path / "c"))
    whole = pilot.one_hap("SMN", str(region), str(tmp_path), row)
    monkeypatch.setattr(pilot, "AROUND_BP", 30_000)
    assert len(pilot.fetch(row["url"], "c", start, end)[3]) == 64_000
    part = pilot.one_hap("SMN", str(region), str(tmp_path), row)
    assert part == whole == (f"p#1#c{'_rc' if flip else ''}:{s - a}-{s - a + 20000}", chrom[s:s + 20000])


@pytest.mark.parametrize("flip", [False, True])
def test_a_haplotype_whose_middle_is_inverted_is_cut_at_the_two_ends(genome, tmp_path, flip):
    if subprocess.run(["which", "minimap2"], capture_output=True).returncode:
        pytest.skip("needs minimap2")
    fa, chrom, *_ = genome
    s, n = 1_000_000, 200_000
    region = tmp_path / "r.fa"
    region.write_text(f">GRCh38#0#chr5:{s}-{s + n}\n{chrom[s:s + n]}\n")
    locus = chrom[s:s + 20_000] + revcomp(chrom[s + 20_000:s + 170_000]) + chrom[s + 170_000:s + n]
    contig = chrom[s - 5_000:s] + locus + chrom[s + n:s + n + 7_000]
    (tmp_path / "c").write_text(f">p#1#c\n{revcomp(contig) if flip else contig}\n")
    pysam.faidx(str(tmp_path / "c"))
    row = dict(sample="p", hap="1", contig="c", start="60000", end="90000", url=str(tmp_path / "c"))
    name, seq = pilot.one_hap("SMN", str(region), str(tmp_path), row)
    assert (name, seq) == (f"p#1#c{'_rc' if flip else ''}:5000-{5000 + n}", locus)


def paf(path, *rows, size=100_000):
    path.write_text("".join(f"c\t200000\t{qs}\t{qe}\t{strand}\tr\t{size}\t{ts}\t{te}\t{te - ts}\t{te - ts}\t{q}\ttp:A:P\tcg:Z:{te - ts}=\n"
                            for ts, te, strand, qs, qe, q in rows))
    return str(path)


def test_an_end_is_placed_by_the_only_alignment_there_whatever_its_quality(tmp_path):
    left, right = (0, 30_000, "+", 5_000, 35_000, 60), (70_000, 100_000, "+", 75_000, 105_000, 6)
    middle, stray = (30_000, 70_000, "-", 35_000, 75_000, 60), (90_000, 100_000, "+", 180_000, 190_000, 1)
    p = tmp_path / "x.paf"
    assert pilot.ends(paf(p, left, middle, right)) == (5_000, 105_000, "+")
    assert pilot.ends(paf(p, left, middle, right, stray)) == "2 alignments reach the right end of the locus"
    assert pilot.ends(paf(p, left, middle)) == "0 alignments reach the right end of the locus"
    assert "different strands" in pilot.ends(paf(p, left, (*right[:2], "-", *right[3:])))
    assert "bp apart" in pilot.ends(paf(p, left, (70_000, 100_000, "+", 40_000, 50_000, 60)))
    assert pilot.ends(paf(p)) == "no alignment"
