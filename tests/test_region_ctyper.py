"""ctyper's chosen alleles as changes on GRCh38, on invented sequence (pipeline/benchmark/frontier/region_screen/region_ctyper.py)."""
import gzip
import json
import random
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "pipeline/benchmark/frontier/region_screen"), str(ROOT / "pipeline/benchmark/frontier")]
import region_calls as rc  # noqa: E402
import region_ctyper as ct  # noqa: E402
import region_genes as rg  # noqa: E402

rnd = random.Random(5)
R = "".join(rnd.choice("ACGT") for _ in range(6_000))
START = 1_000                             # chromosome base of R[0], from 0
other = lambda b: "ACGT"[("ACGT".index(b) + 1) % 4]  # noqa: E731
turn = lambda s: s[::-1].translate(ct.SWAP)  # noqa: E731


def test_an_alignment_becomes_edits_on_either_strand():
    s = R[100:400]                        # a changed base at 150, two bases more at 200, three bases gone at 300
    new = other(s[50])
    ahead = f"50M1X{s[50]}{new}49M2I{s[99]}{s[100]}gt100M3D{s[200:203].lower()}97M"
    back = turn(s)
    behind = f"97M3D{back[97:100]}100M2I{back[199]}{back[200]}ac49M1X{back[249]}{turn(new)}50M"
    want = (100, 400, [(150, 151, new), (200, 200, "GT"), (300, 303, "")])
    place = f"{START + 101}-{START + 400}"
    assert ct.edits(place + "+", ahead, START, R) == want
    assert ct.edits(place + "-", behind, START, R) == want


def test_ragged_ends_are_cut_and_neighbours_become_one_change():
    s = R[100:300]
    ragged = f"5Iacgta10M1X{s[10]}{other(s[10])}89M1X{s[100]}{other(s[100])}1D{s[101]}98M"
    assert ct.edits(f"{START + 101}-{START + 300}+", ragged, START, R) == (111, 300, [(200, 202, other(s[100]))])
    assert ct.edits(f"{START + 101}-{START + 120}+", "20M", START, R) is None


def test_a_plain_sequence_counts_where_it_is_grch38s():
    place, whole = f"{START + 101}-{START + 200}", R[100:200]
    assert ct.edits(place + "+", whole.lower(), START, R) == ct.edits(place + "-", turn(whole), START, R) == (100, 200, [])
    assert ct.edits(place + "+", other(whole[0]) + whole[1:], START, R) is None
    assert ct.edits(f"{START - 49}-{START + 50}+", "A" * 50 + R[:50], START, R) == (-50, 50, [])   # it begins before the window


def test_a_table_that_does_not_fit_grch38_stops():
    with pytest.raises(SystemExit, match="disagrees"):
        ct.edits(f"{START + 101}-{START + 181}+", f"40M1X{other(R[140])}{R[140]}40M", START, R)
    with pytest.raises(SystemExit, match="as long as"):
        ct.edits(f"{START + 101}-{START + 200}+", "99M", START, R)


def test_the_longest_reference_allele_answers():
    assert ct.tiles([(0, 100, "a"), (80, 300, "b"), (90, 95, "c"), (290, 400, "a")]) == [(0, 80, "a"), (80, 300, "b"), (300, 400, "a")]


# one group with two places, A at 1000-2000 and B at 3000-4000 of the window
SPOT = {"A": 1_000, "B": 3_000}


def allele(name, place, changed=(), kind="Exon"):
    s = SPOT[place]
    cigar, at = "", 0
    for p in changed:
        cigar, at = cigar + f"{p - at}M1X{R[s + p]}{other(R[s + p])}", p + 1
    f = [name] + ["."] * 5 + [kind] + ["."] * 11 + [f"x:chr1:{START + s + 1}-{START + s + 1000}+:{cigar}{1000 - at}M"]
    return "\t".join(f) + "\n"


def world(tmp_path, answer, person="S1"):
    for x in ("p", "ans"):
        (tmp_path / x).mkdir()
    (tmp_path / "p/chr1_5-6.fa").write_text(f">GRCh38#0#chr1:{START}-{START + len(R)}\n{R}\n>P1#1#x\n{R}\n")
    (tmp_path / "s.json").write_text(json.dumps({"regions": [{"region": "chr1:5-6", "genes": [["GA", 1], ["GX", 1]]}]}))
    with gzip.open(tmp_path / "g.gtf.gz", "wt") as fh:
        for g, a in (("GA", 1_100), ("GX", 1_950)):
            fh.write(f'1\tx\tgene\t{START + a + 1}\t{START + a + 500}\t.\t+\t.\tgene_name "{g}"; gene_biotype "protein_coding";\n')
    with gzip.open(tmp_path / "t.tsv.gz", "wt") as fh:
        fh.write(allele("G_group1_chr1_1", "A") + allele("G_group1_chr1_2", "B") + allele("G_group1_D1_h1_3", "A", [200, 500])
                 + allele("G_group1_D1_h2_4", "A", [500]) + allele("G_group1_D2_h1_5", "B", [300]) + allele("G_group1_D2_h2_6", "A", [700], "Decoy")
                 + "G_group1_D2_h1_7\t" + "\t".join(["."] * 5 + ["Exon"] + ["."] * 11 + ["NA:NA:ACGT"]) + "\n")
    arg = lambda *x: [str(tmp_path / y) for y in x]  # noqa: E731
    ct.main(["prepare", *arg("t.tsv.gz", "p", "g.gtf.gz", "s.json", "o"), "chr1:5-6"])
    (tmp_path / f"ans/{person}.out").write_text(
        ">#G_group1\tx.cram\nregress: \nscore: " + "".join(f"{n}:{99 if n.endswith('3') else 97.5}," for n in sorted(set(answer))) + "\nresult: " + "".join(n + "," for n in answer) + "\n")
    ct.main(["calls", *arg("p", "o", "ans", "w")])
    return tmp_path / "w/regions/chr1_5-6"


def reads(here, least=0):
    haps, silent, *_ = rg.answers(str(here / "geno/S1_ctyper.vcf"), START, least)
    return [sorted(rc.trim(s, R[s:e], b)[0] for s, e, b in h) for h in haps], silent


def said(here):
    """{(first base, last base) of a place or first base of a change: FORMAT's values}."""
    out = {}
    for f in (x.split("\t") for x in (here / "geno/S1_ctyper.vcf").read_text().splitlines() if x[0] != "#"):
        p = int(f[1]) - 1 - START
        assert R[p:p + len(f[3])] == f[3]
        out[(p, p + len(f[3])) if f[4] == "." else p] = dict(zip(f[8].split(":"), f[9].split(":")))
    return out


def test_two_alleles_are_two_sequences_and_no_allele_is_no_answer(tmp_path):
    here = world(tmp_path, ["G_group1_D1_h1_3", "G_group1_D1_h2_4"])
    haps, silent = reads(here)
    assert haps == [[1_200, 1_500], [1_500]]
    assert silent == [(0, 1_000), (2_000, 3_000), (3_000, 4_000), (4_000, 6_000)]   # B has no allele, the rest is not in the database
    assert (1_000, 2_000) in reads(here, 98)[1]                                      # the poorer allele has 97.5
    assert json.loads((tmp_path / "o/left_out.json").read_text()) == {"chr1:5-6": {"GX": "ctyper's database covers 10% of it"}}


def test_the_same_allele_twice_and_a_single_one(tmp_path):
    here = world(tmp_path, ["G_group1_D1_h1_3"] * 2 + ["G_group1_D2_h1_5"])
    x = said(here)
    assert x[1_000, 2_000] == {"GT": "0|0", "GQ": "99"} and x[1_200] == x[1_500] == {"GT": "1|1", "GQ": "99"}
    assert x[3_000, 4_000] == {"GT": "./.", "GQ": "97.5"} and x[3_300] == {"GT": "1/.", "GQ": "97.5"}
    haps, silent = reads(here)
    assert haps == [[1_200, 1_500, 3_300], [1_200, 1_500]]
    assert (1_000, 2_000) not in silent and (3_000, 4_000) in silent   # what a single allele lacks stays open


def test_three_alleles_leave_the_copy_open_and_decoys_do_not_count(tmp_path):
    here = world(tmp_path, ["G_group1_D1_h1_3", "G_group1_D1_h2_4", "G_group1_D1_h1_3", "G_group1_D2_h2_6", "G_group1_D2_h1_7"])
    x = said(here)
    open_ = lambda g: {"GT": "./.", "GQ": "0", "PGT": g, "PGQ": "97.5"}  # noqa: E731
    assert x == {(0, 1_000): {"GT": "./.", "GQ": "0"}, (1_000, 2_000): open_("0/0/0"), 1_200: open_("1/1/0"), 1_500: open_("1/1/1"),
                 (2_000, 3_000): {"GT": "./.", "GQ": "0"}, (3_000, 4_000): {"GT": "./.", "GQ": "0"}, (4_000, 6_000): {"GT": "./.", "GQ": "0"}}
    (one, two), silent, _, loose = rg.answers(str(here / "geno/S1_ctyper.vcf"), START, 97)
    assert not one and not two and (1_000, 2_000) not in silent and [len(h) for h in loose] == [2, 2, 1]


def test_the_panel_holds_the_changes_of_all_alleles_without_names(tmp_path):
    here = world(tmp_path, ["G_group1_chr1_1"] * 2)
    text = (here / "panels/ctyper.vcf").read_text()
    got = {rc.trim(p - START, ref, alts[0])[0]: sum(map(sum, gts.values())) for _, p, ref, alts, gts in rc.read_vcf(str(here / "panels/ctyper.vcf"))}
    assert got == {1_200: 1, 1_500: 2, 3_300: 1} and "D2_h" not in text
    (tmp_path / "steps.tsv").write_text("ctyper.S1\t10\t20\t1\t2000\n")
    ct.main(["summary", *(str(tmp_path / x) for x in ("o", "ans", "w", "steps.tsv", "sum.json"))])
    x = json.loads((tmp_path / "sum.json").read_text())
    assert x["regions"]["chr1_5-6"]["share_of_them_with_alleles"] == {"none": 0.5, "one": 0, "two": 0.5, "three or more": 0}
    assert x["regions"]["chr1_5-6"]["covered_genes"] == {"genes": 1, "bases": 500, "bases_in_the_database": 500}
    assert x["people"] == 1 and "S1" not in json.dumps(x) and x["genes_without_a_locus"]["chr1:5-6"].keys() == {"GX"}


def test_the_totals_count_the_changes_of_all_files(tmp_path):
    pytest.importorskip("mappy")
    world(tmp_path, ["G_group1_D1_h1_3", "G_group1_D1_h2_4"])   # two changes and one
    (tmp_path / "steps.tsv").write_text("ctyper.S1\t10\t20\t1\t2000\n")
    ct.main(["summary", *(str(tmp_path / x) for x in ("o", "ans", "w", "steps.tsv", "sum.json"))])
    x = json.loads((tmp_path / "sum.json").read_text())["regions"]["chr1_5-6"]
    assert (x["edits_of_two_alleles"], x["edits_in_own_spelling"]) == (3, 3)   # under 10 kb nothing is spelled again


def test_people_of_the_database_are_left_out_or_stop_the_run(tmp_path, capsys):
    with pytest.raises(SystemExit, match="holds a person"):
        world(tmp_path, [], person="D1")
    (tmp_path / "people.tsv").write_text("sample\tx\nD1\t.\nS1\t.\n")
    capsys.readouterr()
    ct.main(["unseen", str(tmp_path / "o"), str(tmp_path / "people.tsv")])
    assert capsys.readouterr().out == "S1\n"
