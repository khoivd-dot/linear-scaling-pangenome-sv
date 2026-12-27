"""One file from the two of version B (region_joined.py), on invented sequence and counts."""
import json
import random
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "pipeline/benchmark/frontier/region_screen"), str(ROOT / "pipeline/benchmark/frontier"), str(Path(__file__).parent)]
import region_joined as rj  # noqa: E402
from test_region_cut_score import REGIONS, table  # noqa: E402

HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP\n"
rng = random.Random(7)
R = "".join(rng.choice("ACGT") for _ in range(60_000))
START = 1000


@pytest.fixture(autouse=True)
def plain_spelling(monkeypatch):
    monkeypatch.setattr(rj.region_calls, "spell", lambda ref, edits, n: {(s, ref[s:e], b) for s, e, b in edits})


def deletion(s, e):
    return s, R[s:e], R[s]


def snv(s):
    return s, R[s], next(b for b in "ACGT" if b != R[s])


def record(x, gt, gq=200, alts=()):
    return f"chr1\t{START + x[0] + 1}\t.\t{x[1]}\t{','.join((x[2], *alts))}\t.\tPASS\tAF=0.1\tGT:GQ\t{gt}:{gq}\n"


def join(tmp_path, uncut, cut, aside):
    (tmp_path / "region.fa").write_text(f">GRCh38#0#chr1:{START}-{START + len(R)}\n{R}\n")
    (tmp_path / "ref.fa").write_text(f">chr1\n{'N' * START}{R}\n")
    for name, rows in (("uncut", uncut), ("cut", cut), ("aside", [record(x, "0|1") for x in aside])):
        (tmp_path / f"{name}.vcf").write_text(HEAD + "".join(rows))
    out = []
    for ref in ("region.fa", "ref.fa"):   # both kinds of reference give the same file
        n = rj.join(*(str(tmp_path / x) for x in (ref, "uncut.vcf", "cut.vcf", "aside.vcf", "out.vcf")))
        out.append((n, (tmp_path / "out.vcf").read_text()))
    assert out[0] == out[1]
    got = {}
    for line in out[0][1].splitlines():
        if line[0] != "#":
            f = line.split("\t")
            got[int(f[1]) - 1 - START, len(f[3])] = f[9].split(":")[0], f[6], f[7].replace("AF=0.1", "").strip(";")
    return n, got


LONG = deletion(10_000, 30_000)
CUT = [record(snv(9_000), "1/1"), record(snv(12_000), "1/1"), record(snv(14_000), "0/1"), record(snv(16_000), "0/0"),
       record(snv(18_000), "1/2", alts=("GTT",)), record(deletion(29_990, 30_010), "1/1"), record(snv(31_000), "1/1")]


def small(got):
    return [got[k][0] for k in sorted(got) if k != (10_000, 20_000)]


def test_one_chromosome_lacks_the_stretch(tmp_path):
    n, got = join(tmp_path, [record(LONG, "0/1")], CUT, [LONG])
    assert small(got) == ["1/1", "0/1", "0/1", "0/0", "1/2", "1/1", "1/1"]      # only the second one changes
    assert got[12_000, 1][2] == "JOINED=1" and got[18_000, 1][2] == "UNDER=TWO"
    assert got[10_000, 20_000] == ("0/1", "PASS", "ASIDE")
    assert n == {"genotypes_with_one_copy_less": 1, "genotypes_with_two_changes_kept": 1, "calls_added": 1}


def test_both_chromosomes_lack_it(tmp_path):
    n, got = join(tmp_path, [record(LONG, "1/1")], CUT, [LONG])
    assert small(got) == ["1/1", "./.", "./.", "./.", "./.", "1/1", "1/1"]      # the site across the edge stays
    assert got[10_000, 20_000][0] == "1/1" and n["genotypes_removed"] == 3      # 0/0 was no call before


def test_a_weak_or_missing_or_unknown_call_acts_on_nothing(tmp_path):
    before = ["1/1", "1/1", "0/1", "0/0", "1/2", "1/1", "1/1"]
    n, got = join(tmp_path, [record(LONG, "1/1", gq=9)], CUT, [LONG])
    assert small(got) == before and got[10_000, 20_000] == ("1/1", "LowGQ", "ASIDE")
    assert got[12_000, 1][2] == "UNDER=LOW" and n == {"genotypes_kept_under_a_weak_call": 3, "calls_added": 1}
    n, got = join(tmp_path, [record(LONG, "1/1", gq=10)], CUT, [LONG])
    assert small(got) != before                                                  # 10 is enough
    for uncut in ([record(LONG, "0/0")], [record(LONG, "./.")], [], [record(deletion(40_000, 55_000), "1/1")]):   # the last was not set aside
        n, got = join(tmp_path, uncut, CUT, [LONG])
        assert small(got) == before and (10_000, 20_000) not in got and n == {"calls_added": 0}


def test_copies_of_two_sites_are_not_added_up_and_two_alleles_of_one_site_are(tmp_path):
    short = deletion(10_500, 29_000)
    n, got = join(tmp_path, [record(LONG, "0/1"), record(short, "0/1")], CUT, [LONG, short])
    assert got[12_000, 1][0] == "0/1"
    # one site, two alleles: the second lacks the same stretch and has a small change beside it
    n, got = join(tmp_path, [record((LONG[0], LONG[1], LONG[2]), "1/2", alts=(LONG[2] + "A",))], CUT, [LONG])
    assert got[12_000, 1][0] == "./." and got[10_000, 20_000][0] == "1/1"
    assert got[29_990, 20][0] == "1/1"


def world(tmp_path, truth, genotypes):
    """Person P. truth: the changes of the two haplotypes; genotypes: {panel: records}."""
    (tmp_path / "region.fa").write_text(f">GRCh38#0#chr1:{START}-{START + len(R)}\n{R}\n")
    (tmp_path / "geno").mkdir(); (tmp_path / "truth").mkdir()
    for h, rows in enumerate(truth, 1):
        (tmp_path / "truth" / f"r_P_{h}.vcf").write_text(HEAD + "".join(record(x, "1") for x in rows))
        (tmp_path / "truth" / f"r_P_{h}.bed").write_text(f"chr1\t{START}\t{START + len(R)}\n")
    for a, rows in genotypes.items():
        (tmp_path / "geno" / f"P_{a}.vcf").write_text(HEAD + "".join(rows))
    (tmp_path / "x.aside.vcf").write_text(HEAD + record(LONG, "0|1"))
    (tmp_path / "x.second.vcf").write_text(HEAD + record(LONG, "0|1") + record(deletion(40_000, 42_000), "0|1"))
    (tmp_path / "sd.bed").write_text(f"chr1\t{START}\t{START + len(R)}\n")
    return str(tmp_path), str(tmp_path / "sd.bed"), {"cut10000": str(tmp_path / "x.aside.vcf")}, 1


def test_a_region_counts_what_the_truth_says(tmp_path):
    edge = deletion(40_000, 42_000)   # in the second file and not in the joined one
    x = rj.region(*world(tmp_path, ([LONG, edge], [snv(12_000), snv(14_000)]),
                         {"pathwalk_exact": [record(LONG, "0/1"), record(edge, "0/1")], "cut10000": CUT}))["cut10000"]
    done = x["done"]
    assert x["genotypes_changed"] == 1 and done["small_calls_gone_wrong"] == 1 and done["small_calls_gone_right"] == 0
    assert done["calls_used"] == done["calls_used_that_can_be_judged"] == done["calls_used_in_the_truth"] == 1
    assert done["calls_with_each_chromosome_read_whole"] == 1 and done["calls_of_low_quality"] == 0
    assert x["large"]["joined"] == {"1 to 10 kb": {"all": 1, "matched": 0}, "over 10 kb": {"all": 1, "matched": 1}}
    assert x["large"]["with the second file"]["1 to 10 kb"]["matched"] == 1
    assert "0/1" in (tmp_path / "geno" / "P_cut10000_joined.vcf").read_text() and "ASIDE\t" not in (tmp_path / "geno" / "P_cut10000_joined.vcf").read_text()


def test_a_false_call_removes_right_changes_and_a_failed_run_changes_nothing(tmp_path):
    w = world(tmp_path, ([snv(12_000)], [snv(12_000)]), {"pathwalk_exact": [record(LONG, "1/1")], "cut10000": [record(snv(12_000), "1/1")]})
    done = rj.region(*w)["cut10000"]["done"]
    assert done["small_calls_gone_right"] == 2 and done["calls_used"] == 2 and done["calls_used_in_the_truth"] == 0
    (tmp_path / "geno" / "P_pathwalk_exact.vcf").unlink()
    x = rj.region(*w)["cut10000"]
    assert x["genotypes_changed"] == 0 and "1/1" in (tmp_path / "geno" / "P_cut10000_joined.vcf").read_text()


# ---------------------------------------------------------------- the rules
ARMS = ("cut10000", "mc_cut10000")


def files(tmp_path, changed=REGIONS, joined=(5, 5), absent=()):
    out = {}
    for r in REGIONS:
        one = {"genotypes_changed": int(r in changed), "done": {"genotypes_removed": int(r in changed)},
               "large": {k: {s: {"all": 6, "matched": m} for s, m in zip(rj.SIZES, n)} for k, n in (("with the second file", (5, 5)), ("joined", joined))}}
        out[r] = tmp_path / f"{r}.json"
        out[r].write_text(json.dumps({a: one for a in ARMS if (a, r) not in absent}))
    return out


def tables(tmp_path, gain, changed=REGIONS):
    old = lambda r, p: 50 + p   # noqa: E731
    out = {}
    for a in ARMS:
        out[a] = [table(tmp_path / f"{a}.tsv", {a: old})]
        out[a + "_joined"] = [table(tmp_path / f"{a}_joined.tsv", {a: old, a + "_joined": lambda r, p: old(r, p) + gain(r, p)}, changed)]
    return out


def test_it_is_taken_for_a_small_gain_that_people_share(tmp_path):
    x = rj.verdict(REGIONS, files(tmp_path), tables(tmp_path, lambda r, p: 5 + p % 2 if r == 0 else 0))
    a = x["arms"]["cut10000_joined"]
    assert x["taken"] and a["holds"] and 0 < a["same_run"]["mean"] < 1.5 and a["same_run"]["regions_that_lose"] == []
    assert a["done"] == {"genotypes_removed": 6} and a["regions"] == 6


def test_it_is_not_taken(tmp_path):
    run = lambda gain, **k: rj.verdict(REGIONS, files(tmp_path, **k), tables(tmp_path, gain, k.get("changed", REGIONS)))   # noqa: E731
    x = run(lambda r, p: 9 if r else -2)                                 # one region loses more than a point
    assert not x["taken"] and x["arms"]["cut10000_joined"]["same_run"]["regions_that_lose_more_than_1_point"] == [REGIONS[0]]
    assert not run(lambda r, p: 0)["taken"]                              # no gain
    assert not run(lambda r, p: 20 if p == 0 else 0)["taken"]            # one person carries it
    for joined in ((4, 5), (5, 4)):
        x = run(lambda r, p: 5 + p % 2, joined=joined)
        assert not x["taken"] and len(x["arms"]["cut10000_joined"]["fewer_large_changes"]) == 1
    t = tables(tmp_path, lambda r, p: 5 + p % 2)                         # 40 truth records leave the score, all found before
    t["cut10000_joined"] = [table(tmp_path / "less.tsv", {"cut10000": lambda r, p: 10 + p, "cut10000_joined": lambda r, p: 15 + p + p % 2}, records=60)]
    x = rj.verdict(REGIONS, files(tmp_path), t)
    a = x["arms"]["cut10000_joined"]
    assert a["same_run"]["mean"] > 0 > a["with_records_gone_as_missed"]["mean"] and not x["taken"]


def test_a_region_without_a_change_counts_as_zero_and_tables_must_fit(tmp_path):
    some = REGIONS[:2]
    gain = lambda r, p: 6 + p % 2   # noqa: E731
    x = rj.verdict(REGIONS, files(tmp_path, some), tables(tmp_path, gain, some))["arms"]["cut10000_joined"]
    assert [x["same_run"]["by_region"][r] for r in REGIONS[2:]] == [0] * 4 and x["regions_with_a_changed_genotype"] == some
    with pytest.raises(SystemExit, match="needed exactly where"):
        rj.verdict(REGIONS, files(tmp_path, some), tables(tmp_path, gain))
    with pytest.raises(SystemExit, match="its file or a reason"):
        rj.verdict(REGIONS + ["chr2:1-2"], files(tmp_path), tables(tmp_path, gain))
    assert rj.verdict(REGIONS + ["chr2:1-2"], files(tmp_path), tables(tmp_path, gain), {"chr2:1-2": "nobody has a truth there"})["taken"]
    with pytest.raises(SystemExit, match="belong together"):
        rj.verdict(REGIONS, files(tmp_path, REGIONS[:5], absent={("mc_cut10000", REGIONS[5])}), tables(tmp_path, gain, REGIONS[:5]))
