import random
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parents[1] / "pipeline/benchmark/frontier/region_screen"
sys.path.insert(0, str(HERE))
import region_screen as rs  # noqa: E402

COMP = str.maketrans("ACGT", "TGCA")


@pytest.mark.skipif(not shutil.which("cc"), reason="no C compiler")
def test_unique_words_matches_a_plain_count(tmp_path):
    rng = random.Random(1)
    rand = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    dup = rand(400)
    other = dup[:200] + ("A" if dup[200] != "A" else "C") + dup[201:]         # one difference between two copies
    seq = {"chr1": rand(300) + dup + "N" * 40 + rand(200) + dup[:100].translate(COMP)[::-1], "chr2": rand(50) + other + rand(70)}
    (tmp_path / "g.fa").write_text("".join(f">{c} x\n" + "\n".join(s[i:i + 60] for i in range(0, len(s), 60)) + "\n" for c, s in seq.items()))
    beds = [("chr1", 280, 760), ("chr2", 0, 520), ("chr1", 930, len(seq["chr1"]))]
    (tmp_path / "i.bed").write_text("".join(f"{c}\t{a}\t{b}\n" for c, a, b in beds))
    exe = tmp_path / "uw"
    subprocess.run(["cc", "-O2", "-DBITS=16", "-o", exe, HERE / "unique_words.c"], check=True)
    got = subprocess.run([exe, tmp_path / "g.fa", tmp_path / "i.bed"], check=True, capture_output=True, text=True).stdout
    count = {}
    canon = lambda w: min(w, w.translate(COMP)[::-1])
    for s in seq.values():
        for i in range(len(s) - 30):
            count[canon(s[i:i + 31])] = count.get(canon(s[i:i + 31]), 0) + 1
    want = []
    for c, a, b in beds:
        s, hit = seq[c], set()
        for i in range(len(s) - 30):
            if "N" not in s[i:i + 31] and count[canon(s[i:i + 31])] == 1:
                hit |= set(range(max(i, a), min(i + 31, b)))
        want.append(hit)
    have = [set() for _ in beds]
    for line in got.splitlines():
        c, a, b = line.split()
        k = next(k for k, (d, x, y) in enumerate(beds) if d == c and x <= int(a) and int(b) <= y)
        have[k] |= set(range(int(a), int(b)))
    assert have == want
    assert 0 < len(want[1] & set(range(50, 450))) < 200      # only words over the one difference tell the copies apart


def test_screen_regions_controls_and_genes():
    dup = {c: rs.Bases(rs.merge(v)) for c, v in {
        "chr1": [(0, 80_000), (150_000, 200_000), (1_000_000, 1_050_000), (2_000_000, 8_000_000)],
        "chr22": [(18_600_000, 18_800_000)],
        "chr5": [(70_049_000, 70_078_000), (70_924_000, 70_954_000)], "chrX": [(0, 500_000)]}.items()}
    short = {"chr22": rs.Bases([[42_123_000, 42_132_000]])}
    covered = {"chr1": rs.Bases([[0, 39_000], [100_000, 120_000]]), "chr22": rs.Bases([[18_600_000, 18_700_000], [42_126_000, 42_131_000]])}
    genes = [("chr1", 10_000, 20_000, "IN"), ("chr1", 70_000, 100_000, "EDGE"), ("chr1", 160_000, 170_000, "CLOSED")]
    out = rs.screen(dup, short, covered, genes)
    assert out["controls_ok"] and out["controls"]["22q11.2"]["share"] == 0.5
    first = next(r for r in out["regions"] if r["region"] == "chr1:1-200000")
    assert (first["duplicated"], first["share"], first["passes"]) == (130_000, 0.3, True)
    assert first["genes"] == [["CLOSED", 0.0], ["IN", 1.0]]
    assert out["dropped"] == {"short": 3, "long": [["chr1", 2_000_000, 8_000_000, 6_000_000, 0.0]]}
    assert not any("chrX" in r["region"] for r in out["regions"])


def test_a_control_without_duplicated_bases_is_not_as_expected():
    out = rs.screen({"chr1": rs.Bases([[0, 10]])}, {}, {}, [])
    assert not out["controls_ok"]


def test_draw_keeps_its_order_and_leaves_out_long_used_and_geneless_regions():
    r = lambda name, share, length=200_000, genes=(["G", 0.5],): {"region": name, "share": share, "length": length, "genes": list(genes)}
    regions = [r(f"chr1:{i}000001-{i}200000", 0.3) for i in range(1, 9)]
    out = rs.draw(regions + [r("chr2:1-200000", 0.19), r("chr2:300001-500000", 0.3, genes=()), r("chr2:1-1600000", 0.5, 1_600_000),
                             r("chr22:21400001-21600000", 0.7), r("chr3:1-200000", 0.6)])
    assert sorted(out["20 to 40%"]) == [x["region"] for x in regions] and out["20 to 40%"] == rs.draw(regions[::-1])["20 to 40%"]
    assert out["40 to 60%"] == [] and out["60% or more"] == ["chr3:1-200000"]


def test_disease_draw_needs_a_readable_gene_that_causes_a_disease(tmp_path):
    table = tmp_path / "genes.tsv"
    table.write_text("#GeneID\tAssociatedGenes\tRelatedGenes\tDiseaseName\n1\tA\t\tDeafness\n2\tB\t\tMalaria, susceptibility to\n3\t\tC\tDeafness\n4\tD\t\tAnemia\n")
    wanted = rs.disease_genes(table)
    assert wanted == {"A", "D"}
    regions = [{"region": f"chr1:{i}000001-{i}200000", "share": 0.3, "length": 200_000, "genes": [g]}
               for i, g in enumerate([["A", 0.5], ["B", 0.5], ["C", 0.5], ["D", 0.1]], 1)]
    assert rs.draw(regions, wanted)["20 to 40%"] == ["chr1:1000001-1200000"]
