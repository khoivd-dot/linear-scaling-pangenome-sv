"""Gene benchmark B02: counting SMN variants on named copies. An invented 100 kb chromosome, no real sequence."""
import os
import random
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier"))
from gene_benchmark import variant_count as v  # noqa: E402

RNG = random.Random(7)
SWAP = {"A": "C", "C": "A", "G": "T", "T": "G"}


def dna(n):
    return "".join(RNG.choices("ACGT", k=n))


def edit(s, *changes):
    """changes: (position, bases removed, bases added), from left to right."""
    for at, cut, add in sorted(changes, reverse=True):
        s = s[:at] + add + s[at + cut:]
    return s


def snvs(s, *at):
    return edit(s, *((i, 1, SWAP[s[i]]) for i in at))


GENE2 = dna(5000)                                                  # 1 kb flank, 3 kb gene, 1 kb flank
GENE1 = edit(snvs(GENE2, *range(50, 950, 40), *range(4050, 4950, 40), 1500), (2000, 1, "C"))
GENE2 = edit(GENE2, (2000, 1, "T"))
LEFT, MIDDLE, RIGHT = dna(20000), dna(20000), dna(20000)
LOCUS = {"contig": "c0", "genes": {"SMN1": (46000, 49000), "SMN2": (21000, 24000)}, "flank": 1000, "inside": 0,
         "aside": 15000, "marker": 47000, "sides": ((5000, 20000), (50000, 65000))}
CHR = LEFT + GENE2 + MIDDLE + GENE1 + RIGHT                         # SMN2 at 20000, SMN1 at 45000


@pytest.fixture
def small_world(monkeypatch):
    def run(contig, starts, **qc):
        """starts: where the 5 kb copies begin on the contig."""
        full = {"c": [(0, len(contig), "")]}
        data = {"lengths": {"c": len(contig)}, "gaps": {}, "flagger_hifi": {}, "flagger_ont": {}, "nucflag": {},
                "segdups": {"c": [(min(starts), max(starts) + 5000, "")]}, "mappable_hifi": full, "mappable_ont": {},
                "genes": {"SMN1": [("c", s + 1000, s + 4000) for s in starts]}, **qc}
        monkeypatch.setattr(v.anchors, "load", lambda d, h: data)
        monkeypatch.setattr(v.anchors, "find", lambda d, h, f: {"fasta": "x"})
        monkeypatch.setattr(v, "fetch", lambda url, c, s, e: (contig if c == "c" else CHR)[s:e])
        windows = {g: CHR[s - 1000:e + 1000] for g, (s, e) in LOCUS["genes"].items()}
        return v.haplotype(LOCUS, "d", 1, 1000, windows, {"SMN1": [(47500, 47600)], "SMN2": []}), windows
    return run


def test_differences_rebuild_the_other_sequence():
    for _ in range(30):
        ref = dna(3000)
        query = edit(ref, *((i, RNG.randrange(3), dna(RNG.randrange(4))) for i in RNG.sample(range(5, 2990), 25)))
        diffs, unread = v.differences(ref, query)
        assert not unread and edit(ref, *((p, len(a), b) for p, a, b in diffs)) == query
    a, b = dna(200), dna(200)
    assert v.differences(a + "GTTTTTC" + b, a + "GTTTTC" + b)[0] == [(201, "T", "")]
    one = snvs(a + b, 200)
    assert v.differences(a + b, one)[0] == [(200, (a + b)[200], one[200])]


def test_a_long_stretch_without_shared_words_is_unread_not_guessed():
    a, b = dna(500), dna(500)
    diffs, unread = v.differences(a + dna(1500) + b, a + dna(1600) + b)
    assert diffs == [] and [u[2] for u in unread] == [100] and 495 <= unread[0][0] <= 500


def test_variants_are_counted_on_the_named_copy_with_a_reason_for_every_loss(small_world):
    contig = snvs(CHR, 22000, 46500, 47550, 48000, 48500)           # one in SMN2, four in SMN1
    hap, windows = small_world(contig, [20000, 45000], nucflag={"c": [(48500, 48501, "HET")]})
    assert [(c[0], c[1]) for c in hap["copies"]] == [("SMN2", "downstream_flank"), ("SMN1", "downstream_flank")]
    assert hap["extra"] == 0
    got = [[(d[0], d[3]) for d in c[3]] for c in hap["copies"]]
    assert got == [[(22000, "usable")], [(46500, "usable"), (47550, "repeat"), (48000, "usable"), (48500, "flagged")]]
    s = v.summary(LOCUS["genes"], [("p", [hap, hap])] * 5, v.other_gene_bases(LOCUS, windows))
    n = s["usable_distinct_variants_per_person"]
    assert (n["SMN1"]["median"], n["SMN2"]["median"], n["both"]["median"]) == (2, 1, 3)   # two copies, counted once
    assert n["both_without_partner_bases"]["median"] == 2            # 46500 is the base of the other gene


def test_a_contig_on_the_other_strand_gives_the_same_answer(small_world):
    contig = v.revcomp(snvs(CHR, 48000))
    n = len(CHR)
    hap, _ = small_world(contig, [n - 25000, n - 50000], nucflag={"c": [(n - 48001, n - 48000, "HET")]})
    assert hap["reason"] == "passes" and [c[:3:2] for c in hap["copies"]] == [("SMN1", []), ("SMN2", [])]
    assert [d[0::3] for d in hap["copies"][0][3]] == [(48000, "flagged")]


def test_order_strand_and_upstream_sequence_do_not_name_a_copy(small_world):
    contig = LEFT + v.revcomp(GENE2) + MIDDLE + GENE2[:1000] + GENE1[1000:] + RIGHT     # SMN1 behind an SMN2 upstream
    hap, _ = small_world(contig, [20000, 45000])
    assert [(c[0], c[2], c[3]) for c in hap["copies"]] == [("SMN2", ["inverted"], []), ("SMN1", [], [])]
    hap, _ = small_world(LEFT + GENE1 + MIDDLE + GENE2 + RIGHT, [20000, 45000])
    assert [(c[0], c[2]) for c in hap["copies"]] == [(g, ["place_of_other_gene"]) for g in ("SMN1", "SMN2")]


def test_a_missed_copy_and_an_unknown_direction_are_noticed(small_world):
    three = LEFT + GENE2 + MIDDLE[:5000] + GENE2 + MIDDLE[5000:] + GENE1 + RIGHT
    assert small_world(three, [20000, 50000])[0]["extra"] == 1
    hap, _ = small_world(dna(20000) + GENE2 + MIDDLE + GENE1 + dna(20000), [20000, 45000])
    assert hap["direction"] is None and [c[0] for c in hap["copies"]] == ["SMN2", "SMN1"]
    assert small_world(dna(20000) + GENE2 + MIDDLE + GENE1 + RIGHT, [20000, 45000])[0]["direction"] == "+"


def test_a_deletion_over_exon_7_leaves_no_marker(small_world):
    whole, gone = GENE2, edit(GENE2, (1900, 300, ""))
    for gene2, flags in ((whole, []), (edit(whole, (2000, 1, "C")), ["marker_of_other_gene"]), (gone, [])):
        hap, _ = small_world(LEFT + gene2 + MIDDLE + GENE1 + RIGHT, [20000, 40000 + len(gene2)])
        assert hap["copies"][0][0::2][:2] == ("SMN2", flags)


def test_spread_hides_very_small_groups():
    assert v.spread([1, 2]) == {"people": 2}
    s = v.spread([0, 1, 30, 99, 100])
    assert (s["none"], s["at_least_30"], s["at_least_100"]) == (1, 3, 1)


def test_a_cyp2d_copy_is_named_by_both_ends_and_a_hybrid_adds_no_variants(monkeypatch):
    locus = {**LOCUS, "genes": {"CYP2D6": (21000, 24000), "CYP2D7": (46000, 49000)}, "marker": None, "sides": ()}
    hybrid = GENE1[:2500] + GENE2[2500:]                             # 2D7 at the low end (3'), 2D6 at the high end (5')
    contig = snvs(LEFT + GENE2 + MIDDLE + hybrid + MIDDLE[:9000] + GENE1 + RIGHT, 22000)
    starts = [20000, 45000, 59000]
    data = {"lengths": {"c": len(contig)}, "segdups": {}, "gaps": {}, "flagger_hifi": {}, "flagger_ont": {},
            "nucflag": {}, "mappable_hifi": {"c": [(0, len(contig), "")]}, "mappable_ont": {},
            "genes": {"CYP2D6": [("c", s + 1000, s + 4000) for s in starts]}}
    monkeypatch.setattr(v.anchors, "load", lambda d, h: data)
    monkeypatch.setattr(v.anchors, "find", lambda d, h, f: {"fasta": "x"})
    monkeypatch.setattr(v, "fetch", lambda url, c, s, e: contig[s:e])
    windows = {g: CHR[s - 1000:e + 1000] for g, (s, e) in locus["genes"].items()}
    hap = v.haplotype(locus, "d", 1, 1000, windows, {"CYP2D6": [], "CYP2D7": []})
    assert [c[0] for c in hap["copies"]] == ["CYP2D6", "CYP2D6::CYP2D7", "CYP2D7"] and hap["extra"] == 0
    assert [[d[0::3] for d in c[3]] for c in hap["copies"]] == [[(22000, "usable")], [], []]
