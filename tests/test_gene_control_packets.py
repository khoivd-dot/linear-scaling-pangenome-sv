"""Gene benchmark B02: practice cases made from tables like those of the control reads. Invented sequence only."""
import json
import os
import random
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier"))
from gene_benchmark import control_packets as c, review, variant_count as v  # noqa: E402


def facts(locus, sort, rng):
    """One position on four copies, two of each gene. sort: as in extract()."""
    ends = [(33, 2)] if locus == "SMN" else [(34, 2), (16, 1)]
    copies, molecules, carrier = [], [], rng.randrange(4)
    for n in range(4):
        like = [list(e if n % 2 == 0 else e[::-1]) for e in ends]
        copies.append({"anchored": True, "flag": None, "base": "G" if sort == "differs" and n == carrier else "A",
                       "exon7": "CT"[n % 2], "like": like})
        for i in range(c.SHOWN):
            base = copies[n]["base"]
            if n == carrier and (sort == "stray" and i == 0 or sort == "strand" and i % 2):
                base = "G"
            molecules.append({"copy": n + 1, "certain": not (sort == "uncertain" and n == carrier),
                              "strand": "+-"[i % 2], "base": base, "like": like})
    return json.loads(json.dumps(
        {"locus": locus, "at": rng.randrange(10 ** 9), "ref": "A", "alt": "G", "technology": "PacBio HiFi",
         "shares_reads": False, "shares_method": False, "in_panel": False, "copies": copies, "total": 4,
         "molecules": molecules}))


@pytest.mark.parametrize("locus", list(c.KINDS))
def test_every_kind_of_case_is_made_and_has_the_answer_its_tables_give(locus):
    rng = random.Random(7)
    sorts = ("differs", "stray", "strand", "uncertain", "clean")
    found = {locus: {t: {s: [facts(locus, s, rng) for _ in range(20)] for s in sorts} for t in c.READS}}
    made = c.cases(found, locus, rng)
    assert [k for k, *_ in made] == list(c.KINDS[locus])
    answers = {k: a for k, _, a in made}
    one, two = ("SMN1", "SMN2") if locus == "SMN" else ("CYP2D6", "CYP2D7")
    assert answers["present_1"] == ("present", one) and answers["present_2"] == ("present", two)
    assert answers["absent"] == answers["stray_molecule"] == ("absent", None)
    assert answers["end_undecided"] == ("present", None)
    assert locus == "SMN" or "::" in answers["hybrid"][1]
    assert all(answers[k] == ("cannot_tell", None) for k in c.KINDS[locus][6:])
    for kind, f, answer in made:
        text = review.packet(f, "1")
        assert kind not in text and c.solve(f) == answer
        assert {m["copy"] for m in f["molecules"]} <= set(range(1, len(f["copies"]) + 1))


def test_borderline_tables_have_no_answer():
    rng = random.Random(1)
    f = facts("SMN", "clean", rng)
    for m in [m for m in f["molecules"] if m["copy"] == 1][:3]:         # 3 of 15 is between a stray read and a mixture
        m["base"] = "G"
    assert c.solve(f) is None
    f = facts("SMN", "differs", rng)                       # one of two carriers is flagged: "present" can be defended
    f["copies"][0]["base"] = f["copies"][2]["base"] = "G"
    f["copies"][0]["flag"] = "collapse"
    for m in f["molecules"]:
        m["base"] = f["copies"][m["copy"] - 1]["base"]
    assert c.solve(f) is None


def test_scattered_errors_on_one_strand_are_not_a_strand_error():
    rng = random.Random(1)
    f = facts("SMN", "strand", rng)
    n = next(m["copy"] for m in f["molecules"] if m["base"] == "G")
    assert c.state(f, n) == "strand" and c.solve(f) == ("cannot_tell", None)
    for m, b in zip([m for m in f["molecules"] if m["base"] == "G"], "GCTGCTG"):
        m["base"] = b
    assert c.state(f, n) is None


def test_copies_and_bases_are_found_in_both_directions():
    rng = random.Random(2)
    gene, fill = ("".join(rng.choices("ACGT", k=n)) for n in (4000, 9000))
    contig = fill[:3000] + gene + fill[3000:6000] + v.revcomp(gene) + fill[6000:]
    listed = dict(rng.sample(sorted(v.words(gene).items()), 60))
    assert c.locate(contig, listed, len(gene)) == [(3000, "+"), (10000, "-")]
    read = contig[3000:3050] + "T" + contig[3050:3060] + contig[3062:3080]
    line = "\t".join(["r", "16", "chr", "3001", "60", "50M1I10M2D18M", "*", "0", "0", read, "*"])
    m = c.molecule(line, lambda s, e: contig[s:e])
    assert (m["strand"], m["certain"], m["other"]) == ("-", True, {})
    assert c.base(m, 3055) == contig[3055] and c.base(m, 3061) is None and c.base(m, 3079) == contig[3079]
    wrong = {"A": "C"}.get(read[5], "A")
    m = c.molecule(line.replace(read, read[:5] + wrong + read[6:]), lambda s, e: contig[s:e])
    assert m["other"] == {3005: wrong}
