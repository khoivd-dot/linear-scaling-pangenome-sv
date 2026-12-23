"""Gene benchmark B02: the pilot's windows, masks and reference rows. Invented sequence only."""
import json
import os
import random
import subprocess
import sys
from types import SimpleNamespace

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier"))
from gene_benchmark import match, person_reference as p, score, variant_count as v  # noqa: E402

RNG = random.Random(11)


def dna(n):
    return "".join(RNG.choices("ACGT", k=n))


def edit(s, *changes):
    """changes: (position, bases removed, bases added)"""
    for at, cut, add in sorted(changes, reverse=True):
        s = s[:at] + add + s[at + cut:]
    return s


GENE1 = dna(3000)
GENE1 = GENE1[:1200] + "GTTTTTTC" + GENE1[1208:]
GENE2 = edit(GENE1, (500, 1, "A" if GENE1[500] != "A" else "C"), (900, 7, ""), (2000, 0, "ACGTT"))
LOCUS = {"contig": "chr5", "genes": {"SMN1": (10000, 13000), "SMN2": (1000, 3998)}, "flank": 100, "inside": 0,
         "aside": 100, "marker": 10500, "sides": ()}
CHR = dna(1000) + GENE2 + dna(6002) + GENE1 + dna(500)
NONE = {"SMN1": [], "SMN2": []}


@pytest.fixture
def windows(monkeypatch):
    monkeypatch.setitem(v.LOCI, "SMN", LOCUS)
    return p.gene_windows("SMN", lambda url, contig, s, e: CHR[s:e])


def hap(*copies):
    """copies: (gene, flags, differences); every copy is read from end to end."""
    whole = {g: [list(w)] for g, w in LOCUS["genes"].items()}
    return {"copies": [(g, "", flags, diffs) for g, flags, diffs in copies], "extra": 0,
            "readable": [whole.get(g, []) for g, _, _ in copies]}


def snv(at, why="usable"):
    ref = CHR[at]
    return (at, ref, "A" if ref != "A" else "C", why)


def test_windows_pair_the_right_bases(windows):
    wins = score.load_windows(windows)["SMN"]
    one, two = wins["SMN1"], wins["SMN2"]
    pairs = [(one.from_frame[f], q) for q, f in two.to_frame.items()]
    assert len(pairs) == 2993                                         # seven bases of SMN1 have no partner
    assert [q for x, q in pairs if one.seq[x] != two.seq[q]] == [500]
    deletion = match.trim(one, {"contig": "chr5", "start": 10700, "ref": GENE1[700], "alt": ""})
    assert match.transfer(deletion, one, two) and match.transfer((902, GENE1[902], "A"), one, two) is None


def test_rows_give_dose_copy_and_an_honest_state(windows):
    a, b, c, d, e = (snv(10000 + i) for i in (100, 300, 1500, 1800, 2400))
    flagged = (*b[:3], "flagged")
    haps = [hap(("SMN1", [], [a, b, (*c[:3], "repeat")]), ("SMN2", [], [])),
            hap(("SMN1", ["marker_of_other_gene"], [a, flagged, (*c[:3], "repeat"), (*d[:3], "flagged"),
                                                    (12200, "", dna(60), "50_bases_or_more"), e]), ("SMN2", [], []))]
    haps[1]["readable"][0] = [[10000, 10250], [10350, 11700], [11900, 12199], [12201, 13000]]
    x = p.describe("SMN", haps, {"SMN1": [(11490, 11510)], "SMN2": []}, 4)
    refs, mask = p.rows("SMN", "c0de", x, windows, "r")
    fields = ("resolution", "value", "dose", "haplotypes", "uncertainty")
    got = {r["variant"]["start"]: tuple(r[f] for f in fields) for r in refs}
    flag = "marker_of_other_gene"
    assert got == {10100: ("resolved", "present", 2, ["1.1", "2.1"], flag),
                   10300: ("partial", "present", None, ["1.1"], "flagged," + flag),   # the second copy is flagged
                   11500: ("out_of_scope", None, None, None, flag + ",repeat"),
                   11800: ("unresolved", None, None, None, "flagged," + flag),
                   12400: ("resolved", "present", 1, ["2.1"], flag)}
    assert mask["intervals"] == [["chr5", 10000, 10250], ["chr5", 10350, 11490], ["chr5", 11510, 11700],
                                 ["chr5", 11900, 12199], ["chr5", 12201, 13000], ["chr5", 1000, 3998]]


@pytest.mark.parametrize("total,change,reason", [
    (None, None, "copy_number_not_checked"), (3, None, "copy_number_disagrees"),
    (4, "hybrid", "copy_without_a_gene"), (4, "extra", "copy_not_annotated")])
def test_a_doubtful_copy_number_closes_the_mask_and_the_dose(windows, total, change, reason):
    haps = [hap(("SMN1", [], [snv(10100)]), ("SMN2", [], [])), hap(("SMN1", [], []), ("SMN2", [], []))]
    if change == "hybrid":
        haps[1] = hap(("SMN1", [], []), (None, [], []))
    if change == "extra":
        haps[1]["extra"] = 1
    x = p.describe("SMN", haps, NONE, total)
    (row,), mask = p.rows("SMN", "c0de", x, windows, "r")
    assert x["mask_reason"] == reason and mask["intervals"] == []
    assert (row["resolution"], row["value"], row["dose"]) == ("partial", "present", None)


def test_a_gene_without_copies_stays_open(windows):
    x = p.describe("SMN", [hap(("SMN1", [], [])), hap(("SMN1", [], []))], NONE, 2)
    assert x["mask"]["SMN2"] == [[1000, 3998]]


def test_one_change_written_in_two_places_is_one_row(windows):
    haps = [hap(("SMN1", [], [(11201, "T", "", "usable")])), hap(("SMN1", [], [(11204, "T", "", "usable")]))]
    (row,), _ = p.rows("SMN", "c0de", p.describe("SMN", haps, NONE, 2), windows, "r")
    assert row["dose"] == 2


def test_the_scorer_accepts_the_rows_and_finds_every_kind_of_call(windows):
    x = p.describe("SMN", [hap(("SMN1", [], [snv(10100), snv(11500)]), ("SMN2", [], [])),
                           hap(("SMN1", [], [snv(10100)]), ("SMN2", [], []))], NONE, 4)
    refs, mask = p.rows("SMN", "c0de", x, windows, "r")

    def call(key, at, gene):
        ref, alt = snv(at)[1:3]
        return {"prediction_key": key, "endpoint": "smn.small_variant", "status": "called", "value": "present",
                "dose": 2, "copy_key": gene, "phase_set": None, "haplotypes": None,
                "variant": {"build": "GRCh38", "contig": "chr5", "start": at, "end": at + 1, "ref": ref, "alt": alt,
                            "strand": "+"}}
    said = [call("right", 10100, "SMN1"), call("other copy", 1000 + 1493, "SMN2"),
            call("nothing there", 12000, "SMN1")]
    out = match.match_window(score.load_windows(windows)["SMN"], refs, said, mask["intervals"])
    assert {tuple(r["prediction_keys"]): r["class"] for r in out} == {
        ("right",): "correct_copy", ("other copy",): "wrong_copy", ("nothing there",): "false_call"}
    assert all(r["dosage_supported"] for r in out if r["class"] == "correct_copy")


def test_readable_follows_the_alignment_on_both_strands():
    locus = {**LOCUS, "genes": {"SMN1": (10000, 13000)}}
    diffs = [(400, "ACG", ""), (900, "", "T" * 60), (1500, "", "TT")]           # window positions, gene starts at 100
    size = 3200 - 3 + 60 + 2
    for on_contig in (lambda q: 5000 + q, lambda q: 5000 + size - 1 - q):
        bad = sorted((on_contig(1200), on_contig(1299)))     # window bases 1143 to 1243
        good = [[0, bad[0]], [bad[1] + 1, 99999]]
        got = v.readable(locus, "SMN1", diffs, [(2000, 2100, 0)], 0, on_contig, good)
        assert got == [[10000, 10799], [10801, 11043], [11143, 11900], [12000, 13000]]
    crossing = v.readable(locus, "SMN1", [(95, "A" * 10, "")], [], 0, lambda q: q, [[0, 99999]])
    assert crossing == [[10006, 13000]]


def test_read_counts_are_corrected_together_and_a_missing_copy_is_seen():
    assembly = {"a": 4, "b": 4, "c": 4, "d": 3, "e": 5, "f": 4}
    reads = {"a": 4.4, "b": 4.5, "c": 4.3, "d": 3.3, "e": 5.5, "f": 5.6}
    counted, shift = p.copies_agree(assembly, reads)
    assert round(shift, 2) == 1.1 and counted == {"a": 4, "b": 4, "c": 4, "d": 3, "e": 5, "f": 5}
    assert p.copies_agree({"a": 4}, {"a": 4.0}) == ({}, None)


def test_hand_over_names_nobody(windows, tmp_path):
    haps = [hap(("SMN1", [], [snv(10100)]), ("SMN2", [], []))] * 2
    people = [{"id": f"person{i}", "locus": "SMN", **p.describe("SMN", haps, NONE, 4)} for i in range(3)]
    (tmp_path / "in").mkdir()
    p.write_jsonl(tmp_path / "in" / "people.jsonl", people)
    p.write_jsonl(tmp_path / "in" / "windows_SMN.jsonl", windows)
    (tmp_path / "roles.tsv").write_text("id\trole\nperson0\tthresholds\nperson1\ttest\nperson2\tthresholds\n")
    code = ("import sys; sys.path.insert(0, sys.argv.pop(1)); "
            "from gene_benchmark import person_reference as p, variant_count as v; "
            f"v.LOCI = {{'SMN': {LOCUS!r}}}; p.main()")
    cmd = [sys.executable, "-c", code, os.path.join(os.path.dirname(p.__file__), ".."), "hand-over", "--people",
           str(tmp_path / "in/people.jsonl"), "--roles", str(tmp_path / "roles.tsv"), "--role", "thresholds", "--codes",
           str(tmp_path / "codes.tsv"), "--run-id", "r", "--out", str(tmp_path / "out")]
    subprocess.run(cmd, check=True)
    first = {f.name: f.read_text() for f in (tmp_path / "out").iterdir()}
    subprocess.run(cmd, check=True)
    assert first == {f.name: f.read_text() for f in (tmp_path / "out").iterdir()}          # the codes are kept
    assert set(first) == {"cohort.jsonl", "windows_SMN.jsonl", "reference_SMN.jsonl", "masks_SMN.jsonl"}
    assert "person" not in "".join(first.values())
    assert len({json.loads(x)["specimen_key"] for x in first["reference_SMN.jsonl"].splitlines()}) == 2


def test_recode_keeps_rules_apart_and_refuses_a_missing_person(tmp_path):
    for name, role in (("person0", "thresholds"), ("person1", "thresholds")):
        for rule in ("k31m2", "k51m3"):
            d = tmp_path / "work/SMN/readout/thresholds/build1" / rule / name
            d.mkdir(parents=True)
            for arm, slug in (("A+", "A_plus"), ("B+", "B_plus"), ("C+", "C_plus"), ("D", "D")):
                row = {"schema_version": "1", "run_id": "r", "specimen_key": name, "locus": "SMN",
                       "endpoint": "smn.small_variant", "arm": arm, "replicate": 0,
                       "status": "called", "reason_code": None}
                (d / f"{slug}.predictions.jsonl").write_text("")
                p.write_jsonl(d / f"{slug}.execution.jsonl", [row])
    (tmp_path / "roles.tsv").write_text("id\trole\nperson0\tthresholds\nperson1\tthresholds\nperson2\ttest\n")
    (tmp_path / "codes.tsv").write_text("person0\tc0\nperson1\tc1\n")
    a = SimpleNamespace(calls=tmp_path / "work", roles=tmp_path / "roles.tsv", role="thresholds",
                        codes=tmp_path / "codes.tsv", out=tmp_path / "out")
    p.recode(a)
    got = sorted(str(f.relative_to(a.out)) for f in a.out.rglob("*.jsonl"))
    assert got == [f"SMN/build1/{r}.{t}.jsonl" for r in ("k31m2", "k51m3") for t in ("execution", "prediction")]
    text = (a.out / got[0]).read_text()
    assert "person" not in text and len(text.splitlines()) == 8
    a.roles.write_text(a.roles.read_text() + "person3\tthresholds\n")
    with pytest.raises(ValueError, match="not exactly"):
        p.recode(a)
