"""Genes with near-identical copies from long reads: naming the molecules and judging the calls. Invented data only."""
import json
import os
import random
import sys
from argparse import Namespace

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier"))
from gene_benchmark import gene_pairs_reads as r, smn_long_reads as smn  # noqa: E402

SIZE = 100          # of the copied part; the windows below have 200 bases on both sides of it


@pytest.fixture(autouse=True)
def small(monkeypatch):
    monkeypatch.setattr(r, "NEAR", 200)
    monkeypatch.setattr(r.g, "SHIFT", 50)


def on(gene, cigar, start=0, name="m", flag=0):
    return smn.Alignment(f"{name}\t{flag}\t{gene}\t{start + 1}\t60\t{cigar}\t*\t0\t0\t{'A' * 900}\t*")


def names(found, side="right"):
    return [(gene, sorted(best)) for gene, best in r.name_parts(found, dict.fromkeys(found, SIZE), side)]


def test_the_side_names_a_molecule():
    good, bad = on("A", "500="), on("B", "300=" + "9=1X" * 20)
    assert names({"A": [good], "B": [bad]}) == [("A", ["A", "B"])]
    assert names({"A": [bad], "B": [good]}, "left") == [(None, ["A", "B"])]            # both fit there equally well


def test_a_molecule_that_ends_too_early_has_no_name():
    assert names({"A": [on("A", "300=600S")], "B": [on("B", "300=600S")]}) == [(None, ["A", "B"])]
    assert names({"A": [on("A", "319=581S")], "B": [on("B", "300=600S")]}) == [(None, ["A", "B"])]
    assert names({"A": [on("A", "320=580S")], "B": [on("B", "300=600S")]}) == [("A", ["A", "B"])]


def test_a_side_without_the_gene_is_no_part():
    assert names({"A": [on("A", "150=", 350)], "B": []}) == []


def test_two_copies_on_one_molecule_are_two_parts():
    # the molecule holds copy A, 100 other bases and copy B; each window sees both, at another place
    a, b = on("A", "700=", 100), on("B", "100S600=", 0)
    assert sorted(names({"A": [a], "B": [b]})) == [("A", ["A"]), ("B", ["B"])]


def test_only_alignments_in_place_count():
    broken = [on("A", "300=600S"), on("A", "310S190=", 310)]
    assert r.side_score(broken[0], broken, SIZE, "right") == 190
    moved = [on("A", "300=600S"), on("A", "600S190=", 310)]
    assert r.side_score(moved[0], moved, SIZE, "right") == 0


rng = random.Random(3)
SEQ = "".join(rng.choice("ACGT") for _ in range(600))
OTHER = SEQ[:300] + {"A": "C", "C": "G", "G": "T", "T": "A"}[SEQ[300]] + SEQ[301:]


def snv(at):
    return [at, SEQ[at], {"A": "G", "C": "T", "G": "A", "T": "C"}[SEQ[at]]]


def copy(gene, *changes, unread=()):
    return {"gene": gene, "all": [list(c) for c in changes], "unread": list(unread)}


def judged(copies, calls, repeats=()):
    wins = r.windows({"HBA2": SEQ, "HBA1": OTHER})
    rows, mask = r.truth(copies, wins, {"HBA2": list(repeats), "HBA1": []})
    table = [{"gene": c, "position": str(at), "ref": a, "alt": b} for c, at, a, b in calls]
    return sorted(x["class"] for x in r.match.match_window(wins, rows, smn.as_predictions(table, wins), mask))


def test_calls_are_judged_against_every_copy():
    copies = [copy("HBA2", snv(100)), copy("HBA1", snv(450))]
    assert judged(copies, [("HBA2", *snv(100)), ("HBA1", *snv(450))]) == ["correct_copy"] * 2
    assert judged(copies, [("HBA1", *snv(100))]) == ["missed.no_record", "wrong_copy"]
    assert judged(copies, [("unknown", *snv(100))]) == ["missed.no_record", "unassigned"]
    assert judged([copy("HBA2"), copy("HBA1")], [("HBA2", *snv(200))]) == ["false_call"]


def alone(copies, calls):
    wins = r.windows({"HBA2": SEQ, "HBA1": OTHER})
    rows, mask = r.truth(copies, wins, {"HBA2": [], "HBA1": []})
    said = smn.as_predictions([dict(zip(("gene", "position", "ref", "alt"), map(str, c))) for c in calls], wins)
    owner = {x["unit_key"]: x["copy_key"] for x in rows}
    claimed = {p["prediction_key"]: p["copy_key"] for p in said}
    got = [{**x, "gene": owner[x["truth_keys"][0]] if x["truth_keys"] else claimed[x["prediction_keys"][0]]}
           for x in r.match.match_window(wins, rows, said, mask)]
    return r.on_one(got, claimed, "HBA2")


def test_a_wrong_claim_counts_for_the_gene_it_is_made_on():
    here, there = ("HBA2", *snv(100)), ("HBA1", *snv(100))
    pseudogene, disease = [copy("HBA2"), copy("HBA1", snv(100))], [copy("HBA2", snv(100)), copy("HBA1")]
    assert alone(pseudogene, [here]) == (0, 1, 0)              # (right, wrong, checkable) on the disease gene
    assert alone(pseudogene, [here, there]) == (0, 1, 0) and alone(pseudogene, [there]) == (0, 0, 0)
    assert alone(disease, [here]) == (1, 0, 1) and alone(disease, [there]) == (0, 0, 1)
    assert alone(disease, [here, there]) == (0, 1, 1)          # on both: nothing says which one was meant
    assert alone([copy("HBA2"), copy("HBA1")], [("unknown", *snv(100))]) == (0, 1, 0)      # placed on the disease gene


def test_what_the_reference_cannot_say_is_set_aside():
    call = [("HBA2", *snv(100))]
    assert judged([copy("HBA2", snv(100)), copy("HBA1")], call, [(90, 110)]) == ["out_of_scope", "out_of_scope"]
    assert judged([copy("HBA2", unread=[(80, 120, 0)]), copy("HBA1")], call) == ["unverified_call"]
    assert judged([copy("HBA2", [90, SEQ[90:150], ""]), copy("HBA1")], call) == ["unverified_call"]     # a long one
    assert judged([copy("HBA2", [0, SEQ[:3], ""]), copy("HBA1")], []) == ["unresolved"]     # where the search ended


def hap(*copies, why="complete"):
    return {"why": why, "copies": list(copies)}


def test_people_with_an_open_haplotype_are_left_out():
    one = copy("HBA2")
    haps = hap(one), hap(one), hap(why="no_copy_found"), hap(why="flagged")
    rows = [{"loci": {"HBA2": h, "IKBKG": h}} for h in haps]
    assert r.whole(rows[:2], "HBA2") == [one, one]
    assert r.whole([rows[0], rows[2]], "HBA2") is None and r.whole([rows[0], rows[2]], "IKBKG") == [one]
    assert r.whole([rows[0], rows[3]], "IKBKG") is None and r.whole([rows[2], rows[2]], "IKBKG") is None
    assert r.whole([rows[0], {"missing_file": True}], "HBA2") is None
    assert r.whole([rows[0], {"loci": {"HBA2": hap(copy(None))}}], "HBA2") is None


def test_from_molecules_to_totals(tmp_path, capsys):
    side = "".join(rng.choice("ACGT") for _ in range(200)), "".join(rng.choice("ACGT") for _ in range(200))
    windows = {"HBA2": side[0] + SEQ + side[1], "HBA1": side[1] + OTHER + side[0]}
    locus = tmp_path / "loci" / "HBA2.json"
    locus.parent.mkdir()
    locus.write_text(json.dumps({"side": "right", "windows": windows, "repeats": {"HBA2": [], "HBA1": []}}))
    at, ref, alt = snv(100)
    read = windows["HBA2"][:200 + at] + alt + windows["HBA2"][201 + at:]
    lines = {"HBA2": f"{200 + at}=1X{799 - at}=", "HBA1": f"200S{at}=1X{299 - at}=1X299=200S"}
    for c, cigar in lines.items():
        start = 1 if c == "HBA2" else 201
        (tmp_path / f"{c}.sam").write_text("".join(
            f"m{i}\t{16 * (i % 2)}\t{c}\t{start}\t60\t{cigar}\t*\t0\t0\t{read}\t{'I' * 1000}\n" for i in range(20)))
    here = tmp_path / "1"
    (here / "HBA2").mkdir(parents=True)
    r.smn.SHARED, keep = 500, r.smn.SHARED
    try:
        r.name(Namespace(locus=locus, out=tmp_path / "named", sam=[tmp_path / "HBA2.sam", tmp_path / "HBA1.sam"]))
    finally:
        r.smn.SHARED = keep
    assert json.loads(capsys.readouterr().out)["parts_named"] == {"HBA2": 20}
    for c in ("HBA2", "HBA1", "unknown"):
        (tmp_path / f"{c}.vcf").write_text("#\n")
    r.table(Namespace(locus=locus, named=tmp_path / "named", out=here / "HBA2" / "calls.tsv",
                      vcf=[tmp_path / f"{c}.vcf" for c in ("HBA2", "HBA1", "unknown")]))
    assert (here / "HBA2" / "calls.tsv").read_text().split("\n")[1] == f"HBA2\t100\t{ref}\t{alt}\t20\t20\t\tCOUNTED"
    (here / "person.txt").write_text("P\n")
    (tmp_path / "ids").write_text("P\n")
    for folder, copies in (("rows", [copy("HBA2", snv(100)), copy("HBA1", snv(450))]), ("before", [copy("HBA2")])):
        (tmp_path / folder).mkdir()
        for n in (1, 2):
            (tmp_path / folder / f"{n}.json").write_text(json.dumps({"donor": "P", "loci": {"HBA2": hap(*copies)}}))
    (here / "HBA2" / "name.json").write_text('{"parts_named": {"HBA2": 20, "HBA1": 4, "unknown": 9}}')
    r.compare(Namespace(loci=locus.parent, twelve=tmp_path / "ids", assemblies=tmp_path / "rows",
                        before=tmp_path / "before", out=tmp_path / "ledger", dir=[here], new_people=False))
    got = json.loads(capsys.readouterr().out)["HBA2"]
    assert got["classes"] == {"disease gene": {"correct_copy": 1}, "other or no name": {"missed.no_record": 1}}
    assert got["all"]["found"] == 0.5 and got["disease_gene"]["judged_claims"] == 1
    # four molecules of HBA1 are too few to show it, so the new reference disagrees here and the old one did not
    assert got["people_whose_molecules_show_other_genes"] == 1
    assert got["people_whose_molecules_showed_other_genes_before"] == 0
    assert (got["reference_changes_added"], got["added_on_a_gene_the_person_lacked_before"]) == (2, 1)
    assert got["reference_changes_removed"] == got["dropped_calls"] == 0


def test_what_the_disease_gene_loses_with_dropped_calls_is_counted(tmp_path, capsys):
    """The gene carries its copy's bases, only molecules without a name show it, and they spell it in another way."""
    one, two = SEQ[:200] + "AAC" + SEQ[203:], SEQ[:200] + "CACT" + SEQ[203:]
    loci, here = tmp_path / "loci", tmp_path / "1"
    (here / "HBA2").mkdir(parents=True), loci.mkdir(), (tmp_path / "rows").mkdir()
    pad = "A" * r.NEAR
    (loci / "HBA2.json").write_text(json.dumps({"windows": {"HBA2": pad + one + pad, "HBA1": pad + two + pad},
                                                "repeats": {"HBA2": [], "HBA1": []}}))
    calls = [("unknown", 200, "", "C"), ("unknown", 201, "A", "C"), ("unknown", 202, "C", "T")]
    (here / "HBA2" / "calls.tsv").write_text("".join(
        "\t".join(map(str, c)) + "\n" for c in [("gene", "position", "ref", "alt"), *calls]))
    (here / "HBA2" / "name.json").write_text('{"parts_named": {"HBA2": 9, "HBA1": 9}}')
    (here / "person.txt").write_text("P")
    (tmp_path / "ids").write_text("P")
    converted = copy("HBA2", [200, "A", "C"], [203, "", "T"])
    for n in (1, 2):
        (tmp_path / "rows" / f"{n}.json").write_text(json.dumps(
            {"donor": "P", "loci": {"HBA2": hap(converted, copy("HBA1"))}}))
    r.compare(Namespace(loci=loci, twelve=tmp_path / "ids", assemblies=tmp_path / "rows", before=None,
                        out=tmp_path / "ledger", dir=[here], new_people=False))
    got = json.loads(capsys.readouterr().out)["HBA2"]
    assert (got["dropped_calls"], got["changes_of_the_disease_gene_lost_with_them"]) == (3, 2)


def test_a_person_whose_reading_failed_counts_as_not_found(tmp_path, capsys):
    loci, pad = tmp_path / "loci", "A" * r.NEAR
    loci.mkdir(), (tmp_path / "rows").mkdir(), (tmp_path / "1").mkdir()
    (loci / "HBA2.json").write_text(json.dumps({"windows": {"HBA2": pad + SEQ + pad, "HBA1": pad + OTHER + pad},
                                                "repeats": {"HBA2": [], "HBA1": []}}))
    (tmp_path / "1" / "person.txt").write_text("P")
    (tmp_path / "ids").write_text("P")
    for n in (1, 2):
        (tmp_path / "rows" / f"{n}.json").write_text(json.dumps(
            {"donor": "P", "loci": {"HBA2": hap(copy("HBA2", snv(100)), copy("HBA1"))}}))
    a = Namespace(loci=loci, twelve=tmp_path / "ids", assemblies=tmp_path / "rows", before=None,
                  out=tmp_path / "ledger", dir=[tmp_path / "1"], new_people=True)
    with pytest.raises(ValueError):
        r.compare(a)                                     # no calls, and nothing says why
    (tmp_path / "1" / "failed").touch()
    r.compare(a)
    got = json.loads(capsys.readouterr().out)["HBA2"]
    assert got["all_calls"]["disease_gene"]["found"]["share"] == 0
    assert got["people_whose_reading_failed"] == "fewer than 5" and got["people_whose_molecules_show_other_genes"] == 0
    assert got["without_people_whose_reading_failed"]["verdict"] == "too little data"
