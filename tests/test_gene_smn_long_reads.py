"""SMN with long reads alone: run lists, naming, and the form of a change. Invented records only."""
import argparse
import io
import json
import os
import random
import sys
from itertools import groupby

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier"))
from gene_benchmark import smn_long_reads as s  # noqa: E402

KEY = b"k" * 32
BAM = "submissions/X--{}/{}/01_02_25_R1041_UL_HPRC_{}_{}_dorado{}_sup5.bam"


def key(who, n=1, version="0.9.1", submission=s.RERUNS[1]):
    return BAM.format(submission, who, who, n, version)


def test_run_list_takes_the_newest_base_calling_and_only_the_named_sets():
    listing = [(5, key("NA00001")), (7, key("NA00001", version="0.10.0")), (3, key("NA00001", 2)),
               (9, key("NA00002", submission="OTHER")), (4, key("NA00001", 3, submission=s.TOPUP)),
               (4, key("NA00003", submission=s.TOPUP)),
               (1, key("NA00001") + ".txt")]
    got = s.run_lists(listing, {"old_run"})
    assert list(got) == ["NA00001"] and [size for size, _ in got["NA00001"]] == [7, 3, 4]
    with pytest.raises(ValueError):
        s.run_lists(listing, {s.run_name(key("NA00001", 2))[0]})


def test_the_person_has_no_role_and_the_choice_repeats():
    ids = [f"p{i}" for i in range(20)]
    able = s.choose(ids, ids[:5], {i: [] for i in ids[:15]}, set(ids[2:]) | {"other"}, KEY)
    assert len(able) == 10 and set(able) == set(ids[5:15])
    assert able == s.choose(ids[::-1], ids[:5], {i: [] for i in ids[:15]}, ids[2:], KEY)


def line(name, cigar, seq, start=0, flag=0, target="SMN1"):
    fields = [name, str(flag), target, str(start + 1), "60", cigar, "*", "0", "0", seq, "5" * len(seq)]
    return s.Alignment("\t".join(fields))


def test_an_alignment_counts_an_indel_once():
    x = line("m", "2S3=1X2I2=4D3=", "NNACGTTTACGGG", 10)
    assert x.span() == (2, 13) and x.matches() == 8 and x.identity() == 8 / 11
    assert x.differences(0, 13) == 3 and x.differences(6, 13) == 2 and x.differences(9, 13) == 1
    assert x.stretch(12, 15) == (4, 9) and x.stretch(16, 20) is None
    assert x.bases([9, 13, 14, 17, 20]) == {13: "T", 14: "A", 20: "G"}


@pytest.fixture
def small(monkeypatch):
    """A gene of 100 bases with 100 after it, which tell the two genes apart at every eighth base."""
    monkeypatch.setitem(s.SMN, "genes", {"SMN1": (1000, 1100), "SMN2": (100, 200)})
    monkeypatch.setitem(s.SMN, "flank", 100)
    monkeypatch.setattr(s, "SHARED", 50)


def on_both(name, first, last, gene="SMN1", flag=0, before=0, all_=300):
    """A molecule of `gene` over [first, last) of the window, as it lies on either gene."""
    seq = "A" * all_
    rest = all_ - before - (last - first)
    clip = lambda x: (f"{before}S" if before else "") + x + (f"{rest}S" if rest else "")  # noqa: E731
    own = clip(f"{last - first}=")
    ops = "".join("X" if p >= 200 and p % 8 == 0 else "=" for p in range(first, last))
    other = clip("".join(f"1{c}" for c in ops))
    one, two = (own, other) if gene == "SMN1" else (other, own)
    return line(name, one, seq, first, flag), line(name, two, seq, first, flag, "SMN2")


def test_a_molecule_is_named_only_by_enough_of_the_sequence_after_the_gene(small):
    assert s.name_molecule(*on_both("m", 0, 300)) == "SMN1"
    assert s.name_molecule(*on_both("m", 0, 300, "SMN2")) == "SMN2"
    assert s.name_molecule(*on_both("m", 0, 240)) is None         # five places are too few
    assert s.name_molecule(*on_both("m", 0, 200)) is None         # ends with the gene


def test_a_molecule_with_two_copies_becomes_two_reads(small, tmp_path, capsys):
    copies = [on_both("m", 0, 300, "SMN1", all_=700), on_both("m", 0, 300, "SMN2", 0x800, 400, 700),
              on_both("n", 0, 150, flag=16)]
    for n, name in enumerate(("one", "two")):
        (tmp_path / name).write_text("@SQ\tSN:x\tLN:9\n" + "".join("\t".join(c[n].fields) + "\n" for c in copies))
    s.do_name(argparse.Namespace(smn1=tmp_path / "one", smn2=tmp_path / "two", out=tmp_path / "out"))
    got = json.loads(capsys.readouterr().out)
    assert got["parts_named"] == {"SMN1": 1, "SMN2": 1, "unknown": 1} and got["molecules_with_two_copies"] == 1
    text = {k: (tmp_path / "out" / f"{k}.sam").read_text().split("\n") for k in ("SMN1", "SMN2", "unknown")}
    reads = {k: [x.split("\t")[:3] for x in lines if x and x[0] != "@"] for k, lines in text.items()}
    assert reads == {"SMN1": [["m/1", "0", "SMN1"]], "SMN2": [["m/2", "0", "SMN2"]], "unknown": [["n/1", "16", "SMN1"]]}


def test_a_change_gets_the_form_of_the_reference():
    assert s.plain("GGTAAAAC", 6, "AC", "C") == (3, "A", "")
    assert s.plain("GGTAAAAC", 2, "T", "TA") == (3, "", "A")
    assert s.plain("GGTAAAAC", 1, "GTA", "GCA") == (2, "T", "C")


def test_table_adds_what_the_caller_leaves_out_and_drops_errors_of_one_strand(small, tmp_path):
    gene, cut = "ACGT" * 75, 160
    for g in ("SMN1", "SMN2"):
        (tmp_path / f"{g}.fa").write_text(f">{g}\n{gene}\n")
        (tmp_path / f"{g}.sam").write_text("")
    # 40 molecules, 20 of each strand. T at 120 on every fourth; G at 140 on 8 of one strand only.
    lines = []
    for n in range(40):
        seq, flag = list(gene), 16 * (n % 2)
        for at, base, with_it in ((120, "T", n % 8 in (0, 1)), (140, "G", flag and n < 16)):
            seq[at] = base if with_it else seq[at]
        cigar = "".join(f"{len(list(g))}{op}" for op, g in groupby("=X"[a != b] for a, b in zip(gene, seq)))
        lines.append("\t".join([f"m{n}", str(flag), "SMN1", "1", "60", cigar, "*", "0", "0", "".join(seq), "*"]) + "\n")
    (tmp_path / "SMN1.sam").write_text("".join(lines))
    (tmp_path / "unknown.sam").write_text("")
    row = "x\t{}\t.\t{}\t{}\t60\tPASS\t.\tGT:DP:AD:ALTREADS\t{}:9:{}:{}\n"
    one, both = ",".join(f"m{n}" for n in range(1, 21, 2)), ",".join(f"m{n}" for n in range(10))
    (tmp_path / "1").write_text("##h\n" + row.format(101, "A", "G", "0|1", "5,4", one)
                                + row.format(50, "C", "T", "1|1", "0,9", one)
                                + row.format(105, "A", "C,T", "0|2", "5,1,3", one)
                                + row.format(cut, "TA", "T", "0|1", "30,10", one)
                                + row.format(cut + 20, "TA", "T", "0|1", "30,10", both))
    (tmp_path / "2").write_text(row.format(101, "A", "G", "0|0", "9,0", one))
    (tmp_path / "3").write_text("")
    s.do_table(argparse.Namespace(targets=tmp_path, named=tmp_path, smn1=tmp_path / "1", smn2=tmp_path / "2",
                                  unknown=tmp_path / "3", out=tmp_path / "t"))
    assert (tmp_path / "t").read_text().split("\n")[1:-1] == [
        "SMN1\t1000\tA\tG\t4\t9\t0|1\tPASS", "SMN1\t1004\tA\tT\t3\t9\t0|2\tPASS",
        "SMN1\t1020\tA\tT\t10\t40\t\tCOUNTED", "SMN1\t1080\tA\t\t10\t40\t0|1\tPASS"]


def test_the_right_person_is_closest():
    rng = random.Random(1)
    genotypes = {at: {who: rng.randrange(3) for who in "abcdef"} for at in range(40)}
    counts = {at: (4 * (2 - g["c"]), 4 * g["c"]) for at, g in genotypes.items()} | {99: (1, 0)}
    off = s.closest(counts, genotypes)
    assert off["c"] == 0 and min(off, key=off.get) == "c"


def test_stream_writes_parts_in_order_and_refuses_another_file(tmp_path, monkeypatch):
    data = bytes(range(256)) * 10
    tool = tmp_path / "curl"
    (tmp_path / "file").write_bytes(data)
    tool.write_text(f"#!{sys.executable}\nimport sys\na = sys.argv\nif 'If-Match: \"tag\"' not in a: sys.exit(22)\n"
                    f"lo, hi = map(int, a[a.index('-r') + 1].split('-'))\n"
                    f"sys.stdout.buffer.write(open(a[-1], 'rb').read()[lo:hi + 1])\n")
    tool.chmod(0o755)
    monkeypatch.setenv("PATH", f"{tmp_path}:{os.environ['PATH']}")
    monkeypatch.setattr(s, "PART", 300)
    monkeypatch.setattr(s.time, "sleep", lambda _: None)
    ask = argparse.Namespace(url=str(tmp_path / "file"), size=len(data), etag="tag", log=tmp_path / "log", threads=3)
    out = io.BytesIO()
    s.do_stream(ask, out)
    assert out.getvalue() == data and json.loads(ask.log.read_text())["bytes"] == len(data)
    ask.etag = "other"
    with pytest.raises(RuntimeError):
        s.do_stream(ask, io.BytesIO())


def test_calls_are_compared_with_the_assembly_and_unnamed_ones_only_where_they_add_something():
    one = "ACGTTGCAATCCGGATTACAGGCATCAGTCGTAACGTGCT"
    two = one[:20] + "C" + one[21:]                        # the genes differ at base 20
    windows = [{"window_key": "SMN", "copy_key": g, "contig": "chr5", "start": at, "strand": "+", "sequence": seq,
                "blocks": [[0, 0, 40]]} for g, at, seq in (("SMN1", 1000, one), ("SMN2", 100, two))]
    usable = [["1.1", "usable", []]]
    person = {"mask": {"SMN1": [[1000, 1040]], "SMN2": [[100, 140]]}, "changes": [
        ["SMN1", 1005, "G", "T", usable], ["SMN2", 110, "C", "A", usable], ["SMN2", 125, "C", "", usable]]}
    calls = [dict(zip(("gene", "position", "ref", "alt"), x)) for x in (
        ("SMN1", "1005", "G", "T"), ("unknown", "1005", "G", "T"),      # the second only repeats the first
        ("unknown", "1010", "C", "A"),                                  # SMN2's change, gene not known
        ("unknown", "1020", "G", "C"),                                  # SMN2's own base
        ("SMN1", "1025", "C", ""),                                      # SMN2's deletion on SMN1
        ("SMN2", "131", "T", "G"))]                                     # nobody has it
    got = sorted((r["class"], r["kind"]) for r in s.compare(person, calls, windows))
    assert got == [("correct_copy", "one base"), ("false_call", "one base"), ("unassigned", "one base"),
                   ("wrong_copy", "indel")]


def test_an_insertion_that_only_turns_one_gene_into_the_other_says_nothing():
    one = "TTGACCATGCAAGTCTGAGGCAAGCATTACAGGCATGAGC"
    two = one[:20] + "GCAAG" + one[20:]                    # a second GCAAG in SMN2, so the place is not unique
    wins = {g: s.match.Window({"window_key": "SMN", "copy_key": g, "contig": "chr5", "start": 0, "strand": "+",
                               "sequence": seq, "blocks": blocks})
            for g, seq, blocks in (("SMN1", one, [[0, 0, 40]]), ("SMN2", two, [[0, 0, 20], [25, 20, 20]]))}
    call = {"gene": "unknown", "position": "20", "ref": "", "alt": "GCAAG"}
    assert s.as_predictions([call], wins) == [] and len(s.as_predictions([{**call, "alt": "GCTAG"}], wins)) == 1
    assert len(s.as_predictions([{**call, "gene": "SMN1"}], wins)) == 1
    assert len(s.as_predictions([{**call, "position": "35", "ref": "T", "alt": "A"}], wins)) == 1


def test_differences_side_by_side_spelled_in_another_way_say_nothing_if_asked_together():
    one = "TTGACCATGCAAGTCGGGGTTACAGGCATGAGCTTGCAACT"
    two = one[:15] + "GAG" + one[19:]          # aligned as a changed base at 16 and a deletion at 18
    wins = {g: s.match.Window({"window_key": "SMN", "copy_key": g, "contig": "chr5", "start": 0, "strand": "+",
                               "sequence": seq, "blocks": blocks})
            for g, seq, blocks in (("SMN1", one, [[0, 0, 41]]), ("SMN2", two, [[0, 0, 18], [18, 19, 22]]))}
    first, second, real = ({"gene": "unknown", "position": p, "ref": r, "alt": a}
                           for p, r, a in (("15", "G", ""), ("17", "G", "A"), ("22", "C", "G")))
    assert len(s.as_predictions([first, second], wins)) == 2               # as the SMN study was counted
    assert s.as_predictions([first, second], wins, together=True) == []
    assert len(s.as_predictions([first, second, real], wins, together=True)) == 3        # not SMN2's sequence
    # the same three bases as an insertion right before a changed one, and a deletion after them
    calls = [{"gene": "unknown", "position": p, "ref": r, "alt": a}
             for p, r, a in (("15", "", "G"), ("15", "G", "A"), ("17", "GG", ""))]
    assert s.as_predictions(calls, wins, together=True) == []


def test_the_check_needs_enough_people_and_few_wrong_claims():
    two, three = [["1", "SMN1"], ["2", "SMN1"]], [["1", "SMN1"], ["1", "SMN1"], ["2", "SMN1"]]
    good = ["correct_copy"] * 19 + ["missed.no_record", "out_of_scope"]
    got = s.gate([(good, three)] * 5 + [(good, two)] * 3)
    assert (got["result"], got["judged_claims"], got["wrong"], got["found"]) == ("pass", 152, 0, 0.95)
    assert got["people_with_three_copies_of_a_gene"] == 5
    assert s.gate([(good, three)] * 4 + [(good, two)] * 4)["people_with_three_copies_of_a_gene"] == "too few to say"
    assert s.gate([(good, two)] * 7)["result"] == "open"                                       # too few people
    assert s.gate([(good[-9:], two)] * 8)["result"] == "open"                                  # 56 judged claims
    assert s.gate([(good + ["false_call"] * 2, two)] * 8)["result"] == "fail"                  # 2 of 21 wrong
    assert s.gate([(good + ["missed.no_record"] * 5, two)] * 8)["result"] == "fail"            # 19 of 25 found


def test_a_run_is_used_if_nobody_else_fits_it_clearly_better():
    off = {"own": 0.05, "neighbour": 0.03, "other": 0.3}
    assert s.belongs(off, "own", 50) and s.belongs(off, "neighbour", 50)
    assert not s.belongs(off, "own", 49) and not s.belongs(off, "other", 200) and not s.belongs(off, "missing", 200)
    assert not s.belongs({**off, "neighbour": 0.01}, "own", 200)
