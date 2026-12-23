"""Gene benchmark B02: counting gene copies from reads the arms never see. Invented sequence and numbers only."""
import gzip
import os
import random
import shutil
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier"))
from gene_benchmark import copy_total as c, variant_count as v  # noqa: E402

tools = pytest.mark.skipif(not all(map(shutil.which, ("cc", "igzip", "curl"))), reason="needs cc, igzip and curl")


def sequence(n, seed):
    return "".join(random.Random(seed).choices("ACGT", k=n))


@pytest.fixture
def folder(tmp_path):
    gene, control = sequence(3000, 1), sequence(3000, 2)
    ws = [(w, g) for g, s in (("SMN", gene), ("SMN.0", control)) for w in filter(None, map(c.kept, v.words(s)))]
    (tmp_path / "words.txt").write_text("".join(w + "\n" for w, _ in ws))
    (tmp_path / "groups.txt").write_text("".join(g + "\n" for _, g in ws))
    return tmp_path, gene, control, ws


@tools
def test_words_are_found_on_both_strands_and_where_they_lie(folder):
    path, gene, control, ws = folder
    tool = c.build_tool(path)
    text = "ACGT" * 5 + gene + "N" + v.revcomp(control).lower()
    (path / "g.fa").write_text(">chr9 text\n" + "".join(text[i:i + 60] + "\n" for i in range(0, len(text), 60)))
    found = c.scan(tool, path / "words.txt", path / "g.fa")
    at = v.words(gene)
    for n, (w, group) in enumerate(ws):
        assert len(found[n]) == 1 and found[n][0][0] == "chr9"
        if group == "SMN":
            assert found[n][0][1] == 20 + at.get(w, at.get(v.revcomp(w)))
    assert 0.2 < len(ws) / 5940 < 0.3


@tools
def test_a_person_with_three_copies_is_counted_as_three(folder):
    path, gene, control, ws = folder
    c.build_tool(path)
    rng, files = random.Random(3), []
    for n in range(2):
        with gzip.open(path / f"{n}.fastq.gz", "wt") as f:
            for i in range(6000):
                s = rng.choices((gene, control), (3, 2))[0]
                k = rng.randrange(len(s) - 100)
                read = s[k:k + 100]
                f.write(f"@{i}\n{read if rng.random() < .5 else v.revcomp(read)}\n+\n{'A' * 100}\n")
        files.append(((path / f"{n}.fastq.gz").as_uri(), 600000))
    got = c.omni_c(path, files, 900000)                       # all of the first file, half of the second
    assert got[:2] == [9000, 900000]
    row = {"id": "p", "source": "omni_c", "sums": c.sums([g for _, g in ws], got[2:])}
    raw = c.raw_totals([dict(row, part="R1"), dict(row, part="R2")])
    assert abs(raw[("omni_c", "SMN")]["p"] - 3) < 0.2
    assert not c.raw_totals([dict(row, part="R1")])             # one mate alone is not a person
    with pytest.raises(RuntimeError, match="too few"):
        c.omni_c(path, files, 1300000)
    whole = (path / "0.fastq.gz").read_bytes()
    (path / "0.fastq.gz").write_bytes(whole[:len(whole) // 2])   # a dropped connection
    with pytest.raises(RuntimeError, match="not complete"):
        c.omni_c(path, files, 900000)


def test_only_words_with_one_known_origin_are_kept(monkeypatch):
    monkeypatch.setattr(c, "WINDOWS", 1)
    genes = {"SMN": {"SMN1": ("chr5", 100, 200), "SMN2": ("chr5", 500, 600)}}
    groups = ["SMN", "SMN", "SMN", ("SMN", 0), ("SMN", 0), ("SMN", 1), ("SMN", 2)]
    pair, one = [("chr5", 110), ("chr5", 510)], [("chr1", 5)]
    in38 = {0: pair, 1: pair + [("chr9", 1)], 2: pair + [("chr5_x_alt", 1)], 3: one, 4: one * 2, 5: one, 6: one}
    in37 = {0: pair, 1: pair, 2: pair + [("hs37d5", 9)], 3: one, 4: one, 5: one, 6: one}
    assert c.pick(genes, {"SMN": 3}, in38, in37, groups) == {"SMN": [0, 2], ("SMN", 1): [5]}


def test_nobody_corrects_their_own_total():
    raw = {str(i): 4.4 for i in range(5)} | {"odd": 8.8}
    totals, shift = c.corrected(raw, dict.fromkeys(raw, 4))
    assert shift == pytest.approx(1.1) and totals["odd"] == pytest.approx(8) and totals["0"] == pytest.approx(4)
    assert c.corrected({"a": 4}, {"a": 4}) == ({}, None)


def test_the_rule_gives_each_of_its_four_answers():
    people = {str(i): 3 if i < 10 else 4 for i in range(40)}
    good = {p: 0.05 if i % 2 else -0.05 for i, p in enumerate(people)}

    def off(wrong):
        return {**good, **{str(39 - i): 1.0 for i in range(wrong)}}
    assert [c.verdict(off(n), people) for n in (0, 4, 5, 8, 9)] == ["passes"] * 2 + ["in_between"] * 2 + ["fails"]
    assert c.verdict({**good, "0": 1, "1": 1, "2": 1}, people) == "in_between"           # 7 of 10 with 3 copies
    assert c.verdict({p: x * 8 for p, x in good.items()}, people) == "in_between"          # all within, too wide
    assert c.verdict(dict(list(good.items())[:19]), people) == "too_few"
    assert c.verdict(good, dict.fromkeys(people, 4)) == "too_few"
    trio = {str(i) for i in range(10)}
    assert c.verdict(good, people, trio) == "passes" and c.verdict(good, people, {"0"}) == "in_between"
    assert c.verdict({p: x + 0.3 * (p in trio) for p, x in good.items()}, people, trio) == "in_between"
