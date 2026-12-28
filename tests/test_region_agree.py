"""Do two methods agree on a change and its copy, on invented sequence (region_screen/region_agree.py)."""
import csv
import gzip
import json
import shutil
import sys
from collections import Counter
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "pipeline/benchmark/frontier"), str(ROOT / "pipeline/benchmark/frontier/region_screen"), str(ROOT / "tests")]
import region_agree as ra  # noqa: E402
import region_calls as rc  # noqa: E402
import region_genes as rg  # noqa: E402
from test_region_genes import START, moved, snv, world  # noqa: E402


@pytest.mark.parametrize("strand", (1, -1))
def test_the_four_groups_and_the_combined_answer(strand):
    d, wins = world(strand)
    v = [snv(d.R, 200 + x) for x in (50, 150, 250, 350, 450, 550)]
    mask = [("c", START, START + len(d.R))]
    truth = rg.rows(d, [set(v), set()], wins, "unit_key", lambda s, n: "t")
    fake = snv(d.R, 700)
    one = [set(v[:5]) | {fake}, {v[0]}], [], [], [], set()
    # the first the same, but on one chromosome only; the second on the other copy; the third open; no answer at the fourth; the fifth not reported
    two = [{v[0], moved(d.R, v[1], strand)}, set()], [{v[2]}], [(v[3][0] - 5, v[3][0] + 5)], [], set()
    (a, _, _), (b, open_, _) = ra.calls_of(d, wins, one), ra.calls_of(d, wins, two)
    at = lambda x: ("gene", START + x[0], x[1], x[2])  # noqa: E731
    G = ra.GROUPS
    assert ra.groups(d, wins, a, b, open_, two[2]) == dict(zip(map(at, [*v[:5], fake]), (G[0], G[1], G[1], G[3], G[2], G[2])))
    both, n = ra.agree(a, b), Counter()
    assert [(ra.place(r), r["dose"]) for r in both] == [(at(v[0]), None)]
    disputed = [(x[0], x[0] + 1) for x in (*v[1:5], fake)]
    assert ra.judge(d, wins, truth, both, [], set(), mask, disputed, "both", n) == {at(v[0]): False}
    assert n["changes"] == 6 and n["both|right copy"] == 1 and n["both|cannot tell"] == 4 and n["both|missed"] == 1
    # one method alone: the invented change is wrong, and it is the one that kept its own spelling
    assert ra.judge(d, wins, truth, a, [], {at(fake)}, mask, [], "one", n)[at(fake)] is True
    assert (n["one|findings"], n["one|wrong findings"], n["one|own findings"], n["one|own wrong"]) == (6, 1, 1, 1)


def row(right, found, bad):
    return {"right copy": right, "findings": found, "wrong findings": bad, "own findings": 0, "own wrong": 0}


def test_one_method_is_taken_where_it_finds_as_many():
    rows = [row(100, 120, 20), row(80, 90, 10), row(40, 41, 1)]
    assert ra.at(rows, 90) == (row(90, 105, 15), [0, 1])
    assert ra.at(rows, 80) == (rows[1], [1])
    assert ra.at(rows, 20) == (rows[2], [2])    # its strictest limit still finds more
    assert ra.at(rows, 110) == (rows[0], [0])   # it never finds as many


def counts(both_bad, both_right=90):
    out = []
    for r in range(4):
        for p in range(5):
            n = {"changes": 100, "both|right copy": both_right, "both|findings": both_right + both_bad + (p == r), "both|wrong findings": both_bad + (p == r)}
            for arm, rows in ("one", {0: (95, 105, 10), 10: (90, 98, 8)}), ("two", {0: (95, 110, 15), 90: (85, 97, 12)}):
                for x, (right, found, bad) in rows.items():
                    n |= {f"{arm}@{x}|right copy": right, f"{arm}@{x}|findings": found, f"{arm}@{x}|wrong findings": bad}
            out += [(f"r{r}", "g", f"p{p}", k, v) for k, v in n.items()]
    return out


def test_the_parts_of_the_rule():
    good = ra.verdict(counts(2), ["one", "two"])
    assert good["worth_a_test"] and good["better_method_minus_both"]["method"] == "one"
    assert good["wrong_share"] == {"both": round(2.2 / 92.2, 4), "one": round(8 / 98, 4), "two": round(13.5 / 103.5, 4)}
    assert (good["people"], good["regions"], good["genes"]) == (5, 4, 4)
    assert good["limits_at_the_same_number_of_right_changes"] == {"one": [10], "two": [0, 90]}
    # two panels with one program that do as well leave nothing to test
    control = lambda passes, both: ra.verdict(counts(2), ["one", "two"], {"worth_a_test": passes, "wrong_share": {"both": both}})["worth_a_test"]  # noqa: E731
    assert control(False, 0.05) and not control(True, 0.05) and not control(False, 0.01)
    # as good as a stricter limit is not enough
    same = ra.verdict(counts(7), ["one", "two"])
    assert not same["worth_a_test"] and same["parts"]["2. nine tenths of the changes kept"]
    # reliable, but it says too little
    few = ra.verdict(counts(0, 50), ["one", "two"])
    assert not few["worth_a_test"] and few["parts"]["1. a third fewer wrong findings"] and not few["parts"]["2. nine tenths of the changes kept"]


def test_the_single_methods_are_counted_as_in_the_gene_table(tmp_path):
    pytest.importorskip("mappy")
    from test_region_calls import world as whole_window
    w = Path(whole_window(tmp_path))
    shutil.copy(w / "geno" / "P_mc.vcf", w / "geno" / "P_twin.vcf")
    d = rc.load(str(w), str(tmp_path / "sd.bed"), "truth/r")
    genes = {"twin": (92_000, 108_000), "alone": (10_000, 20_000)}
    table = rg.table(d, "R", genes, ["mc"])["genes"]
    for g, _, n in ra.count(d, genes, ["mc", "twin"], [[0.0], [0.0]], {}):
        x = table[g]["arms"]["mc"]
        for name in "mc@0", "both":   # a method agrees with itself everywhere
            assert {k: n[f"{name}|{k}"] for k in ("right copy", "wrong copy", "findings", "wrong findings")} == \
                   {k: x[k] or 0 for k in ("right copy", "wrong copy", "findings", "wrong findings")}
        assert n["changes"] == x["changes"] > 0 and not n["only the second|findings"]
        assert not [k for k in n if k.startswith((*ra.GROUPS[1:],)) and n[k]]
    # the same from the command line, for one person
    with gzip.open(tmp_path / "g.gtf.gz", "wt") as fh:
        fh.writelines(f'T\t.\tgene\t{d.start + s + 1}\t{d.start + e}\t.\t+\t.\tgene_name "{g}"; gene_biotype "protein_coding";\n' for g, (s, e) in genes.items())
    (tmp_path / "s.json").write_text(json.dumps({"regions": [{"region": "R", "genes": [[g, 1] for g in genes]}]}))
    said = lambda *more: (ra.main(["count", str(w), "R", *(str(tmp_path / x) for x in ("sd.bed", "g.gtf.gz", "s.json", "o")), "mc", "twin",  # noqa: E731
                                   "--limits", "0", "--second-limits", "0", *more]), (tmp_path / "o.twin.tsv").read_text())[1]
    assert f"R\ttwin\tP\tboth|right copy\t{table['twin']['arms']['mc']['right copy']}\n" in said("--person", "P", "--without", "alone")
    assert "alone" not in said("--without", "alone") and not said("--person", "Q")


def test_the_verdict_names_nobody(tmp_path):
    with open(tmp_path / "c.tsv", "w") as fh:
        csv.writer(fh, delimiter="\t").writerows(counts(2))
    ra.main(["verdict", str(tmp_path / "o.json"), "one", "two", str(tmp_path / "c.tsv")])
    text = (tmp_path / "o.json").read_text()
    assert json.loads(text)["worth_a_test"] and not any(f'"p{i}"' in text for i in range(5))
