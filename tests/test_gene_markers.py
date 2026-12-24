import json
import random
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "pipeline/benchmark/frontier"))
from gene_benchmark import gene_markers as g  # noqa: E402

rng = random.Random(1)
REF = "".join(rng.choice("ACGT") for _ in range(300))
OTHER = REF[:200] + ("A" if REF[200] != "A" else "C") + REF[201:]


def test_a_copy_is_rebuilt_also_when_a_deletion_runs_past_the_gene():
    assert g.rebuild(10, "ACGTACGT", [(16, "G", "T"), (11, "CG", ""), (14, "", "TT")]) == "ATTTACTT"
    assert g.rebuild(10, "ACGTACGT", [(15, "CGTAAAC", "")]) == "ACGTA"
    with pytest.raises(ValueError):
        g.rebuild(10, "ACGTACGT", [(11, "G", "T")])


def test_one_base_that_differs_is_one_site_and_a_converted_copy_lowers_its_share():
    windows = {"SMN1": (0, REF), "SMN2": (0, OTHER)}
    got = g.marks({"SMN1": [REF] * 10, "SMN2": [OTHER] * 10}, "SMN2", "SMN1", windows, 31)
    assert got["in_90%_and_at_most_0%_of_other"] == {"words": 31, "sites": 1, "first_and_last_site": [200, 200]}
    copies = {"SMN1": [REF] * 10, "SMN2": [OTHER] * 8 + [REF] * 2}
    got = g.marks(copies, "SMN2", "SMN1", windows, 31)
    assert got["in_90%_and_at_most_0%_of_other"]["words"] == 0 and got["best_share_with_none_in_other"] == 0.8
    assert got["in_80%_and_at_most_0%_of_other"]["sites"] == 1
    assert g.marks(copies, "SMN1", "SMN2", windows, 31)["best_share_with_none_in_other"] == 0


def test_the_output_holds_no_person(tmp_path):
    (tmp_path / "w.jsonl").write_text("".join(
        json.dumps({"copy_key": k, "start": 0, "sequence": s}) + "\n" for k, s in (("SMN1", REF), ("SMN2", OTHER))))
    (tmp_path / "v.tsv").write_text("donor\thaplotype\tcopy\tgene\tposition\tref\talt\n" + "".join(
        f"invented\t1\t{n}\t{k}\t\t\t\n" for n, k in enumerate(("SMN1", "SMN2", ""))))
    out = subprocess.run([sys.executable, g.__file__, "--variants", tmp_path / "v.tsv", "--windows",
                          tmp_path / "w.jsonl"], capture_output=True, text=True, check=True).stdout
    assert json.loads(out)["copies"] == {"SMN1": 1, "SMN2": 1} and "invented" not in out
