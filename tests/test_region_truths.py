"""Two truths of the same people against each other, on invented files (pipeline/benchmark/frontier/region_screen/region_truths.py)."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "pipeline" / "benchmark" / "frontier" / "region_screen"))
import region_truths as rt  # noqa: E402

HEAD = "region\tperson\tarm\tstatus\ttruth_records\ttp_truth\tfn\ttp_call\tfp\n"


def world(at, beds, positions, counts):
    d = at / "regions" / "chr1_100-900" / "truth"
    d.mkdir(parents=True)
    (at / "tables").mkdir()
    for p in beds:
        for h in "12":
            (d / f"r_{p}_{h}.bed").write_text("".join(f"chr1\t{s}\t{e}\n" for s, e in beds[p]))
            (d / f"r_{p}_{h}.vcf").write_text("#CHROM\n" + "".join(f"chr1\t{x}\t.\tA\tC\t60\tPASS\t.\n" for x in positions[p]))
    (at / "tables" / "chr1_100-900.tsv").write_text(HEAD + "".join(
        f"r\t{p}\t{arm}\tok\t9\t" + "\t".join(map(str, n)) + "\n" for p, n in counts.items() for arm in ("mc", at.name)))


def test_totals_of_two_truths_name_nobody(tmp_path):
    whole, positions = [(100, 900)], {p: [200, 300, 700] for p in "SDVX"}
    # S: nothing differs. D: the new truth judges less, and the scores move. V: one variant differs, and they don't. X: they move without a cause
    world(tmp_path / "old", dict.fromkeys("SDVX", whole), positions, {p: (8, 2, 8, 0) for p in "SDVX"})
    world(tmp_path / "new", {**dict.fromkeys("SVX", whole), "D": [(100, 600)]}, {**positions, "V": [200, 301, 700]},
          {"S": (8, 2, 8, 0), "D": (5, 0, 5, 0), "V": (8, 2, 8, 0), "X": (8, 3, 8, 0)})
    rt.main(str(tmp_path / "o.json"), *(str(tmp_path / x) for x in ("old/regions", "new/regions", "old/tables", "new/tables")))
    got = json.loads((tmp_path / "o.json").read_text())["regions"]["chr1_100-900"]
    assert got["judged_bases"] == {"old": 3200, "new": 2900, "both": 2900}
    assert got["variants_where_both_judge"] == {"same": 2 * (3 + 2 + 2 + 3), "only_old": 2, "only_new": 2}
    assert (got["same_counts_in_every_arm"], got["of_these_truths_differ"], got["other_counts_although_the_truths_agree"]) == (2, 1, 1)
    assert list(got["f1"]) == ["mc"] and got["f1"]["mc"]["largest_move_of_one_person"] == 11.11   # 88.89 to 100
