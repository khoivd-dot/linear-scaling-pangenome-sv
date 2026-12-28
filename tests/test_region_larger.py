import json
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier", "region_screen"))
import region_larger as w  # noqa: E402

A, B, C, D, E = (5, "A", "T"), (6, "C", "G"), (7, "G", "T"), (95, "T", "C"), (9, "A", "G")
R = "chr1:0-100"


def write(folder, who, *two, judged=100):
    folder.mkdir(parents=True, exist_ok=True)
    for h, rows in enumerate(two, 1):
        (folder / f"r_{who}_{h}.vcf").write_text("#\n" + "".join(f"chr1\t{p}\t.\t{r}\t{a}\n" for p, r, a in rows))
        (folder / f"r_{who}_{h}.bed").write_text(f"chr1\t0\t{judged}\n")


@pytest.fixture
def job(tmp_path, monkeypatch):
    at = R.replace(":", "_")
    haps, truth, panel = tmp_path / "haps" / at, tmp_path / "t" / at / "truth", tmp_path / "p" / at / "cut" / "pathwalk_exact"
    write(haps, "P0", [], []); write(haps, "P1", [], [A])
    write(truth, "X", [A, B], [A, C, D], judged=90)       # D lies where X can't be judged
    panel.mkdir(parents=True); (panel / "uncut.vcf").write_text("##x\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP0\tP1\n")
    (tmp_path / "r").write_text(json.dumps({"regions": [R]}))
    monkeypatch.setattr(w, "SAME", (R,))

    def run(what):
        getattr(w, what)(*(str(tmp_path / x) for x in ("r", "haps", "p", "t", "out")))
        return json.loads((tmp_path / "out").read_text())
    return haps, run


def test_count(job):
    haps, run = job
    for i in range(1, 29):
        write(haps, f"NEW{i:02d}", *([B, E], [E]) if i == 3 else ([], []))
    write(haps, "NEW29", [C])                              # one haplotype only: cannot enter
    write(haps, "Q", [C], [C])                             # assembled, but neither in our panel nor new
    got = run("count")
    row = got["regions"][R]
    assert row["true"] == 3 and row["haplotypes"] == {"40": 4, "100": 60}
    assert row["percent_in_none"] == {"40": 66.67, "60": 55.56, "80": 44.44, "100": 33.33}    # B stays missing with chance 2/3, then 1/3
    assert row["offered_and_in_none_of_the_ten"] == {"40": 0, "100": 1} and got["answer"] == "build"


def test_check(job, monkeypatch):
    _, run = job
    monkeypatch.setattr(w, "HIGHEST", 70); monkeypatch.setattr(w, "FIRST_COUNT", 66); monkeypatch.setattr(w, "TRUE", 3)
    assert run("check")["mean_percent_in_none_at_40"] == 66.67
    for name, bad in (("FIRST_COUNT", 65), ("HIGHEST", 66), ("TRUE", 4)):
        with monkeypatch.context() as m, pytest.raises(SystemExit, match="stopped"):
            m.setattr(w, name, bad)
            run("check")


def test_people_must_fit(job):
    haps, run = job
    write(haps, "X", [A], [A])
    with pytest.raises(AssertionError, match="own truth"):
        run("count")
    for h in "12":
        os.remove(haps / f"r_X_{h}.vcf"); os.remove(haps / f"r_P1_{h}.vcf")
    with pytest.raises(AssertionError, match="no sequence"):
        run("count")


@pytest.mark.parametrize("shares, answer", [([(10, 7), (10, 8), (10, 9)], "build"), ([(10, 1), (10, 9.5), (10, 9.5)], "stop"), ([(10, 8.5)] * 3, "stop")])
def test_answer(shares, answer):
    assert w.summary({i: {"percent_in_none": {40: a, 60: a, 80: b, 100: b}} for i, (a, b) in enumerate(shares)})["answer"] == answer


def test_rows_name_nobody(tmp_path, capsys):
    who = [f"HG{i:05d}" for i in range(32)]
    names = [(f"{x}_{h}_hprc_r2_v1.0.1.fa.gz", x) for x in who for h in (("pat", "mat") if x > "HG00010" else ("hap1", "hap2"))]
    lines = [f"working/HPRC/{x}/assemblies/release2/{f}{end}\n" for f, x in names if f != "HG00004_hap2_hprc_r2_v1.0.1.fa.gz" for end in ("", ".fai", ".gzi")]
    (tmp_path / "list").write_text("".join(lines)); (tmp_path / "more").write_text("\n".join(who))
    where = [str(tmp_path / x) for x in ("list", "more", "out")]
    w.rows(*where)
    got = [x.split("\t") for x in (tmp_path / "out").read_text().splitlines()]
    assert got[0] == ["sample", "hap", "assembly", "url"] and len(got) == 61 and "1 spares used" in capsys.readouterr().out   # HG00004 has one only
    assert got[60][:3] == ["NEW30", "2", "HG00030_pat_hprc_r2_v1.0.1"] and got[60][3].endswith("/HG00030/assemblies/release2/HG00030_pat_hprc_r2_v1.0.1.fa.gz")
    (tmp_path / "list").write_text("")
    with pytest.raises(AssertionError, match="not 30"):
        w.rows(*where)
