"""test2_ends.py and test2_rescore.py on made-up files: which scored records lie where path-walk had not compared a haplotype."""
import json
import os
import subprocess
import sys

import pytest

SCRIPT = os.path.join(os.path.dirname(__file__), "..", "pipeline", "benchmark", "frontier", "gene_benchmark", "test2_ends.py")


def vcf(path, sample, rows):
    head = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + sample + "\n"
    path.write_text(head + "".join(f"chr22\t{p}\t.\tA\tC\t60\tPASS\t.\tGT\t{g}\n" for p, g in rows))


def test_counts_by_zone(tmp_path):
    for d in ("p", "t", "r"):
        (tmp_path / d).mkdir()
    (tmp_path / "cov.tsv").write_text("chr22\t1000\t9000\tS1\t1\nchr22\t3000\t9000\tS1\t2\n")
    vcf(tmp_path / "p" / "deconstruct.bubbles.vcf", "S1", [(2001, "0|1"), (2101, "1|."), (5001, "0|1")])
    vcf(tmp_path / "p" / "pathwalk.bubbles.vcf", "S1", [(2101, "1|0"), (5001, "0|1")])
    vcf(tmp_path / "p" / "pathwalk.vcf", "S1", [(1201, "0|1"), (5001, "1|1")])
    (tmp_path / "t" / "segdups.bed").write_text("chr22\t0\t6000\n")
    for h in (1, 2):
        (tmp_path / "t" / f"r22_X_{h}.bed").write_text("chr22\t1000\t8000\n")
        vcf(tmp_path / "t" / f"r22_X_{h}.vcf", "X", [(2001, "1"), (5001, "1"), (7001, "1"), (8501, "1")])
    for p in ("deconstruct", "pathwalk"):
        vcf(tmp_path / "r" / f"calls_X_{p}.vcf", "X", [(5001, "1/1")] + [(2001, "1/1")] * (p == "deconstruct"))
        n = {"tp_base": 1, "fn": 1, "tp_call": 1, "fp": 0}
        (tmp_path / "r" / f"vcfeval_X_{p}.json").write_text(json.dumps({"sd": n, "other": n}))
    out = tmp_path / "o.json"
    subprocess.run([sys.executable, SCRIPT, tmp_path / "cov.tsv", out, "--panels", tmp_path / "p", "--truth", tmp_path / "t",
                    "--results", tmp_path / "r"], check=True)
    r = json.loads(out.read_text())
    assert r["people"] == 1 and r["bp"] == {"none": 6000, "1-9": 2000, "10-29": 0, "30+": 0}
    assert r["callable_bp"]["sd"]["1-9"] == 2000 and r["callable_bp"]["other"]["none"] == 2000
    assert r["truth_records"]["sd"] == {"none": 1, "1-9": 1, "10-29": 0, "30+": 0} and r["truth_records"]["other"]["none"] == 1
    assert [r["calls"][p]["sd"]["1-9"] for p in ("deconstruct", "pathwalk")] == [1, 0]
    assert r["sd_share_outside_none"]["truth"] == {"lowest": 0.5, "highest": 0.5}
    assert r["vcfeval_totals"]["pathwalk"]["sd"] == {"truth": 2, "calls": 1}
    assert r["panel"]["deconstruct"] == {"records_with_an_uncompared_haplotype": 2, "uncompared_haplotypes_say": {"change": 1, "missing": 1}}
    assert r["panel"]["pathwalk"] == {"records_with_an_uncompared_haplotype": 1, "uncompared_haplotypes_say": {"reference": 1}}
    assert r["test2_pathwalk_vcf_against_the_spans"] == {"haplotypes": 2, "with_a_change_over_1000_bp_outside_the_span": 1, "largest_bp": 1800}


FAKE_RTG = """#!/usr/bin/env python3
import gzip, os, sys
g = lambda f: sys.argv[sys.argv.index(f) + 1]
iv = [tuple(map(int, l.split()[1:])) for l in open(g("-e"))]
rec = lambda f: {l.split("\\t")[1]: l for l in gzip.open(g(f), "rt") if l[0] != "#" and any(s < int(l.split("\\t")[1]) <= e for s, e in iv)}
b, c, o = rec("-b"), rec("-c"), g("-o")
os.makedirs(o)
for n, x in (("tp-baseline", b.keys() & c.keys()), ("fn", b.keys() - c.keys()), ("tp", b.keys() & c.keys()), ("fp", c.keys() - b.keys())):
    with gzip.open(f"{o}/{n}.vcf.gz", "wt") as fh:
        fh.writelines({**b, **c}[p] for p in sorted(x))
open(o + "/summary.txt", "w").write("None 1 1 1 1 1 1 1\\n")
"""


@pytest.mark.parametrize("saved_fn", [1, 2])
def test_rescore_repeats_the_original_first(tmp_path, saved_fn):
    pytest.importorskip("pysam")
    for d in ("t", "r"):
        (tmp_path / d).mkdir()
    (tmp_path / "cov.tsv").write_text("chr22\t1000\t9000\tS1\t1\nchr22\t3000\t9000\tS1\t2\n")
    (tmp_path / "ref.fa.fai").write_text("chr22\t10000\t7\t60\t61\n")
    rtg = tmp_path / "rtg"
    rtg.write_text(FAKE_RTG)
    rtg.chmod(0o755)
    (tmp_path / "t" / "segdups.bed").write_text("chr22\t0\t6000\n")
    for h in (1, 2):
        (tmp_path / "t" / f"r22_X_{h}.bed").write_text("chr22\t1000\t8000\n")
        vcf(tmp_path / "t" / f"r22_X_{h}.vcf", "X", [(2001, "1"), (5001, "1"), (7001, "1")])
    for p in ("deconstruct", "pathwalk"):
        vcf(tmp_path / "r" / f"calls_X_{p}.vcf", "X", [(2001, "1/1")] * (p == "deconstruct") + [(5001, "1/1"), (7001, "1/1")])
        sd = {"tp_base": 2, "fn": 0, "tp_call": 2, "fp": 0} if p == "deconstruct" else {"tp_base": 1, "fn": saved_fn, "tp_call": 1, "fp": 0}
        (tmp_path / "r" / f"vcfeval_X_{p}.json").write_text(json.dumps({"sd": sd, "other": {"tp_base": 1, "fn": 0, "tp_call": 1, "fp": 0}}))
    out = tmp_path / "o.json"
    done = subprocess.run([sys.executable, SCRIPT.replace("ends", "rescore"), tmp_path / "cov.tsv", out, "--truth", tmp_path / "t", "--results",
                           tmp_path / "r", "--ref", tmp_path / "ref.fa", "--sdf", "x", "--work", tmp_path / "w", "--rtg", rtg], capture_output=True, text=True)
    if saved_fn == 2:
        assert "does not repeat" in done.stderr and not out.exists()
        return
    assert done.returncode == 0, done.stderr
    r = json.loads(out.read_text())
    assert r["compared_in_every_haplotype"] == [[3000, 9000]] and r["people"] == 1
    assert r["original"]["sd"]["pathwalk"]["fn"] == 1 and r["restricted"]["sd"]["pathwalk"]["fn"] == 0
    assert r["original"]["sd"]["path_walk_minus_deconstruct_f1"]["median"] < 0 == r["restricted"]["sd"]["path_walk_minus_deconstruct_f1"]["median"]
