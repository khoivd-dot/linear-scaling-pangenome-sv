"""test2_ends.py on made-up files: which scored records lie where path-walk had not compared a haplotype."""
import json
import os
import subprocess
import sys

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
