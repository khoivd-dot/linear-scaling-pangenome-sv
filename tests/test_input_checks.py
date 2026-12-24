"""The checks in front of a real run must refuse empty or wrong input."""
import os
import subprocess
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from pipeline.export import preflight_input, validate_baseline_paths  # noqa: E402


@pytest.mark.parametrize("record,status", [
    ("", "NO_PATHS"),
    ("W\tHG1\t1\tchr21\t0\t{n}\t>1\n", "INVALID_FOR_1MB_BENCHMARK"),   # a whole contig stored as a walk
    ("P\tHG1#1#chr21\t1+\t*\n", "INVALID_FOR_1MB_BENCHMARK"),
])
def test_baseline_validation(tmp_path, record, status):
    n = 3_000_000
    gfa = tmp_path / "b.gfa"
    gfa.write_text("H\tVN:Z:1.1\nS\t1\t" + "A" * n + "\n" + record.format(n=n))
    assert validate_baseline_paths.analyze(str(gfa))["status"] == status


def test_preflight(tmp_path):
    fa = tmp_path / "x.fa"
    ref, hap = ">GRCh38#0#chr21\n" + "ACGT" * 250_000 + "\n", ">HG1#1#chr21\n" + "ACGT" * 250_000 + "\n"
    for text, status in (("", "FAIL"), (hap, "FAIL"), (ref + ref.replace("#0#", "#1#"), "FAIL"), (ref + hap, "PASS")):
        fa.write_text(text)
        assert preflight_input.analyze(str(fa))["status"] == status


def test_download_reports_a_failure(tmp_path):
    (tmp_path / "work/manifests").mkdir(parents=True)
    (tmp_path / "work/manifests/hprc_selected.csv").write_text("sample_id,haplotype,assembly_name,assembly\nHG1,1,a1,s3://x/a1.fa.gz\n")
    aws = tmp_path / "aws"
    aws.write_text("#!/bin/sh\nexit 1\n")
    aws.chmod(0o755)
    r = subprocess.run([sys.executable, os.path.join(ROOT, "scripts/download_hprc.py"), "--execute"], cwd=tmp_path,
                       env={**os.environ, "PATH": f"{tmp_path}:{os.environ['PATH']}"}, capture_output=True, text=True)
    assert r.returncode == 1 and "1 of 1 downloads failed" in r.stderr
