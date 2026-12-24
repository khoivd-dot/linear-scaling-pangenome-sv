"""Rules for .github/workflows/experiment.yml. GitHub runs a `run:` block with `bash -e`, without pipefail."""
import os
import re
import subprocess
import sys

import pytest
import yaml

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
JOBS = yaml.safe_load(open(os.path.join(ROOT, ".github/workflows/experiment.yml")))["jobs"]
RUNS = [(job, i, s["run"]) for job, v in JOBS.items() for i, s in enumerate(v["steps"]) if "run" in s]


def test_a_job_that_uses_a_script_checks_the_repository_out_first():
    for job, v in JOBS.items():
        have = False
        for s in v["steps"]:
            have = have or "actions/checkout" in str(s.get("uses"))
            assert have or not re.search(r"\b(pipeline|scripts)/[\w./-]+\.(py|sh)\b", s.get("run", "")), job


def test_a_download_that_breaks_off_fails_its_step():
    """`curl URL | reader` and `samtools view REMOTE | reader` pass on a cut transfer unless pipefail is set."""
    for job, i, run in RUNS:
        code = re.sub(r"\\\n\s*", " ", re.sub(r"(?m)#.*$", "", run))
        for line in code.splitlines():
            if re.search(r"(curl [^|;&]*https?://|samtools view [^|;&]*-T )[^|;&]*\|[^|]", line) and not re.search(r"tar -|json\.load", line):   # these fail themselves
                assert "pipefail" in run, f"{job} step {i}: {line.strip()[:100]}"


def test_a_result_that_was_not_pushed_fails_the_job():
    loops = [(job, run) for job, _, run in RUNS if "git push" in run]
    assert loops
    for job, run in loops:
        assert "HEAD:$BR && exit 0" in run and run.rstrip().endswith("exit 1"), job


def test_the_commit_loop_ends_with_the_right_exit_code(tmp_path):
    run = next(r for _, _, r in RUNS if "git push" in r and "for i in" in r)
    loop = re.sub(r"sleep .*", "true", run[run.index("for i in"):])
    for push, code in (("true", 0), ("false", 1)):
        fake = f'git() {{ case "$1" in push) {push};; *) true;; esac; }}; cp() {{ true; }}; OUT=x; E3OUT=; E3PL=; BR=b\n'
        assert subprocess.run(["bash", "-e", "-c", fake + loop], cwd=tmp_path, capture_output=True).returncode == code


@pytest.mark.parametrize("graph", [False, True])
def test_summary_without_graphs_is_not_written(tmp_path, graph):
    d = tmp_path / "res" / "r22.mono"
    d.mkdir(parents=True)
    if graph:
        (d / "graph.json").write_text('{"chunks": 1, "missing": [], "cost": {"cpu_s": 1, "max_wall_s": 1, "max_peak_rss_mb": 1}, "chunk": {}}')
    out = tmp_path / "out.json"
    r = subprocess.run([sys.executable, os.path.join(ROOT, "pipeline/benchmark/tier4/summarize.py"), tmp_path / "res", out,
                        "--set", "e3", "--n", "40"], capture_output=True, text=True)
    assert (r.returncode == 0) == graph == out.exists(), r.stderr
