"""The DNAnexus and AWS scripts against a stand-in `dx` that makes no network call: a failed or old result must not pass."""
import os
import subprocess
import tarfile

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

DX_OK = r"""#!/bin/bash
echo "$*" >> "$DXLOG"
case "$1" in
  build) echo applet-1;; upload) echo file-1;; run) echo job-1;;
  describe) echo '{"state":"done","startedRunning":1000,"stoppedRunning":61000,"output":{"gfa":{"$dnanexus_link":"file-9"}}}';;
  download) while [ $# -gt 0 ]; do [ "$1" = -o ] && echo "NEW GRAPH" > "$2"; shift; done;;
esac
"""
DX_FAIL = '#!/bin/bash\necho "$*" >> "$DXLOG"\nexit 1\n'


@pytest.fixture
def repo(tmp_path):
    """A folder with the repository's scripts, one chunk and a stand-in dx."""
    for d in ("scripts", "pipeline", "config"):
        os.symlink(os.path.join(ROOT, d), tmp_path / d)
    subprocess.run(["cp", "-r", os.path.join(ROOT, "dnanexus"), tmp_path], check=True)
    for d in ("bin", "work/chunks", "work/downloads", "results/baseline"):
        (tmp_path / d).mkdir(parents=True)
    (tmp_path / "work/chunks/chunk_manifest.tsv").write_text(
        "chunk_id\tc\ts\te\ta\tb\tc\td\te\nchunk_0001\tchr21\t0\t10\t0\t10\t0\t0\t0\n")
    (tmp_path / "work/chunks/chunk_0001.fa").write_text(">a\nACGT\n")
    return tmp_path


def run(repo, dx, *cmd):
    (repo / "bin/dx").write_text(dx)
    (repo / "bin/dx").chmod(0o755)
    env = {k: v for k, v in os.environ.items() if k not in ("PGGB_APPLET_ID", "DX_PROJECT_ID")}
    env.update(PATH=f"{repo}/bin:{env['PATH']}", DXLOG=str(repo / "dx.log"), DX_PROJECT_CONTEXT_ID="project-x")
    return subprocess.run(["bash", *cmd], cwd=repo, env=env, capture_output=True, text=True)


def test_chunk_graph_is_downloaded_and_replaces_an_old_one(repo):
    old = repo / "work/chunks/chunk_0001.gfa"
    old.write_text("OLD GRAPH\n")
    r = run(repo, DX_OK, "dnanexus/run_parallel_chunks.sh")
    assert r.returncode == 0, r.stdout + r.stderr
    assert old.read_text() == "NEW GRAPH\n"
    assert "download file-9" in (repo / "dx.log").read_text()


def test_failed_chunk_download_does_not_pass_an_old_graph(repo):
    (repo / "work/chunks/chunk_0001.gfa").write_text("OLD GRAPH\n")
    r = run(repo, DX_OK.replace("download) ", "download) exit 1;; other) "), "dnanexus/run_parallel_chunks.sh")
    assert r.returncode == 1 and "Expected 1 GFAs, got 0" in r.stdout


def test_dry_run_calls_nothing(repo):
    r = run(repo, DX_OK, "dnanexus/run_parallel_chunks.sh", "--dry-run")
    assert r.returncode == 0, r.stdout + r.stderr
    assert not (repo / "dx.log").exists()


def test_baseline_step_stops_when_the_job_never_started(repo):
    (repo / "results/baseline/baseline.gfa").write_text("OLD\n")
    step = (repo / "dnanexus/run_pipeline.sh").read_text()
    step = step[step.index('echo "[5/9]'):step.index('echo "[6/9]')]
    (repo / "step5.sh").write_text("set -euo pipefail\nINPUT_FASTA=x.fa\n" + step)
    r = run(repo, DX_FAIL, "step5.sh")
    assert r.returncode == 1 and "FATAL" in r.stdout


def test_upload_reports_failures(repo):
    (repo / "work/downloads/A.fa.gz").write_text("x")
    r = run(repo, DX_FAIL, "dnanexus/upload_inputs.sh")
    assert r.returncode == 1 and "UPLOADED" not in r.stdout
    assert run(repo, DX_OK.replace("upload) ", "find) ;; upload) "), "dnanexus/upload_inputs.sh").returncode == 0


def test_cut_tarball_is_not_staged(tmp_path):
    src = tmp_path / "src"
    src.mkdir()
    for n in ("b1", "b2"):
        (src / f"{n}_all_seqs.fasta").write_bytes(b">s\n" + os.urandom(200_000).hex().encode() + b"\n")
    full, cut = tmp_path / "full.tar.gz", tmp_path / "cut.tar.gz"
    with tarfile.open(full, "w:gz") as t:
        t.add(src, arcname="chr21")
    cut.write_bytes(full.read_bytes()[:int(full.stat().st_size * 0.7)])
    script = os.path.join(ROOT, "aws/stage_from_tarball.sh")

    def stage(tar, names):
        (tmp_path / "names.txt").write_text("\n".join(names) + "\n")
        dest = tmp_path / f"dest_{tar.name}_{len(names)}"
        return dest, subprocess.run(["bash", script, tar.as_uri(), tmp_path / "names.txt", dest], capture_output=True, text=True)

    dest, r = stage(cut, ["b1", "b2"])
    assert r.returncode == 1 and not dest.exists()
    dest, r = stage(full, ["b1", "b2", "absent"])   # a block that is not in the archive is expected and only reported
    assert r.returncode == 0 and "Staged 2 of 3" in r.stdout, r.stdout + r.stderr
    assert len(list(dest.glob("*.fasta"))) == 2
