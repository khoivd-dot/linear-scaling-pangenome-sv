"""The local recipe (make prepare, chunks, merge) end to end, on an invented 60 kb chr21 with a stand-in for the PGGB image."""
import os
import random
import shutil
import subprocess
import sys

import pytest
import yaml

REPO = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, REPO)
from pipeline.merge.gfa import GfaGraph  # noqa: E402

pytestmark = pytest.mark.skipif(not (shutil.which("minimap2") and shutil.which("samtools")), reason="needs minimap2 and samtools")

# one node per input sequence; a file name in STUB_FAIL makes that build fail
DOCKER = r'''#!/usr/bin/env python3
import os, re, sys
a = sys.argv
mounts = {m.rsplit(":", 1)[1]: m.rsplit(":", 1)[0] for i, m in enumerate(a) if a[i - 1] == "-v"}
fa = os.path.join(mounts["/data/input"], re.search(r"-i /data/input/(\S+)", a[-1])[1])
if os.environ.get("STUB_FAIL") == os.path.basename(fa):
    sys.exit(137)
seqs = [x.split("\n", 1) for x in open(fa).read().split(">")[1:]]
with open(os.path.join(mounts["/data/output"], os.path.basename(fa) + ".x.smooth.final.gfa"), "w") as f:
    for i, (n, s) in enumerate(seqs, 1):
        f.write(f"S\t{i}\t{s.replace(chr(10), '')}\nP\t{n}\t{i}+\t*\n")
'''


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


@pytest.fixture
def place(tmp_path, monkeypatch):
    """A clean checkout with a reference and two haplotypes: H1 on the plus strand of its contig, H2 on the minus strand."""
    for d in ("pipeline", "scripts", "config"):
        shutil.copytree(os.path.join(REPO, d), tmp_path / d, ignore=shutil.ignore_patterns("__pycache__"))
    monkeypatch.chdir(tmp_path)
    (tmp_path / "bin").mkdir()
    (tmp_path / "bin/docker").write_text(DOCKER)
    (tmp_path / "bin/docker").chmod(0o755)
    monkeypatch.setenv("PATH", f"{tmp_path / 'bin'}:{os.environ['PATH']}")
    monkeypatch.delenv("PYTHONPATH", raising=False)
    settings(chunk_size_bp=36_000, overlap_bp=6_000)
    rnd = random.Random(1)
    bases = lambda n: "".join(rnd.choice("ACGT") for _ in range(n))  # noqa: E731
    ref = bases(60_000)
    changed = lambda: "".join(rnd.choice("ACGT") if rnd.random() < 0.002 else x for x in ref)  # noqa: E731
    h1, h2 = changed(), changed()
    for d in ("reference", "downloads", "manifests"):
        os.makedirs(f"work/{d}")
    for path, name, seq in (("reference/GRCh38_chr21", "GRCh38#0#chr21", ref),
                            ("downloads/H1a", "H1#1#ctgA", bases(3000) + h1 + bases(3000)),
                            ("downloads/H2a", "H2#1#ctgB", bases(3000) + revcomp(h2) + bases(3000))):
        (tmp_path / f"work/{path}.fa").write_text(f">{name}\n{seq}\n")
    (tmp_path / "work/manifests/hprc_selected.csv").write_text(
        "sample_id,haplotype,haplotype_label,assembly_name,assembly\nH1,1,paternal,H1a,x\nH2,1,paternal,H2a,x\n")
    return {"GRCh38#0#chr21": ref, "H1#1#chr21": h1, "H2#1#chr21": h2}


def settings(**parallel):
    with open("config/pipeline.yaml") as f:
        cfg = yaml.safe_load(f)
    cfg["target"].update(start=0, end=60_000)
    cfg["parallel"].update(parallel)
    with open("config/pipeline.yaml", "w") as f:
        yaml.safe_dump(cfg, f)


def run(script, *args, ok=True):
    r = subprocess.run([sys.executable, script, *args], capture_output=True, text=True)
    assert (r.returncode == 0) == ok, r.stdout + r.stderr
    return r.stdout + r.stderr


def chunks(ok=True):
    run("pipeline/parallel/make_chunks.py")
    return run("pipeline/parallel/build_all_chunks.py", "--execute", ok=ok)


def merged():
    run("pipeline/merge/merge_graphs.py")
    g = GfaGraph.parse_file("results/merge/merged.gfa")
    return {p: g.get_path_sequence(p) for p in g.paths}


def test_every_haplotype_comes_back_whole_also_after_a_rerun(place):
    run("pipeline/prepare/map_chromosome.py")   # on a clean tree
    run("pipeline/prepare/prepare_sequences.py")
    chunks()
    assert merged() == place

    # one chunk is lost and built again: the other's mapping rows stay
    os.remove("work/chunks/chunk_0002.fa")
    assert "CACHED chunk_0001" in chunks()
    assert merged() == place

    # another chunk size: graphs of the old chunks are not taken for the new ones
    settings(chunk_size_bp=24_000)
    chunks()
    assert merged() == place
    assert os.path.exists("work/chunks/chunk_0001.gfa.old")


def test_a_failed_chunk_stops_the_build_and_the_merge(place, monkeypatch):
    run("pipeline/prepare/map_chromosome.py")
    monkeypatch.setenv("STUB_FAIL", "chunk_0002.fa")
    assert "no graph for chunk_0002" in chunks(ok=False)
    assert "no graph for chunk_0002" in run("pipeline/merge/merge_graphs.py", ok=False)


def test_another_chromosome_is_refused(place):
    with open("config/pipeline.yaml") as f:
        text = f.read()
    with open("config/pipeline.yaml", "w") as f:
        f.write(text.replace("chromosome: chr21", "chromosome: chr22"))
    assert "chr22" in run("pipeline/prepare/map_chromosome.py", ok=False)
    os.makedirs("results/preparation")
    with open("results/preparation/sequence_mapping.tsv", "w") as f:
        f.write("sample\tassembly_name\nH1\tH1a\n")
    run("pipeline/parallel/make_chunks.py")
    assert "chr22" in run("pipeline/parallel/build_all_chunks.py", ok=False)


def test_pggb_can_run_twice_into_one_folder(place):
    for _ in range(2):
        run("scripts/run_pggb.py", "work/reference/GRCh38_chr21.fa", "out")
        assert GfaGraph.parse_file("out/final.gfa").get_path_sequence("GRCh38#0#chr21") == place["GRCh38#0#chr21"]
