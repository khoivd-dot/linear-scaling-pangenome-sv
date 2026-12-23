"""arm_a_deletions.py on invented sequence: one graph site spans both genes, as vg deconstruct wrote it for the same graph."""
import json
import os
import random
import sys

import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
pytest.importorskip("mappy")
from gene_benchmark import arm_a_deletions, arms, locus_pilot  # noqa: E402


def test_a_site_over_the_limit_that_loses_a_gene(tmp_path):
    rnd = random.Random(5)
    seq = lambda n: "".join(rnd.choice("ACGT") for _ in range(n))  # noqa: E731
    a, pre, post, b, c = seq(15000), seq(3000), seq(2999), seq(20000), seq(15000)
    g1, g2 = pre + "A" + post, pre + "C" + post
    R = a + g1 + b + g2 + c
    H = {"p#1": R, "p#2": a + g1 + c, "q#1": a + g2 + c, "q#2": a + g2 + b + g2 + c}
    (tmp_path / "in.fa").write_text(f">GRCh38#0#chr5:1000-{1000 + len(R)}\n{R}\n" + "".join(f">{h}#c\n{s}\n" for h, s in H.items()))
    (tmp_path / "genes.tsv").write_text("G1\tchr5\t16000\t22000\t+\nG2\tchr5\t42000\t48000\t+\n")
    head = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tp\tq\n"
    x = a[-1]
    (tmp_path / "raw.vcf").write_text(head + f"GRCh38#0#chr5\t15000\t.\t{x + g1 + b + g2}\t{x + g1},{x + g2},{x + g2 + b + g2}\t60\t.\tLV=0\tGT\t0|1\t2|3\n")
    ex, out = tmp_path / "ex", tmp_path / "out"
    ex.mkdir()
    # what vcfbub -a 10000 leaves: a change inside the site, here also given to p#2, and one outside it
    inner, outer = 14999 + 25500, 500
    snp = lambda p, gt: f"chr5\t{1000 + p + 1}\t.\t{R[p]}\t{'A' if R[p] != 'A' else 'C'}\t60\t.\t.\tGT\t{gt}\n"  # noqa: E731
    (ex / "A.vcf").write_text(head + snp(outer, "0|1\t0|0") + snp(inner, "0|1\t.|1"))
    (tmp_path / "g.gfa").write_text("")
    (ex / "exports.json").write_text(json.dumps({"schema_version": "1", "source_sha256": arms.sha256(tmp_path / "in.fa"), "arms": {"A": {
        "vcf": "A.vcf", "vcf_sha256": arms.sha256(ex / "A.vcf"), "tools": arms.PRESETS["A"]["tools"], "covered": None,
        "covered_sha256": None, "graph_sha256": arms.sha256(tmp_path / "g.gfa")}}}))
    v = [str(tmp_path / "in.fa"), str(tmp_path / "raw.vcf"), str(ex), str(tmp_path / "genes.tsv"), str(out)]
    arm_a_deletions.main(v)
    r = json.loads((out / "deletions.json").read_text())
    assert r["raw_sites_that_span_a_gene"] == {"level 0, 2 genes inside, removed by the limit": 1}
    assert r["windows"] == {"assembly has 2, raw sites say: as_GRCh38": 2, "assembly has 1, raw sites say: deletes_a_gene": 4,
                            "assembly has 2, raw sites say: other_sequence_with_the_genes": 2}
    assert r["wrong_bases_of_A_by_what_the_raw_sites_say"]["deletes_a_gene"]["wrong_bases"] == 2
    new = arms.read_export(out / "A.vcf", "chr5", 1000, len(R))
    calls = {h: new[h[0], h[2]]["calls"] for h in H}
    spelled = {h: arm_a_deletions.compose(R, 0, len(R), v) for h, v in calls.items()}
    assert spelled["q#1"][::2] == (H["q#1"], []) and not new["q", "1"]["missing"]
    assert calls["p#2"][0][0] == outer and spelled["p#2"][0][outer + 1:] == H["p#2"][outer + 1:]   # A's word stays outside the site
    assert not calls["p#1"] and [x[0] for x in calls["q#2"]] == [inner]   # and for a haplotype that loses nothing
    assert r["records_they_were_split_into"] >= 2
    locus_pilot.unknown(v[0], str(out / "exports.json"), v[3], str(tmp_path / "u.json"))   # the readout's checks accept the folder
    assert json.loads((tmp_path / "u.json").read_text())["arms"]["A"]["unknown_share"] == pytest.approx(0.25, abs=1e-4)   # one window each, not both
    with pytest.raises(SystemExit):
        arm_a_deletions.main(v[:4] + [str(ex)])


def test_a_split_allele_is_the_allele():
    rnd = random.Random(8)
    seq = lambda n: "".join(rnd.choice("ACGT") for _ in range(n))  # noqa: E731
    flip = lambda s, i: s[:i] + ("A" if s[i] != "A" else "C") + s[i + 1:]  # noqa: E731
    g, b, c, d = seq(28000), seq(40000), seq(20000), seq(9000)
    g2 = flip(flip(g, 7000), 21000)
    ref = c + g + b + g2 + d
    for alt, most in ((c + g + d, 1), (c + g2 + d, 3), (c + flip(g, 9000)[:15000] + seq(300) + g[15000:] + d, 3),
                      (c + g + arm_a_deletions.revcomp(b) + g2 + d, 2), (seq(5000), 1)):
        got = arm_a_deletions.split(ref, alt)   # raises when the records do not give back the allele
        assert 1 <= len(got) <= most + 2
