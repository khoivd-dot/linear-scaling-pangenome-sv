"""Frontier diagnosis step 1a summary: PanGenie peak parsing, the gate, and the fallback to the realistic run's numbers."""
import json
import os
import sys

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
import diagnose  # noqa: E402


def score(conc, recall=0.9):
    return {"all": {"other": {"recall": recall}, "sd": {"f1": 0.8}, "genotype": {"other": {"concordance": conc}}}}


def test_summary_gate_peak_and_realistic_fallback(tmp_path):
    res = tmp_path / "res"; res.mkdir()
    w = lambda name, obj: (res / name).write_text(json.dumps(obj))  # noqa: E731
    w("diag_P1.json", {"sample": "P1", "arms": ["A", "C", "CM"]})
    w("score_P1_CM_deconstruct.json", score(0.96))
    w("score_P1_A_deconstruct.json", score(0.97)); w("vcfeval_P1_A_deconstruct.json", {"sd": {"f1": 0.9}, "other": {"f1": 0.95}})
    w("score_P1_C_deconstruct.json", score(0.60))
    (res / "pangenie_P1_A_deconstruct.log").write_text("Count kmers in reads ...\nComputed kmer abundance peak: 27\n")
    w("vcfeval_P1_nygc.json", {"sd": {"f1": 0.7}, "other": {"f1": 0.96}, "total": {"f1": 0.9}})
    w("diag_HG002.json", {"sample": "HG002", "arms": ["A"]})
    w("score_HG002_A_deconstruct.json", score(0.94))
    real = tmp_path / "real.json"
    real.write_text(json.dumps({"samples": {"HG002": {"deconstruct": {"score": score(0.59), "vcfeval": {}}}}}))
    d = diagnose.summarize(str(res), str(tmp_path / "out.json"), str(real))["people"]
    assert d["P1"]["arms"]["A"]["recovers"] is True and d["P1"]["arms"]["C"]["recovers"] is False
    assert d["P1"]["arms"]["A"]["deconstruct"]["kmer_abundance_peak"] == 27
    assert d["P1"]["arms"]["C"]["deconstruct"]["kmer_abundance_peak"] is None
    assert d["P1"]["arms"]["CM"]["recovers"] is True
    assert d["P1"]["nygc_vs_truth"] == {"sd": 0.7, "other": 0.96, "total": 0.9}
    assert d["HG002"]["arms"]["A"]["recovers"] is False and d["HG002"]["nygc_vs_truth"] is None
    c = d["HG002"]["arms"]["C"]
    assert c["deconstruct"]["source"] == "frontier_realistic_combined.json" and c["recovers"] is False
