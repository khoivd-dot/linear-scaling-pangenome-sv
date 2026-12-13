import json
import os
import random
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "pipeline", "benchmark", "frontier"))
import e4_analyse as ea  # noqa: E402


def test_auc_pairs_ties_half():
    assert ea.auc_pairs({1: 1.0, 2: 0.0}, {1: True, 2: False}) == (1.0, 1)
    assert ea.auc_pairs({1: 0.5, 2: 0.5}, {1: True, 2: False}) == (0.5, 1)
    assert ea.auc_pairs({1: 0.0, 2: 1.0}, {1: True, 2: False}) == (0.0, 1)


def test_stratified_auc_ignores_between_locus_difference():
    # locus X: all high scores, all errors except one; locus Y: all low scores. Within each locus the score is
    # useless (constant), so the stratified AUC is 0.5 although a pooled AUC would look perfect.
    X = ({i: 1.0 for i in range(10)}, {i: i < 9 for i in range(10)})
    Y = ({i: 0.0 for i in range(10)}, {i: i < 1 for i in range(10)})
    auc, each = ea.strat_auc({"X": X, "Y": Y})
    assert auc == 0.5 and each == {"X": 0.5, "Y": 0.5}


def test_top_quartile_ties_go_to_non_error():
    lab = {i: {"e": e, "scorable": True} for i, e in enumerate([0.9, 0.5, 0.5, 0.5, 0.1, 0.1, 0.1, 0.1])}
    lab[99] = {"e": 1.0, "scorable": False}
    tq = ea.top_quartile(lab)
    assert 99 not in tq
    assert [i for i, v in tq.items() if v] == [0]   # k = 2, cut = 0.5: the tied 0.5s are non-error


def test_kappa_and_spearman():
    assert ea.kappa({1: True, 2: False}, {1: True, 2: False}) == 1.0
    assert ea.spearman([1, 2, 3, 4], [10, 20, 30, 40]) == 1.0
    assert ea.spearman([1, 2, 3, 4], [4, 3, 2, 1]) == -1.0


def test_auprc_perfect_and_random():
    assert ea.auprc({1: 2, 2: 1, 3: 0}, {1: True, 2: False, 3: False}) == 1.0
    assert ea.auprc({1: 0, 2: 0}, {1: True, 2: False}) == 0.5


def _world(signal, seed=0):
    """Two loci; labels = top quartile of a noisy function of a smooth A profile."""
    rng = random.Random(seed)
    starts, A, labs = {}, {}, {}
    for loc, n in (("r22", 290), ("r17", 120)):
        st = [i * 10_000 for i in range(n)]
        a = {s: max(0.0, min(1.0, 0.5 + 0.5 * __import__("math").sin(i / 7))) for i, s in enumerate(st)}
        e = {s: (a[s] if signal else 0) + rng.random() * (0.1 if signal else 1) for s in st}
        cut = sorted(e.values(), reverse=True)[n // 4]
        starts[loc], A[loc], labs[loc] = st, a, {s: e[s] > cut for s in st}
    return starts, A, labs


def test_evaluate_and_verdict_pass_with_signal():
    starts, A, labs = _world(True)
    res = ea.evaluate(A, labs, starts, 10_000, random.Random(1), other={k: {s: 0.0 for s in v} for k, v in A.items()})
    assert res["auc"] > 0.9 and res["shift_p"] < 0.05 and res["ci95_block500k"][0] > 0.5
    assert res["diff"] > 0 and res["diff_ci95_block500k"][0] > 0
    v = ea.verdict(True, res, res)
    assert v["verdict"] == "pass" and v["rule4"] == "consistent across settings"
    assert v["rule5"] == "adds beyond the SD annotation"


def test_verdict_kill_without_signal_and_qc_first():
    starts, A, labs = _world(False, seed=3)
    res = ea.evaluate(A, labs, starts, 10_000, random.Random(1))
    assert 0.3 < res["auc"] < 0.7
    assert ea.verdict(True, res, None)["verdict"] == "kill"
    assert ea.verdict(False, res, None)["verdict"].startswith("map QC failed")


def test_verdict_uninformative_before_kill():
    starts, A, labs = _world(False)
    labs["r17"] = {s: i < 5 for i, s in enumerate(starts["r17"])}   # 5 error windows at r17
    res = ea.evaluate(A, labs, starts, 10_000, random.Random(1), shift=False)
    v = ea.verdict(True, res, None)
    assert v["verdict"] == "uninformative" and v["loci"] == ["r17"]


def test_main_end_to_end(tmp_path):
    starts, A, labs = _world(True)
    chroms = {"r22": ("chr22", 18_600_000), "r17": ("chr17", 45_400_000)}
    mp = tmp_path / "m.full.w10000.tsv"
    with open(mp, "w") as fh:
        fh.write("chrom\tstart\tend\tn_cover\tn_excess\tA\tmapq_mean\n")
        for loc, (c, s0) in chroms.items():
            for s in starts[loc]:
                fh.write(f"{c}\t{s0 + s}\t{s0 + s + 10_000}\t100\t0\t{A[loc][s]:.4f}\t60\n")
        for i in range(100):   # unique sequence elsewhere on chr22 for the map QC
            fh.write(f"chr22\t{30_000_000 + i * 10_000}\t0\t100\t0\t0.0000\t60\n")
    ld = tmp_path / "labels"; ld.mkdir()
    for setting in ("p98k311", "p95k79"):
        for loc, (c, s0) in chroms.items():
            with open(ld / f"{setting}.deconstruct.{loc}.w10000.tsv", "w") as fh:
                fh.write("chrom\tstart\tn_haps\ttp_base\tfn\ttp_comp\tfp\n")
                for s in starts[loc]:
                    err = 60 if labs[loc][s] else int(10 * A[loc][s])
                    fh.write(f"{c}\t{s0 + s}\t40\t100\t{err}\t100\t0\n")
    sd = tmp_path / "sd.bed"; sd.write_text("chr22\t18600000\t21500000\nchr17\t45400000\t46600000\n")
    out = tmp_path / "o.json"
    ea.main([str(out), "--map", str(tmp_path / "m"), "--labels", str(ld), "--segdups", str(sd)])
    d = json.loads(out.read_text())
    assert d["map_qc"]["pass"] is True
    assert d["verdict"]["verdict"] == "pass"
    assert d["label_checks"]["windows_A_ge_0.9"]["r22"] > 0


def test_dup_blocks_bridge_small_gaps():
    st = [i * 10_000 for i in range(12)]
    sdf = {s: (1.0 if i in (0, 1, 3, 4, 9, 10) else 0.0) for i, s in enumerate(st)}
    assert ea.dup_blocks(st, sdf, 10_000) == [[0, 10_000, 30_000, 40_000], [90_000, 100_000]]


def test_moving_blocks_wrap_and_cover_n():
    st = [i * 10_000 for i in range(120)]
    b = ea.moving_blocks(st, 10_000, random.Random(2))
    assert len(b) == 3 and all(len(x) == 50 for x in b)
    assert all((x[1] - x[0]) % (120 * 10_000) == 10_000 or x[1] == 0 for x in b)


def test_rule4_not_run_when_setting_missing():
    starts, A, labs = _world(True)
    res = ea.evaluate(A, labs, starts, 10_000, random.Random(1))
    assert ea.verdict(True, res, None)["rule4"] == "not run"


def test_labels_truth_minimum_scales_with_window(tmp_path):
    p = tmp_path / "l.tsv"
    p.write_text("chrom\tstart\tn_haps\ttp_base\tfn\ttp_comp\tfp\nchr22\t0\t40\t20\t5\t20\t0\nchr22\t5000\t40\t30\t0\t30\t0\n")
    lab = ea.labels(str(p))   # 5 kb windows: minimum 25 truth records
    assert lab[0]["scorable"] is True and lab[5000]["scorable"] is True
