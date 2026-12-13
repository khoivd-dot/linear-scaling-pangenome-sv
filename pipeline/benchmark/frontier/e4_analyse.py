#!/usr/bin/env python3
"""Frontier E4 tests and rules (docs/frontier/FRONTIER_E4.md sections 2.3-2.5), from the map and label files.

    e4_analyse.py OUT.json --map MAP_PREFIX --labels LABEL_DIR --segdups BED [--e2b E2B_DIR]

MAP_PREFIX.{full,small}.w{5000,10000,20000}.tsv come from `e4.py map`. LABEL_DIR holds
`<setting>.<caller>.<region>.w<size>.tsv` from `e4.py labels` (setting p98k311 / p95k79 / spot, caller
deconstruct / pathwalk) and `<setting>.revisits.<region>.tsv`. All randomness uses seed 1.
"""
import argparse
import collections
import csv
import json
import math
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "tier4"))
from e4 import bed_cover  # noqa: E402
from sets import REGIONS  # noqa: E402

LOCI = ("r22", "r17")
DRAWS = 2000
BLOCK_BP = 500_000
MIN_SHIFT_BP = 500_000
PASS_AUC = 0.70
MIN_CLASS = 15                     # rule 2: windows per class per locus
MIN_BLOCKS = {"r22": 3, "r17": 2}  # rule 2: fixed 500 kb blocks holding each class (of 6 at r22, 3 at r17)
SD_GAP_WINDOWS = 2                 # duplication blocks: runs of windows with segdup fraction >= 0.5, gaps <= 2 windows


# ---------------------------------------------------------------- inputs

def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_map(path):
    """{(chrom, start): A or None, mapq or None}."""
    out = {}
    for r in read_tsv(path):
        out[(r["chrom"], int(r["start"]))] = (None if r["A"] == "NA" else float(r["A"]),
                                              None if r["mapq_mean"] == "NA" else float(r["mapq_mean"]))
    return out


def locus_grid(region, win):
    chrom, s, e = REGIONS[region]
    return chrom, [w * win for w in range(s // win, (e - 1) // win + 1)]


def labels(path, n_min=20, truth_min=None):
    """{start: dict(n_haps, truth, e, scorable)} from an `e4.py labels` file (section 2.2)."""
    out = {}
    rows = read_tsv(path)
    if truth_min is None:   # 50 truth records per 10 kb, scaled with the window size
        win = int(rows[1]["start"]) - int(rows[0]["start"]) if len(rows) > 1 else 10_000
        truth_min = 50 * win // 10_000
    for r in rows:
        tpb, fn, fp, n = int(r["tp_base"]), int(r["fn"]), int(r["fp"]), int(r["n_haps"])
        den = tpb + fn + fp
        out[int(r["start"])] = {"n_haps": n, "truth": tpb + fn, "e": (fn + fp) / den if den else 0.0,
                                "scorable": n >= n_min and tpb + fn >= truth_min}
    return out


def top_quartile(lab):
    """Primary label: e(w) in the top quartile of scorable windows, ties at the cut go to non-error."""
    es = sorted((v["e"] for v in lab.values() if v["scorable"]), reverse=True)
    if not es:
        return {}
    k = len(es) // 4
    cut = es[k] if k < len(es) else -1
    return {w: v["e"] > cut for w, v in lab.items() if v["scorable"]}


def sd_fraction(bed, chrom, starts, win):
    cov = bed_cover(bed, chrom, win)
    return {s: cov.get(s // win, 0) / win for s in starts}


# ---------------------------------------------------------------- statistics

def auc_pairs(scores, labs):
    """(wins, pairs) for one locus: pairs of (error, non-error) windows, ties = 1/2."""
    pos = sorted(scores[w] for w in labs if labs[w])
    neg = sorted(scores[w] for w in labs if not labs[w])
    if not pos or not neg:
        return 0.0, 0
    wins, j, k = 0.0, 0, 0
    for p in pos:   # count negatives below p and equal to p
        while j < len(neg) and neg[j] < p:
            j += 1
        k = j
        while k < len(neg) and neg[k] == p:
            k += 1
        wins += j + 0.5 * (k - j)
    return wins, len(pos) * len(neg)


def strat_auc(per_locus):
    """per_locus: {locus: (scores, labs)} -> pooled-by-pairs AUC (None if no pairs) and per-locus AUCs."""
    W = P = 0
    each = {}
    for loc, (sc, lb) in per_locus.items():
        w, p = auc_pairs(sc, lb)
        each[loc] = round(w / p, 4) if p else None
        W += w
        P += p
    return (W / P if P else None), each


def restrict(scores, labs):
    keep = {w: l for w, l in labs.items() if scores.get(w) is not None}
    return {w: scores[w] for w in keep}, keep


def circular_shift(per_locus_grid, per_locus_labs, win, rng, draws=DRAWS):
    """Null AUCs: shift the score array along each locus by >= 500 kb (wrapping), labels fixed."""
    out = []
    for _ in range(draws):
        pl = {}
        for loc, (starts, scores) in per_locus_grid.items():
            n = len(starts)
            lo = MIN_SHIFT_BP // win
            off = rng.randint(lo, max(lo, n - lo))
            shifted = {starts[i]: scores.get(starts[(i - off) % n]) for i in range(n)}
            pl[loc] = restrict(shifted, per_locus_labs[loc])
        a, _ = strat_auc(pl)
        if a is not None:
            out.append(a)
    return out


def blocks(starts, win):
    """Fixed 500 kb grid blocks of a locus (rule 2 counts)."""
    per = max(1, BLOCK_BP // win)
    return [starts[i:i + per] for i in range(0, len(starts), per)]


def moving_blocks(starts, win, rng):
    """One circular moving-block resample of a locus: ceil(n / per) blocks of `per` consecutive windows, each
    starting at a uniform random window and wrapping at the locus end."""
    per = max(1, BLOCK_BP // win)
    n = len(starts)
    return [[starts[(s0 + j) % n] for j in range(per)] for s0 in (rng.randrange(n) for _ in range(-(-n // per)))]


def block_bootstrap(per_locus, starts_of, win, rng, draws=DRAWS, other=None):
    """Percentile 95 % interval of the stratified AUC (or of AUC(score) - AUC(other) when other is given), circular
    moving-block bootstrap within each locus."""
    vals = []
    for _ in range(draws):
        pl, po = {}, {}
        for loc, (sc, lb) in per_locus.items():
            s2, l2, o2 = {}, {}, {}
            for bi, b in enumerate(moving_blocks(starts_of[loc], win, rng)):
                for w in b:
                    if w in lb:   # resampled windows get a draw-unique key so repeated blocks count twice
                        s2[(bi, w)], l2[(bi, w)] = sc[w], lb[w]
                        if other is not None:
                            o2[(bi, w)] = other[loc][w]
            pl[loc] = (s2, l2)
            po[loc] = (o2, l2)
        a, _ = strat_auc(pl)
        if other is not None:
            b, _ = strat_auc(po)
            if a is not None and b is not None:
                vals.append(a - b)
        elif a is not None:
            vals.append(a)
    if not vals:
        return None
    vals.sort()
    return [round(vals[int(0.025 * (len(vals) - 1))], 4), round(vals[int(0.975 * (len(vals) - 1))], 4)]


def auprc(scores, labs):
    items = sorted(((scores[w], labs[w]) for w in labs), key=lambda x: -x[0])
    P = sum(l for _, l in items)
    if not P:
        return None
    tp = fp = 0
    ap, prev_r = 0.0, 0.0
    i = 0
    while i < len(items):   # tied scores enter together
        j = i
        while j < len(items) and items[j][0] == items[i][0]:
            tp += items[j][1]
            fp += not items[j][1]
            j += 1
        r = tp / P
        ap += (r - prev_r) * tp / (tp + fp)
        prev_r, i = r, j
    return round(ap, 4)


def ranks(xs):
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    r = [0.0] * len(xs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2
        i = j + 1
    return r


def spearman(xs, ys):
    if len(xs) < 3:
        return None
    rx, ry = ranks(xs), ranks(ys)
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return round(num / den, 4) if den else None


def kappa(a, b):
    ks = [w for w in a if w in b]
    if not ks:
        return None
    po = sum(a[w] == b[w] for w in ks) / len(ks)
    pa, pb = sum(a[w] for w in ks) / len(ks), sum(b[w] for w in ks) / len(ks)
    pe = pa * pb + (1 - pa) * (1 - pb)
    return round((po - pe) / (1 - pe), 4) if pe < 1 else None


# ---------------------------------------------------------------- the run

def evaluate(scores_of, labs_of, starts_of, win, rng, other=None, shift=True):
    """Stratified AUC, per-locus AUCs, interval, shift p and class counts for one score/label pair."""
    pl = {loc: restrict(scores_of[loc], labs_of[loc]) for loc in labs_of}
    auc, each = strat_auc(pl)
    res = {"auc": None if auc is None else round(auc, 4), "per_locus": each,
           "n": {loc: {"error": sum(l.values()), "non_error": len(l) - sum(l.values())} for loc, (_, l) in pl.items()},
           "auprc": {loc: auprc(*pl[loc]) for loc in pl}}
    res["blocks"] = {}
    for loc, (_, lb) in pl.items():
        bl = blocks(starts_of[loc], win)
        res["blocks"][loc] = {"error": sum(any(lb.get(w) for w in b) for b in bl),
                              "non_error": sum(any(lb.get(w) is False for w in b) for b in bl)}
    if auc is None:
        return res
    res["ci95_block500k"] = block_bootstrap(pl, starts_of, win, rng)
    if shift:
        null = circular_shift({loc: (starts_of[loc], scores_of[loc]) for loc in labs_of}, labs_of, win, rng)
        res["shift_p"] = round((1 + sum(x >= auc for x in null)) / (1 + len(null)), 4) if null else None
    if other is not None:
        po = {loc: restrict(other[loc], labs_of[loc]) for loc in labs_of}
        common = {loc: ({w: pl[loc][0][w] for w in pl[loc][1] if w in po[loc][1]},
                        {w: pl[loc][1][w] for w in pl[loc][1] if w in po[loc][1]}) for loc in pl}
        oth = {loc: {w: other[loc][w] for w in common[loc][1]} for loc in common}
        b, _ = strat_auc({loc: (oth[loc], common[loc][1]) for loc in common})
        a2, _ = strat_auc(common)
        res["other_auc"] = None if b is None else round(b, 4)
        res["diff"] = None if b is None else round(a2 - b, 4)
        res["diff_ci95_block500k"] = block_bootstrap(common, starts_of, win, rng, other=oth)
    return res


def dup_blocks(starts, sdf, win, gap=SD_GAP_WINDOWS):
    """Duplication blocks (section 2.3): maximal runs of windows with segdup fraction >= 0.5, bridging gaps of at
    most `gap` windows; each block is the list of its SD windows."""
    out, last = [], None
    for i, s in enumerate(starts):
        if sdf.get(s, 0) >= 0.5:
            if out and i - last <= gap + 1:
                out[-1].append(s)
            else:
                out.append([s])
            last = i
    return out


def verdict(qc_ok, prim, cons):
    """Rules 1-5 of section 2.5, in order."""
    if not qc_ok:
        return {"rule": 1, "verdict": "map QC failed: not scored"}
    small = [loc for loc, c in prim["n"].items() if min(c.values()) < MIN_CLASS] + \
            [loc for loc, c in prim["blocks"].items() if min(c.values()) < MIN_BLOCKS.get(loc, 3)]
    if small or prim["auc"] is None:
        return {"rule": 2, "verdict": "uninformative", "loci": sorted(set(small))}
    a = prim["auc"]
    if a < PASS_AUC:
        return {"rule": 3, "verdict": "kill"}
    ok = (prim["ci95_block500k"] and prim["ci95_block500k"][0] > 0.5 and prim.get("shift_p", 1) < 0.05
          and all(v is not None and v > 0.5 for v in prim["per_locus"].values()))
    if not ok:
        return {"rule": 3, "verdict": "inconclusive"}
    out = {"rule": 3, "verdict": "pass",
           "rule4": "not run" if not cons or cons["auc"] is None else
           "consistent across settings" if cons["auc"] >= PASS_AUC else "setting-dependent"}
    ci = prim.get("diff_ci95_block500k")
    out["rule5"] = ("adds beyond the SD annotation" if ci and ci[0] > 0 else
                    "worse than the SD annotation" if ci and ci[1] < 0 else "does not separate from the SD annotation")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out_json")
    ap.add_argument("--map", required=True)
    ap.add_argument("--labels", required=True)
    ap.add_argument("--segdups", required=True)
    ap.add_argument("--e2b")
    a = ap.parse_args(argv)
    W = 10_000
    out = {"draws": DRAWS, "seed": 1}

    def fmap(panel, win):
        p = f"{a.map}.{panel}.w{win}.tsv"
        return load_map(p) if os.path.exists(p) else None

    full = fmap("full", W)
    starts_of, A, MQ, SDF = {}, {}, {}, {}
    for loc in LOCI:
        chrom, st = locus_grid(loc, W)
        starts_of[loc] = st
        A[loc] = {s: full.get((chrom, s), (None, None))[0] for s in st}
        MQ[loc] = {s: (None if full.get((chrom, s), (None, None))[1] is None else -full[(chrom, s)][1]) for s in st}
        SDF[loc] = sd_fraction(a.segdups, chrom, st, W)

    # map QC (section 2.1): windows with segdup fraction 0 on whole chr17 and chr22
    qc_n = qc_low = sd_n = sd_hi = 0
    for chrom in ("chr17", "chr22"):
        sdf = sd_fraction(a.segdups, chrom, [s for (c, s) in full if c == chrom], W)
        for (c, s), (av, _) in full.items():
            if c != chrom or av is None:
                continue
            if sdf[s] == 0:
                qc_n += 1
                qc_low += av <= 0.05
            elif sdf[s] >= 0.5:
                sd_n += 1
                sd_hi += av > 0.05
    out["map_qc"] = {"windows_sd0": qc_n, "share_A_le_0.05": round(qc_low / qc_n, 4) if qc_n else None,
                     "windows_sd_ge_half": sd_n, "share_A_gt_0.05": round(sd_hi / sd_n, 4) if sd_n else None}
    qc_ok = bool(qc_n) and qc_low / qc_n >= 0.95 and bool(sd_n) and sd_hi / sd_n >= 0.05
    out["map_qc"]["pass"] = qc_ok

    def lab(setting, caller, loc, win=W):
        p = os.path.join(a.labels, f"{setting}.{caller}.{loc}.w{win}.tsv")
        return labels(p) if os.path.exists(p) else None

    raw = {loc: lab("p98k311", "deconstruct", loc) for loc in LOCI}
    prim_labs = {loc: top_quartile(raw[loc]) for loc in LOCI}
    rng = random.Random(1)
    prim = evaluate(A, prim_labs, starts_of, W, rng, other=SDF)
    out["primary"] = prim
    cons_raw = {loc: lab("p95k79", "deconstruct", loc) for loc in LOCI}
    cons = evaluate(A, {loc: top_quartile(cons_raw[loc]) for loc in LOCI}, starts_of, W, random.Random(1)) \
        if all(cons_raw.values()) else None
    out["across_settings_p95k79"] = cons
    out["verdict"] = verdict(qc_ok, prim, cons)

    # secondary analyses (rule 6: reported, never the claim)
    sec = out["secondary"] = {}
    sec["secondary_label_e_ge_0.15"] = evaluate(
        A, {loc: {w: v["e"] >= 0.15 for w, v in raw[loc].items() if v["scorable"]} for loc in LOCI},
        starts_of, W, random.Random(1), shift=False)
    sd_labs = {loc: {w: l for w, l in prim_labs[loc].items() if SDF[loc][w] >= 0.5} for loc in LOCI}
    r = evaluate(A, sd_labs, starts_of, W, random.Random(1), shift=False)
    dblocks = {loc: dup_blocks(starts_of[loc], SDF[loc], W) for loc in LOCI}
    both = [(loc, b[0], b[-1] + W) for loc in LOCI for b in dblocks[loc]
            if any(sd_labs[loc].get(w) is True and A[loc].get(w) is not None for w in b)
            and any(sd_labs[loc].get(w) is False and A[loc].get(w) is not None for w in b)]
    r["duplication_blocks"] = {loc: [[b[0], b[-1] + W] for b in v] for loc, v in dblocks.items()}
    r["blocks_with_both_classes"] = both
    r["reportable"] = len(both) >= 3
    sec["inside_sd"] = r
    pw = {loc: lab("p98k311", "pathwalk", loc) for loc in LOCI}
    if all(pw.values()):
        sec["pathwalk_label"] = evaluate(A, {loc: top_quartile(pw[loc]) for loc in LOCI}, starts_of, W,
                                         random.Random(1), shift=False)
    sm = fmap("small", W)
    if sm:
        As = {loc: {s: sm.get((REGIONS[loc][0], s), (None, None))[0] for s in starts_of[loc]} for loc in LOCI}
        sec["small_panel"] = evaluate(As, prim_labs, starts_of, W, random.Random(1), shift=False)
    sec["baseline_segdup_fraction"] = evaluate(SDF, prim_labs, starts_of, W, random.Random(1), shift=False)
    sec["baseline_neg_mapq"] = evaluate(MQ, prim_labs, starts_of, W, random.Random(1), shift=False)
    sec["confound_truth_density"] = evaluate({loc: {w: v["truth"] for w, v in raw[loc].items()} for loc in LOCI},
                                             prim_labs, starts_of, W, random.Random(1), shift=False)
    rv = {}
    for loc in LOCI:
        p = os.path.join(a.labels, f"p98k311.revisits.{loc}.tsv")
        if os.path.exists(p):
            rv[loc] = {int(x["start"]): float(x["revisit_share"]) for x in read_tsv(p)}
    if len(rv) == len(LOCI):
        sec["baseline_graph_revisits"] = evaluate(rv, prim_labs, starts_of, W, random.Random(1), shift=False)
    for fill in (1.0, 0.0):
        Af = {loc: {w: (fill if v is None else v) for w, v in A[loc].items()} for loc in LOCI}
        sec[f"unscored_A_{fill:g}"] = evaluate(Af, prim_labs, starts_of, W, random.Random(1), shift=False)
    for win in (5_000, 20_000):
        mp = fmap("full", win)
        lw = {loc: lab("p98k311", "deconstruct", loc, win) for loc in LOCI}
        if mp and all(lw.values()):
            st = {loc: locus_grid(loc, win)[1] for loc in LOCI}
            Aw = {loc: {s: mp.get((REGIONS[loc][0], s), (None, None))[0] for s in st[loc]} for loc in LOCI}
            sec[f"window_{win}"] = evaluate(Aw, {loc: top_quartile(lw[loc]) for loc in LOCI}, st, win,
                                            random.Random(1), shift=False)
    out["primary_block100k_ci95"] = None
    if prim["auc"] is not None:
        global BLOCK_BP
        keep, BLOCK_BP = BLOCK_BP, 100_000
        pl = {loc: restrict(A[loc], prim_labs[loc]) for loc in LOCI}
        out["primary_block100k_ci95"] = block_bootstrap(pl, starts_of, W, random.Random(1))
        BLOCK_BP = keep
    spot = lab("spot", "deconstruct", "r17")
    rep = cons_raw.get("r17")
    if spot and rep:
        sec["label_noise_kappa_r17_p95k79"] = kappa(top_quartile(spot), top_quartile(rep))

    # checks on the labels (section 2.4)
    chk = out["label_checks"] = {}
    xs, ys, uns, scor = [], [], {}, {}
    for loc in LOCI:
        for w, v in raw[loc].items():
            if A[loc].get(w) is not None:
                xs.append(A[loc][w]); ys.append(v["n_haps"] / 40)
                (scor if v["scorable"] else uns)[(loc, w)] = A[loc][w]
    chk["spearman_A_callable_share"] = spearman(xs, ys)
    sc = {**{k: v for k, v in uns.items()}, **{k: v for k, v in scor.items()}}
    lb = {**{k: True for k in uns}, **{k: False for k in scor}}
    w_, p_ = auc_pairs(sc, lb)
    chk["auc_A_unscorable_vs_scorable"] = round(w_ / p_, 4) if p_ else None
    hi = [k for k in sc if sc[k] >= 0.2]
    chk["share_unscorable_among_A_ge_0.2"] = round(sum(k in uns for k in hi) / len(hi), 4) if hi else None
    chk["restricted_to_single_copy_windows"] = bool(hi) and sum(k in uns for k in hi) / len(hi) > 0.25
    hi9 = {loc: [w for w in prim_labs[loc] if (A[loc].get(w) or 0) >= 0.9] for loc in LOCI}
    chk["windows_A_ge_0.9"] = {loc: len(v) for loc, v in hi9.items()}
    chk["primary_without_A_ge_0.9"] = evaluate(
        A, {loc: {w: l for w, l in prim_labs[loc].items() if w not in hi9[loc]} for loc in LOCI},
        starts_of, W, random.Random(1), shift=False)

    if a.e2b:
        e = out["e2b"] = {}
        for loc in LOCI:
            p = os.path.join(a.e2b, f"{loc}.consistency.tsv")
            if not os.path.exists(p):
                continue
            rows = {int(x["start"]): float(x["share_bp_L2"]) for x in read_tsv(p)}
            pairs = [(rows[w], A[loc][w]) for w in rows if A[loc].get(w) is not None]
            sd_in = [v for w, v in rows.items() if SDF[loc].get(w, 0) >= 0.5]
            sd_out = [v for w, v in rows.items() if SDF[loc].get(w, 0) < 0.5]
            e[loc] = {"windows": len(rows), "mean_share_L2_in_sd": round(sum(sd_in) / len(sd_in), 4) if sd_in else None,
                      "mean_share_L2_outside_sd": round(sum(sd_out) / len(sd_out), 4) if sd_out else None,
                      "spearman_with_A": spearman([x for x, _ in pairs], [y for _, y in pairs])}
    json.dump(out, open(a.out_json, "w"), indent=1)
    print(json.dumps({"map_qc": out["map_qc"], "primary_auc": prim["auc"], "verdict": out["verdict"]}))


if __name__ == "__main__":
    main()
