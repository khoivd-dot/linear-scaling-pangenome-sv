#!/usr/bin/env python3
"""Evidence ledger for frontier E3, E4/E2b and E6. Run from the repo root: python3 docs/paper/ledger/frontier.py

Stdlib only. Loads the committed result files, recomputes each headline number, prints (1) a markdown table of N-ids,
(2) a recheck table (recomputed against the JSON's stored fields and against the write-up's literals), (3) SHA-256 of
every file read. Logic follows pipeline/benchmark/frontier/e3_analyse.py (people bootstrap, seed 42, 10,000 draws),
e3c_compare.py, e4_analyse.py (verdict) and e6.py. E4 per-window data are not committed, so E4 AUCs are read from
the JSON; what can be recomputed (pooling, difference, rule 1-5 verdict, dry-run window counts) is recomputed.
"""
import hashlib, json, math, os, random, statistics as st

R = "docs/results/"
FR, T4 = R + "frontier_runs/", R + "tier4_runs/"
WRITEUPS = ["docs/frontier/FRONTIER_E3.md", "docs/frontier/FRONTIER_E4.md", "docs/frontier/FRONTIER_E6.md"]
LABELS = "pipeline/benchmark/tier4/haps_e3_labels.tsv"
HASHES, rows, checks = {}, [], []


def load(p):
    b = open(p, "rb").read()
    HASHES[p] = hashlib.sha256(b).hexdigest()
    return json.loads(b)


def N(val, dec, unit, what, src):
    """One ledger row; val is computed by the caller. dec = decimals the write-up uses (None = integer/str as is)."""
    v = val if dec is None else f"{val:.{dec}f}"
    rows.append((f"N-F{len(rows) + 1:03d}", v, unit, what, src))
    return val


def chk(name, recomputed, stored, tol=0.0006):
    """Recomputed value against a stored JSON field (or write-up literal); tol allows the JSON's own rounding."""
    ok = recomputed == stored if not isinstance(recomputed, float) else abs(recomputed - stored) <= tol
    checks.append((name, recomputed, stored, "ok" if ok else "MISMATCH"))


def claim(name, got, literal):
    """Recomputed value (formatted as the write-up formats it) against the literal printed in the write-up."""
    checks.append((name, got, literal, "ok" if got == literal else "MISMATCH (write-up differs)"))


def med(x):
    return st.median(list(x))


def f1(c):
    p = c["tp_comp"] / (c["tp_comp"] + c["fp"]) if c["tp_comp"] + c["fp"] else 0.0
    r = c["tp_base"] / (c["tp_base"] + c["fn"]) if c["tp_base"] + c["fn"] else 0.0
    return round(2 * p * r / (p + r), 4) if p + r else 0.0


def hap_sd(summary, graph, key):
    """Per-haplotype in-SD F1 (haplotypes with no in-SD truth left out), from the summary's per_hap block."""
    t = (summary["graphs"].get(graph) or {}).get(key)
    return {h: v["all"]["f1_sd"] for h, v in t["per_hap"].items() if v["all"].get("n_sd")} if t else {}


def hap_field(summary, graph, key, field):
    t = (summary["graphs"].get(graph) or {}).get(key)
    return {h: v["all"][field] for h, v in t["per_hap"].items() if field != "f1_sd" or v["all"].get("n_sd")} if t else {}


def raw_sd(raw):
    """Per-haplotype in-SD F1 from a raw tier4-e3c truth file (haps[h]['all']['sd'] counts), as summarize.truth does."""
    return {h: f1(v["all"]["sd"]) for h, v in raw["haps"].items() if v["all"]["sd"]["tp_base"] + v["all"]["sd"]["fn"]}


def diff(a, b):
    return {h: round(a[h] - b[h], 4) for h in a if h in b}


def boot(d, stat, n=10000, seed=42):
    people = {}
    for h, v in d.items():
        people.setdefault(h.split("#")[0], []).append(v)
    keys, rng, out = sorted(people), random.Random(seed), []
    for _ in range(n):
        out.append(stat([x for k in (rng.choice(keys) for _ in keys) for x in people[k]]))
    out.sort()
    return [round(out[int(0.025 * n)], 4), round(out[int(0.975 * n) - 1], 4)]


def mean(v):
    v = list(v)
    return sum(v) / len(v)


def fmt_ci(ci, d=4):
    return f"[{ci[0]:+.{d}f}, {ci[1]:+.{d}f}]"


# ------------------------------------------------------------------ E3
P95, P98, SPOT = (load(T4 + f"tier4_e3_n40_{s}.json") for s in ("p95k79_rep1", "p98k311_rep1", "p95k79_repspot1"))
A95, A98 = load(FR + "frontier_e3_p95k79_rep1.json"), load(FR + "frontier_e3_p98k311_rep1.json")
ASPOT, GNG, PLANT = (load(FR + f) for f in ("frontier_e3_p95k79_repspot1.json", "frontier_e3_gonogo_rep1.json", "frontier_e3_plant_rep1.json"))
lab = {}
for ln in open(LABELS).read().splitlines()[1:]:
    c = ln.split("\t"); lab[c[0]] = c[-1]
HASHES[LABELS] = hashlib.sha256(open(LABELS, "rb").read()).hexdigest()
J3 = "docs/results/frontier_runs/frontier_e3_"
PW, DV = "truth_pathwalk_refill", "truth_a10k"
# literals printed in the FRONTIER_E3.md arm table (median / mean)
ARMLIT = {"M, -p 95 -k 79": "0.951 / 0.845", "F, -p 95 -k 79": "0.954 / 0.849", "R, -p 95 -k 79": "0.961 / 0.854",
          "M, -p 95 -k 311": "0.940 / 0.871", "M, -p 98 -k 79": "0.967 / 0.953", "M, -p 98 -k 311": "0.965 / 0.950"}

al = GNG["all"]
for d_, k in ((100000, 6.6), (25000, 6.6), (400000, 2.6)):
    sh = al[f"offdiag_bp_d{d_}"] / al["aligned_bp"]
    N(100 * sh, 1 if d_ != 400000 else 2, "% of aligned bp",
      f"E3 go/no-go: off-diagonal alignment share at D={d_ // 1000} kb, 17q21.31, wfmash-only, -p 95 -s 10000, 40 haplotypes + GRCh38, 1 run (rule: <1% means redesign)",
      f"{J3}gonogo_rep1.json offdiag_bp_d{d_} / aligned_bp (stored: [\"go_no_go\"][\"share\"]=D100)")
chk("go/no-go share D=100kb", al["offdiag_bp_d100000"] / al["aligned_bp"], GNG["go_no_go"]["share"], 1e-5)
chk("go/no-go verdict", "go" if al["offdiag_bp_d100000"] / al["aligned_bp"] >= 0.01 else "redesign", GNG["go_no_go"]["verdict"])
N(GNG["offdiag_records_d100000"], None, "records", "E3 go/no-go: alignment records off-diagonal at D=100 kb (696 at 400 kb)", J3 + "gonogo_rep1.json offdiag_records_d100000")
N(100 * al["unprojected_bp"] / al["aligned_bp"], 1, "% of aligned bp", "E3 go/no-go: aligned bp with no projection through minimap2 chains (kept by arm F)", J3 + "gonogo_rep1.json unprojected_bp / aligned_bp")

# rule 1-6, p95k79, 17q21.31 path-walk --refill-ends
sd = lambda S, g, k=PW: hap_sd(S, g, k)  # noqa: E731
dF = diff(sd(P95, "r17.F"), sd(P95, "r17.mono"))
m1 = N(med(dF.values()), 4, "F1 (F minus M)", "E3 rule 1: median paired in-SD F1 gain, orthology filter F minus monolithic M, path-walk --refill-ends, 17q21.31, -p 95 -k 79, 40 haplotypes, rep 1 (rule: >= 0.05)", "tier4_e3_n40_p95k79_rep1.json [\"graphs\"][\"r17.F\"/\"r17.mono\"][\"truth_pathwalk_refill\"][\"per_hap\"][h][\"all\"][\"f1_sd\"]; median of F-M; stored: frontier_e3_p95k79_rep1.json [\"arms\"][\"r17.F\"][\"pathwalk_refill.f1_sd\"][\"median\"]")
chk("E3 rule1 median", m1, A95["arms"]["r17.F"]["pathwalk_refill.f1_sd"]["median"], 5e-5)
ci = boot(dF, med)
N(fmt_ci(ci), None, "F1", "E3 rule 2: 95% people-bootstrap CI of that median (10,000 draws, seed 42; rule: lower bound > 0)", "recomputed bootstrap; stored [\"arms\"][\"r17.F\"][\"pathwalk_refill.f1_sd\"][\"ci95_median\"]")
chk("E3 rule2 CI", ci, A95["arms"]["r17.F"]["pathwalk_refill.f1_sd"]["ci95_median"])
N(mean(dF.values()), 4, "F1", "E3: mean paired in-SD F1 gain F minus M, same setting (write-up +0.0033)", "mean of per-haplotype F-M")
cim = boot(dF, mean)
N(fmt_ci(cim), None, "F1", "E3: 95% bootstrap CI of the mean gain (write-up [+0.0017, +0.0049])", "recomputed; stored [\"ci95_mean\"]")
chk("E3 mean CI", cim, A95["arms"]["r17.F"]["pathwalk_refill.f1_sd"]["ci95_mean"])
for L in ("H1", "H2"):
    v = [x for h, x in dF.items() if lab[h] == L]
    N(med(v), 4, "F1", f"E3: median paired in-SD gain F minus M, {L} haplotypes only (n={len(v)}), 17q21.31, -p 95 -k 79", LABELS + " labels x per-haplotype F-M")
dS = diff(sd(SPOT, "r17.F"), sd(SPOT, "r17.mono"))
m3 = N(med(dS.values()), 4, "F1 (F minus M)", "E3 rule 3: spot-check median in-SD gain F minus M, second wfmash run, 17q21.31, -p 95 -k 79, 40 haplotypes (rule: >= 0.035)", "tier4_e3_n40_p95k79_repspot1.json [\"graphs\"][\"r17.F\"/\"r17.mono\"][\"truth_pathwalk_refill\"]; stored frontier_e3_p95k79_rep1.json [\"spot\"][\"median\"]")
chk("E3 rule3 spot median", m3, A95["spot"]["median"], 5e-5)
acc = PLANT["planted"]
N(acc, None, "variants", "E3 rule 4: planted variants accepted, 17q21.31 -p 95 -k 79 (400 SNV, 80 indel, 20 SV; rule: >= 200)", J3 + "plant_rep1.json [\"planted\"], [\"by_type\"]")
for arm in ("M", "F"):
    c = PLANT["callers"][arm]["all"]
    N(f"right {c['right_copy']}, wrong {c['wrong_copy']}, missed {c['missed']}", None, "variants", f"E3 rule 4: planted variants by outcome, arm {arm}, path-walk, 500 accepted, 1 build", J3 + f"plant_rep1.json [\"callers\"][\"{arm}\"][\"all\"]")
chk("E3 rule4 planted", PLANT["callers"]["F"]["all"]["wrong_copy"] <= PLANT["callers"]["M"]["all"]["wrong_copy"] + 5 and acc >= 200, A95["rules"]["4_planted"])
o17 = diff(hap_field(P95, "r17.F", PW, "f1_other"), hap_field(P95, "r17.mono", PW, "f1_other"))
r22 = diff(sd(P95, "r22.F"), sd(P95, "r22.mono"))
N(med(o17.values()), 4, "F1 (F minus M)", "E3 rule 5: median paired F1 gain outside SDs, 17q21.31, -p 95 -k 79 (rule: >= -0.015)", "per_hap f1_other, r17.F minus r17.mono, path-walk")
N(med(r22.values()), 4, "F1 (F minus M)", "E3 rule 5: median paired in-SD F1 gain, 22q11.2, -p 95 -k 79 (rule: >= -0.015)", "per_hap f1_sd, r22.F minus r22.mono, path-walk")
chk("E3 rule5", med(o17.values()) >= -0.015 and med(r22.values()) >= -0.015, A95["rules"]["5_no_cost"])
rv = lambda a: {"#".join(k.split("#")[:2]): v for k, v in P95["graphs"][a]["path_revisit_share"].items() if not k.startswith("GRCh38#")}  # noqa: E731
dr = {h: rv("r17.F")[h] - rv("r17.mono")[h] for h in rv("r17.F")}
N(med(dr.values()), 3, "share (F minus M)", "E3 rule 6: median paired change in haplotype self-revisit share, final graph, 17q21.31, -p 95 -k 79", "tier4_e3_n40_p95k79_rep1.json [\"graphs\"][\"r17.F\"/\"r17.mono\"][\"path_revisit_share\"]")
N(sum(v < 0 for v in dr.values()), None, f"of {len(dr)} haplotypes", "E3 rule 6: haplotypes whose self-revisit share is lower in F", "same")
chk("E3 rule6", med(dr.values()) < 0 and sum(v < 0 for v in dr.values()) > len(dr) / 2, A95["rules"]["6_revisits_drop"])
mc = A95["paf"]["r17"]["mc_F"]
N(100 * mc["dropped_mc_offdiag_bp"] / mc["dropped_mc_projected_bp"], 1, "%", "E3 QC gate: share of F's dropped bp, among those the minigraph-cactus chains project, also off-diagonal, 17q21.31 (rule: >= 90%)", J3 + "p95k79_rep1.json [\"paf\"][\"r17\"][\"mc_F\"] dropped_mc_offdiag_bp / dropped_mc_projected_bp")
chk("E3 QC share", mc["dropped_mc_offdiag_bp"] / mc["dropped_mc_projected_bp"], mc["dropped_agree_share"], 6e-4)
N(f"{mc['dropped_mc_projected_bp'] / 1e6:.1f} of {mc['dropped_bp'] / 1e6:.1f}", None, "Mb", "E3 QC gate: dropped bp the chains project, of all F-dropped bp, 17q21.31", "mc_F dropped_mc_projected_bp, dropped_bp")
# verdict, as e3_analyse.analyse
rules = {"1": m1 >= 0.05, "2": ci[0] > 0, "3": m3 >= 0.035, "4": True, "5": True, "6": True}
gain = rules["1"] and rules["2"] and rules["3"]
verdict = "claim survives" if all(rules.values()) else "claim dropped" if not gain else "see e3_analyse"
chk("E3 verdict", verdict, A95["verdict"])

# collapsed haplotypes
M95, M98 = sd(P95, "r17.mono"), sd(P98, "r17.mono")
low = sorted(h for h, v in M95.items() if v < 0.8)
N(len(low), None, "of 40 haplotypes", "E3: haplotypes with in-SD F1 below 0.8 in arm M, 17q21.31, -p 95 -k 79, path-walk", "per_hap f1_sd of r17.mono < 0.8")
N(f"{min(M95[h] for h in low):.2f}-{max(M95[h] for h in low):.2f}", None, "F1", "E3: in-SD F1 range of those collapsed haplotypes in arm M (write-up 0.60-0.68)", "same")
N(sum(lab[h] == "H1" for h in low), None, "of %d" % len(low), "E3: collapsed haplotypes that are H1 (write-up: all)", LABELS)
rec = [h for h in low if M98[h] >= 0.8]
N(len(rec), None, f"of {len(low)}", "E3 (post hoc): collapsed haplotypes with in-SD F1 >= 0.8 in arm M at -p 98 -k 311", "tier4_e3_n40_p98k311_rep1.json r17.mono per_hap f1_sd")
still = [h for h in low if M98[h] < 0.8]
N(", ".join(f"{h} {M98[h]:.2f}" for h in still), None, "F1", "E3: the collapsed haplotype that stays below 0.8 at -p 98 -k 311 (write-up HG00232#1, 0.76-0.77)", "same")
N(med(dF[h] for h in low), 4, "F1 (F minus M)", "E3: median gain of F on the 13 collapsed haplotypes (write-up +0.0019)", "per-haplotype F-M restricted to the 13")
for nm, S, g in (("M, -p 95 -k 79", P95, "r17.mono"), ("F, -p 95 -k 79", P95, "r17.F"), ("R, -p 95 -k 79", P95, "r17.R"), ("M, -p 95 -k 311", P95, "r17.Mk311"),
                 ("M, -p 98 -k 79", P98, "r17.Mk79"), ("M, -p 98 -k 311", P98, "r17.mono")):
    v = sd(S, g)
    claim(f"E3 arm table {nm}: median / mean (FRONTIER_E3.md)", f"{med(v.values()):.3f} / {mean(v.values()):.3f}", ARMLIT[nm])
    N(f"median {med(v.values()):.3f}, mean {mean(v.values()):.3f}, below 0.8: {sum(x < 0.8 for x in v.values())}", None, "F1", f"E3: 17q21.31 in-SD F1 per-haplotype summary, arm {nm}, path-walk, 40 haplotypes", f"tier4_e3_n40_{S['pggb']}_rep1.json [\"graphs\"][\"{g}\"][\"truth_pathwalk_refill\"][\"per_hap\"]")
gap = diff(M98, M95)
N(med(gap.values()), 4, "F1", "E3: median paired in-SD F1 gap M(-p 98 -k 311) minus M(-p 95 -k 79), 17q21.31 (write-up 0.0094; mean 0.104)", "both tier4_e3 summaries")
N(mean(gap.values()), 3, "F1", "E3: mean of the same gap", "same")
chk("E3 gap median", med(gap.values()), A95["gap_p98k311_minus_p95k79"]["median"], 5e-5)
N(P95["graphs"]["r17.mono"][PW]["all"]["sd"]["f1"], 3, "F1", "E3: pooled in-SD path-walk F1, arm M, 17q21.31, -p 95 -k 79 (write-up 0.777)", "[\"graphs\"][\"r17.mono\"][\"truth_pathwalk_refill\"][\"all\"][\"sd\"][\"f1\"]")
N(P95["graphs"]["r17.mono"][DV]["all"]["sd"]["f1"], 3, "F1", "E3: pooled in-SD vg deconstruct F1, arm M, same (write-up 0.709)", "[\"truth_a10k\"][\"all\"][\"sd\"][\"f1\"]")
dv = diff(sd(P95, "r17.F", DV), sd(P95, "r17.mono", DV))
N(med(dv.values()), 3, "F1 (F minus M)", "E3 secondary: median in-SD gain F minus M, vg deconstruct vcfbub -a 10000, 17q21.31, -p 95 -k 79 (write-up +0.022)", "truth_a10k per_hap")
N(fmt_ci(boot(dv, med), 3), None, "F1", "E3 secondary: bootstrap CI of that median (write-up [0.015, 0.036])", "recomputed")
N(med(sd(P95, "r17.mono", DV).values()), 3, "F1", "E3 secondary: median in-SD F1 vg deconstruct, M (write-up 0.728)", "truth_a10k per_hap")
N(med(sd(P95, "r17.windows0", DV).values()), 3, "F1", "E3 secondary: median in-SD F1 vg deconstruct, chunked arm C (write-up 0.823)", "truth_a10k per_hap")
dP = diff(sd(P98, "r17.F"), sd(P98, "r17.mono"))
N(f"{med(dP.values()):+.4f} {fmt_ci(boot(dP, med))}", None, "F1 (F minus M)", "E3 secondary: median in-SD gain F minus M at -p 98 -k 311, 17q21.31 (write-up -0.0095 [-0.0138, -0.0001])", "tier4_e3_n40_p98k311_rep1.json")

# alignment / graph descriptives
for loc, nm in (("r17", "17q21.31"), ("r22", "22q11.2")):
    o = A95["paf"][loc]["offdiag"]["all"]
    N(100 * o["offdiag_bp_d100000"] / o["aligned_bp"], 1, "% of aligned bp", f"E3: off-diagonal share at D=100 kb, {nm}, -p 95 shared PAF (write-up 6.6 / 1.9)", f"{J3}p95k79_rep1.json [\"paf\"][\"{loc}\"][\"offdiag\"][\"all\"]")
    N(100 * o["unprojected_bp"] / o["aligned_bp"], 1, "% of aligned bp", f"E3: aligned bp with no projection, {nm} (write-up 10.5 / 19.1)", "same")
    N(A95["paf"][loc]["F"]["dropped_bp"] / 1e6, 1, "Mb", f"E3: bp dropped by F, {nm}, -p 95 -k 79 (write-up 146.9 / 107.6)", f"[\"paf\"][\"{loc}\"][\"F\"][\"dropped_bp\"]")
    N(A95["paf"][loc]["R"]["dropped_bp"] / 1e6, 1, "Mb", f"E3: bp dropped by R, {nm}, -p 95 -k 79 (write-up 289.3 / 504.0)", f"[\"paf\"][\"{loc}\"][\"R\"][\"dropped_bp\"]")
    N(100 * A95["paf"][loc]["mc_F"]["kept_mc_offdiag_share"], 1, "%", f"E3: F's kept bp that the minigraph-cactus projection calls off-diagonal, {nm} (write-up 3.2 / 1.4)", f"[\"paf\"][\"{loc}\"][\"mc_F\"][\"kept_mc_offdiag_share\"]")
for loc, nm in (("r17", "17q21.31"), ("r22", "22q11.2")):
    o = A98["paf"][loc]["offdiag"]["all"]
    N(100 * o["offdiag_bp_d100000"] / o["aligned_bp"], 1, "% of aligned bp", f"E3: off-diagonal share at D=100 kb, {nm}, -p 98 -k 311 (write-up 4.8 / 1.7)", f"{J3}p98k311_rep1.json [\"paf\"][\"{loc}\"][\"offdiag\"]")
for g in ("r17.mono", "r17.F", "r17.R", "r17.windows0"):
    gg = A95["graph"][g]
    N(f"{gg['final_total_bp']:,} / {gg['final_grch38_revisit']:.3f}", None, "bp / share", f"E3: final graph length / GRCh38-path revisit share, arm {g.split('.')[1]}, 17q21.31, -p 95 -k 79", f"{J3}p95k79_rep1.json [\"graph\"][\"{g}\"]")
N(f"{A95['graph']['r17.mono']['final_hap_revisit_median']:.3f} to {A95['graph']['r17.F']['final_hap_revisit_median']:.3f}", None, "median haplotype self-revisit share, M to F", "E3: final graph, 17q21.31, -p 95 -k 79 (write-up 0.166 to 0.134)", "[\"graph\"][\"r17.mono\"/\"r17.F\"][\"final_hap_revisit_median\"]")

# build-noise yardsticks the write-up quotes (mean absolute per-haplotype difference, in-SD path-walk F1)
mabs = lambda a, b: mean(abs(x) for x in diff(a, b).values())  # noqa: E731
N(mabs(sd(SPOT, "r17.mono"), M95), 4, "F1 (mean |difference|)", "E3 build noise: spot-check M vs rep 1 M, per-haplotype in-SD path-walk F1, 17q21.31, -p 95 -k 79 (write-up 0.0079)", "tier4_e3 repspot1 vs rep1, r17.mono")
N(mabs(sd(P95, "r17.F"), sd(P95, "r17.F25k")), 4, "F1 (mean |difference|)", "E3 build noise: F vs F25k (same 1,576 dropped records), same setting (write-up 0.0035)", "tier4_e3_n40_p95k79_rep1.json r17.F vs r17.F25k")
N(med(diff(sd(P95, "r17.F400k"), M95).values()), 4, "F1 (F400k minus M)", "E3 sensitivity: median in-SD gain with D = 400 kb, 17q21.31, -p 95 -k 79 (write-up +0.0004)", "r17.F400k minus r17.mono")
N(f"{med(rv('r17.mono')[h] for h in low):.3f} vs {med(v for h, v in rv('r17.mono').items() if h not in low):.3f}", None, "median self-revisit share", "E3: the 13 collapsed haplotypes vs the other 27 in M, final graph (write-up 0.110 vs 0.170)", "tier4_e3_n40_p95k79_rep1.json r17.mono path_revisit_share")

for loc in ("r17", "r22"):
    N(med(diff(sd(P95, f"{loc}.R"), sd(P95, f"{loc}.mono")).values()), 4, "F1 (R minus M)", f"E3 secondary: arm R median in-SD gain over M, path-walk, {loc}, -p 95 -k 79 (write-up +0.0066 r17, -0.0012 r22)", f"tier4_e3_n40_p95k79_rep1.json {loc}.R minus {loc}.mono")
N(med(diff(hap_field(P95, "r22.F", PW, "f1_other"), hap_field(P95, "r22.mono", PW, "f1_other")).values()), 4, "F1 (F minus M)", "E3 secondary: median F1 gain outside SDs at 22q11.2, -p 95 -k 79 (write-up -0.0043)", "f1_other, r22.F minus r22.mono")
fl = sd(P98, "r17.F")
N(", ".join(f"{h} {v:.2f}" for h, v in sorted(fl.items()) if v < 0.8), None, "haplotypes below 0.8", "E3 secondary: arm F haplotypes with in-SD F1 below 0.8 at -p 98 -k 311, 17q21.31 (write-up HG00232#1 and NA20809#2)", "tier4_e3_n40_p98k311_rep1.json r17.F")
# E3c post hoc: chunked vs monolithic path-walk
for fn, S, nm in (("p95k79", P95, "-p 95 -k 79"), ("p98k311", P98, "-p 98 -k 311")):
    E3C = load(FR + f"frontier_e3c_pathwalk_{fn}_rep1.json")
    for loc in ("r17", "r22"):
        C = raw_sd(E3C["graphs"][f"{loc}.windows0"][PW])
        M = sd(S, f"{loc}.mono")
        d = diff(C, M)
        cim_ = boot(d, med)
        N(f"{med(d.values()):+.4f} {fmt_ci(cim_)}", None, "F1 (C minus M)", f"E3c (post hoc): median paired in-SD F1, chunked windows0 minus monolithic, path-walk --refill-ends, {'17q21.31' if loc == 'r17' else '22q11.2'}, {nm}, 40 haplotypes, 1 build", f"docs/results/frontier_runs/frontier_e3c_pathwalk_{fn}_rep1.json [\"graphs\"][\"{loc}.windows0\"][\"truth_pathwalk_refill\"][\"haps\"] minus tier4_e3 mono per_hap; bootstrap recomputed")
        N(med(C.values()), 3, "F1", f"E3c: median in-SD F1 of chunked arm C by path-walk, {loc}, {nm}", "same")
        N(sum(v < 0.8 for v in C.values()), None, "haplotypes", f"E3c: chunked haplotypes below 0.8 by path-walk, {loc}, {nm}", "same")
        dd = diff(C, sd(S, f"{loc}.windows0", DV))
        N(med(dd.values()), 3, "F1", f"E3c: median in-SD F1, C by path-walk minus C by vg deconstruct, {loc}, {nm}", "same plus tier4_e3 windows0 truth_a10k")
        checks.append((f"E3c |C-M| median <= 0.0023 ({loc} {fn})", abs(med(d.values())), 0.0023, "ok" if round(abs(med(d.values())), 4) <= 0.0023 else "MISMATCH"))
        if loc == "r17" and fn == "p95k79":
            N(len(set(h for h, v in C.items() if v < 0.8) & set(low)), None, "of 13", "E3c: chunked haplotypes below 0.8 that are among the 13 collapsed in M", "same")
E3C_SPOT = load(FR + "frontier_e3c_pathwalk_p95k79_repspot1.json")
N(len(E3C_SPOT["graphs"]), None, "graphs", "E3c: graphs in the spot-check re-call file (empty: the spot run built no windows0 graph)", "frontier_e3c_pathwalk_p95k79_repspot1.json [\"graphs\"]")

# ------------------------------------------------------------------ E4 / E2b
E4 = load(FR + "frontier_e4_rep1.json")
DRY = load(FR + "frontier_e4_dryrun.json")
J4 = "docs/results/frontier_runs/frontier_e4_rep1.json "
pr = E4["primary"]
pairs = {loc: pr["n"][loc]["error"] * pr["n"][loc]["non_error"] for loc in pr["n"]}
pooled = sum(pr["per_locus"][l] * pairs[l] for l in pairs) / sum(pairs.values())
N(pr["auc"], 3, "AUC", "E4 primary: stratified ROC AUC, excess-copy map A(w) vs top-quartile vg deconstruct error windows, -p 98 -k 311, 40 haplotypes, 10 kb windows, 22q11.2 + 17q21.31, 1 run (per-window data not committed: read from JSON; pooled value recomputed from per-locus AUCs x pair counts)", J4 + "[\"primary\"][\"auc\"]")
chk("E4 pooled AUC from per-locus x pairs", pooled, pr["auc"], 6e-4)
N(f"{pr['per_locus']['r22']:.3f} / {pr['per_locus']['r17']:.3f}", None, "AUC", "E4 primary: per-locus AUC, 22q11.2 / 17q21.31", J4 + "[\"primary\"][\"per_locus\"]")
N(f"{pr['ci95_block500k'][0]:.3f}-{pr['ci95_block500k'][1]:.3f}", None, "AUC", "E4 primary: 95% circular moving-block bootstrap interval (blocks of 50 windows, 2,000 draws, seed 1)", J4 + "[\"primary\"][\"ci95_block500k\"]")
N(f"{E4['primary_block100k_ci95'][0]:.3f}-{E4['primary_block100k_ci95'][1]:.3f}", None, "AUC", "E4 primary: sensitivity interval, 100 kb blocks", J4 + "[\"primary_block100k_ci95\"]")
N(pr["shift_p"], 4, "p (one-sided)", "E4 primary: circular-shift null p, 2,000 shifts (floor = 1/2001 = 0.0005)", J4 + "[\"primary\"][\"shift_p\"]")
N(f"{pr['n']['r22']['error']}/{pr['n']['r22']['non_error']} and {pr['n']['r17']['error']}/{pr['n']['r17']['non_error']}", None, "windows (error/non-error)", "E4: scorable windows with a map score, 22q11.2 and 17q21.31 (dry run: 256 of 290 and 102 of 120)", J4 + "[\"primary\"][\"n\"]")
N(f"{pr['auprc']['r22']:.3f} / {pr['auprc']['r17']:.3f}", None, "PR AUC", "E4 primary: precision-recall AUC, 22q11.2 / 17q21.31 (base rate 0.25)", J4 + "[\"primary\"][\"auprc\"]")
a95 = E4["across_settings_p95k79"]
N(a95["auc"], 3, "AUC", "E4 rule 4: stratified AUC at -p 95 -k 79 (same truth, windows, map; consistency, not a replicate)", J4 + "[\"across_settings_p95k79\"][\"auc\"]")
N(f"{a95['per_locus']['r22']:.3f} / {a95['per_locus']['r17']:.3f}; CI {a95['ci95_block500k'][0]:.3f}-{a95['ci95_block500k'][1]:.3f}; p {a95['shift_p']}", None, "AUC", "E4 rule 4: per-locus AUC, interval and shift p at -p 95 -k 79", J4 + "[\"across_settings_p95k79\"]")
N(pr["other_auc"], 3, "AUC", "E4 rule 5: SD-fraction baseline (GIAB v3.3 segdup fraction), stratified AUC, same labels", J4 + "[\"primary\"][\"other_auc\"] and [\"secondary\"][\"baseline_segdup_fraction\"][\"auc\"]")
N(pr["auc"] - pr["other_auc"], 3, "AUC difference", "E4 rule 5: map minus SD-fraction AUC (recomputed; stored value in JSON -0.0304)", J4 + "[\"primary\"][\"auc\"] - [\"primary\"][\"other_auc\"]")
chk("E4 diff", pr["auc"] - pr["other_auc"], pr["diff"], 6e-4)
N(f"{pr['diff_ci95_block500k'][0]:.3f} to {pr['diff_ci95_block500k'][1]:.3f}", None, "AUC difference", "E4 rule 5: paired block-bootstrap interval of the difference", J4 + "[\"primary\"][\"diff_ci95_block500k\"]")
sec = E4["secondary"]
pw = sec["pathwalk_label"]
N(pw["auc"], 3, "AUC", "E4 path-walk label (reported only, never the claim): AUC of A(w) for path-walk error windows, -p 98 -k 311", J4 + "[\"secondary\"][\"pathwalk_label\"][\"auc\"]")
N(f"{pw['ci95_block500k'][0]:.3f}-{pw['ci95_block500k'][1]:.3f}; per locus {pw['per_locus']['r22']:.3f} / {pw['per_locus']['r17']:.3f}", None, "AUC", "E4 path-walk label: interval and per-locus AUC", J4 + "[\"secondary\"][\"pathwalk_label\"]")
for key, what in (("inside_sd", "inside SDs only (segdup fraction >= 0.5)"), ("small_panel", "20-haplotype small panel"), ("secondary_label_e_ge_0.15", "secondary label e(w) >= 0.15"),
                  ("window_5000", "5 kb windows"), ("window_20000", "20 kb windows"), ("baseline_graph_revisits", "baseline: graph revisit share"),
                  ("baseline_neg_mapq", "baseline: -MAPQ"), ("confound_truth_density", "confound: truth-record density"), ("unscored_A_1", "unscored windows set to A=1")):
    s = sec[key]
    N(f"{s['auc']:.3f} (CI {s['ci95_block500k'][0]:.3f}-{s['ci95_block500k'][1]:.3f}; {s['per_locus']['r22']:.3f} / {s['per_locus']['r17']:.3f})", None, "AUC", f"E4 reported-only: {what}, AUC (CI; 22q11.2 / 17q21.31)", J4 + f"[\"secondary\"][\"{key}\"]")
w9 = E4["label_checks"]["primary_without_A_ge_0.9"]
N(f"{w9['auc']:.3f} (CI {w9['ci95_block500k'][0]:.3f}-{w9['ci95_block500k'][1]:.3f}); errors {w9['n']['r22']['error']}", None, "AUC", "E4 reported-only: primary AUC without the 3 windows with A >= 0.9 (all 22q11.2 error windows)", J4 + "[\"label_checks\"][\"primary_without_A_ge_0.9\"]")
N(sec["label_noise_kappa_r17_p95k79"], 3, "Cohen's kappa", "E4: label noise ceiling, 17q21.31 -p 95 -k 79 spot build vs rep 1", J4 + "[\"secondary\"][\"label_noise_kappa_r17_p95k79\"]")
lc = E4["label_checks"]
N(f"{lc['spearman_A_callable_share']:.3f} / {lc['auc_A_unscorable_vs_scorable']:.3f} / {lc['share_unscorable_among_A_ge_0.2']:.2f}", None, "Spearman / AUC / share", "E4 label check: Spearman(A, callable share) / AUC of A for unscorable vs scorable / share of A >= 0.2 windows that are unscorable", J4 + "[\"label_checks\"]")
qc = E4["map_qc"]
N(f"{100 * qc['share_A_le_0.05']:.1f}% of {qc['windows_sd0']:,} (need 95%); {100 * qc['share_A_gt_0.05']:.1f}% of {qc['windows_sd_ge_half']:,} (need 5%)", None, "windows", "E4 rule 1 map QC: negative control (non-SD windows with A <= 0.05) and positive control (SD windows with A > 0.05), chr17 + chr22", J4 + "[\"map_qc\"]")
mi = E4["map_info"]
N(f"{mi['haplotypes_in_paf']} in PAF; panel {mi['panel_full']}", None, "haplotypes", "E4 map: haplotypes in the release 2 PAF and in the panel (rule: >= 460 and >= 400)", J4 + "[\"map_info\"]")
# verdict recomputation, rules 1-5 (e4_analyse.verdict)
ok3 = pr["auc"] >= 0.70 and pr["ci95_block500k"][0] > 0.5 and pr["shift_p"] < 0.05 and all(v > 0.5 for v in pr["per_locus"].values())
r2 = "pass" if pr["auc"] >= 0.70 and ok3 else "kill" if pr["auc"] < 0.70 else "inconclusive"
chk("E4 rule 3 verdict", r2, E4["verdict"]["verdict"])
chk("E4 rule 4", "consistent across settings" if a95["auc"] >= 0.70 else "setting-dependent", E4["verdict"]["rule4"])
ci5 = pr["diff_ci95_block500k"]
chk("E4 rule 5", "adds beyond the SD annotation" if ci5[0] > 0 else "worse than the SD annotation" if ci5[1] < 0 else "does not separate from the SD annotation", E4["verdict"]["rule5"])
chk("E4 map QC pass", qc["share_A_le_0.05"] >= 0.95 and qc["share_A_gt_0.05"] >= 0.05 and mi["haplotypes_in_paf"] >= 460 and mi["panel_full"] >= 400, qc["pass"])
# dry run window counts (recomputed from the per-window list)
for loc, nm, st0 in (("r22", "22q11.2", 18_600_000), ("r17", "17q21.31", 45_400_000)):
    w = DRY["dryrun"][loc]["windows"]
    sc = [x for x in w if x["scorable"]]
    blk = {}
    for x in sc:
        blk[(x["start"] - st0) // 500_000] = blk.get((x["start"] - st0) // 500_000, 0) + 1
    N(f"{len(sc)} of {len(w)}; segdup >= 0.5: {sum(x['segdup_fraction'] >= 0.5 for x in sc)} of {sum(x['segdup_fraction'] >= 0.5 for x in w)}; per 500 kb block {[blk.get(i, 0) for i in range(max(blk) + 1)]}", None, "windows", f"E4 dry run (pre-freeze, callable BEDs only): scorable windows, {nm} (write-up 256/290, 65/94, blocks 21,50,50,50,50,35; 102/120, 45/63, blocks 49,42,11)", "docs/results/frontier_runs/frontier_e4_dryrun.json [\"dryrun\"][\"" + loc + "\"][\"windows\"], recomputed")
for loc, nm in (("r22", "22q11.2"), ("r17", "17q21.31")):
    e = E4["e2b"][loc]
    N(f"{e['mean_share_L2_in_sd']:.2f} / {e['mean_share_L2_outside_sd']:.4f}", None, "mean per-window share of node bp with L >= 2 (SD / outside)", f"E2b: released HPRC p98-k311 graph, {nm}, 464 haplotypes, {e['windows']} windows; descriptive (write-up {'0.69 / 0.007' if loc == 'r22' else '0.64 / 0.0005'})", J4 + f"[\"e2b\"][\"{loc}\"][\"mean_share_L2_in_sd\"], [\"mean_share_L2_outside_sd\"]")
    N(e["spearman_with_A"], 3, "Spearman", f"E2b: correlation of the L>=2 share with A(w), {nm} (partly mechanical)", J4 + f"[\"e2b\"][\"{loc}\"][\"spearman_with_A\"]")
    r = e["run"]
    N(f"{r['nodes']:,} nodes; projected {r['projected'] / 1e6:.1f} M; unprojected {(r.get('unprojected_insertion', 0) + r.get('unprojected_no_record', 0)) / 1e6:.1f} M; other chromosome {('%.1f M' % (r['projected_other_chrom'] / 1e6)) if 'projected_other_chrom' in r else 'key absent (counter zero)'}", None, "counts", f"E2b: node and traversal counts, {nm} (write-up 107,905 / 103.2 M / 6.8 M / 16.1 M; 40,014 / 31.4 M / 0.4 M / none)", J4 + f"[\"e2b\"][\"{loc}\"][\"run\"]")

# ------------------------------------------------------------------ E6
E6 = load(FR + "frontier_e6.json")
T6 = {r: load(T4 + f"tier4_e6_n100_p98k311_rep{r}.json") for r in (1, 2)}
J6 = "docs/results/frontier_runs/frontier_e6.json "
G = {r: E6["graphs"][f"rep{r}"] for r in (1, 2)}
for r in (1, 2):   # the two files should agree on cost
    for lay in ("mono", "monox", "windows0"):
        chk(f"E6 cpu_s rep{r} {lay}: frontier_e6 vs tier4_e6", G[r][lay]["cpu_s"], T6[r]["graphs"][f"r17.{lay}"]["cost"]["cpu_s"], 0.05)
ratio = lambda lay, key: [G[r][lay][key] / G[r]["mono"][key] for r in (1, 2)]  # noqa: E731
two = lambda v, d=2: " and ".join(f"{x:.{d}f}" for x in v)  # noqa: E731
N(two(ratio("monox", "cpu_s")), None, "ratio to mono (rep 1, rep 2)", "E6: CPU time of -x auto (monox) over monolithic, 17q21.31, 100 haplotypes + GRCh38, -p 98 -k 311, 4 threads", J6 + "[\"graphs\"][\"rep1\"/\"rep2\"][\"monox\"/\"mono\"][\"cpu_s\"]")
N(two(ratio("monox", "sum_wall_s")), None, "ratio", "E6: wall time of monox over mono (write-up 0.49 and 0.71)", "[\"sum_wall_s\"]")
N(two(ratio("monox", "max_peak_rss_mb")), None, "ratio", "E6: peak RSS of monox over mono (write-up 0.98 and 1.00)", "[\"max_peak_rss_mb\"]")
N(two(ratio("windows0", "cpu_s")), None, "ratio", "E6: CPU time of chunked windows0 (3 chunks) over mono (write-up 0.71 and 0.75)", "[\"cpu_s\"]")
N(two(ratio("windows0", "max_wall_s")), None, "ratio", "E6: wall time of windows0's longest chunk over mono (write-up 0.39 and 0.36)", "[\"max_wall_s\"]")
N(two(ratio("windows0", "max_peak_rss_mb")), None, "ratio", "E6: peak RSS of windows0 over mono (write-up 0.39 and 0.39)", "[\"max_peak_rss_mb\"]")
N(two([G[r]["windows0"]["stitch_s"] for r in (1, 2)], 1), None, "s (rep 1, rep 2)", "E6: stitch time (chunk parsing + GFA writing), windows0", "[\"windows0\"][\"stitch_s\"]")
N(two([G[r]["windows0"]["peak_rss_mb_after_stitch"] for r in (1, 2)], 0), None, "MB", "E6: peak RSS of the stitch process, windows0 (write-up 650 and 649; mono 219 MB)", "[\"windows0\"][\"peak_rss_mb_after_stitch\"]")
N(two(ratio("monox", "total_bp"), 3), None, "ratio", "E6: graph size, monox over mono (write-up +6.4%, i.e. 1.064 and 1.067)", "[\"total_bp\"]")
N(two(ratio("windows0", "total_bp"), 2), None, "ratio", "E6: graph size, windows0 over mono (write-up 1.50 and 1.51)", "[\"total_bp\"]")
N(f"{abs(G[1]['mono']['nodes'] - G[2]['mono']['nodes'])} nodes, {abs(G[1]['mono']['total_bp'] - G[2]['mono']['total_bp']) / 1000:.1f} kb", None, "difference", "E6: mono replicate pair, node and graph-length difference (write-up 205 nodes, 3.2 kb; AGENTS.md rule 4)", "[\"mono\"][\"nodes\"], [\"total_bp\"], rep 1 vs rep 2")
for lay in ("monox", "windows0"):
    N(f"{abs(G[1][lay]['nodes'] - G[2][lay]['nodes'])} nodes, {abs(G[1][lay]['total_bp'] - G[2][lay]['total_bp']) / 1000:.1f} kb", None, "difference", f"E6: {lay} replicate pair, node and length difference (write-up 25 / 1.3 kb monox; 73 / 1.7 kb windows0)", "same")
E40 = E6["e3_40_haplotypes"]["graphs"]
N(f"mono wall {two([G[r]['mono']['sum_wall_s'] / E40['mono']['sum_wall_s'] for r in (1, 2)], 1)}; RSS {two([G[r]['mono']['max_peak_rss_mb'] / E40['mono']['max_peak_rss_mb'] for r in (1, 2)], 1)}; windows0 longest chunk wall {two([G[r]['windows0']['max_wall_s'] / E40['windows0']['max_wall_s'] for r in (1, 2)], 1)}, RSS {two([G[r]['windows0']['max_peak_rss_mb'] / E40['windows0']['max_peak_rss_mb'] for r in (1, 2)], 1)}", None, "ratio 100 vs 40 haplotypes", "E6 descriptive: mono growth from E3's 40-haplotype build (write-up mono 6.1-7.0 wall, 2.6 RSS; windows0 chunk 3.0-3.8 wall, 2.6 RSS; mixes panel size, mapping mode, runner)", "frontier_e6.json [\"e3_40_haplotypes\"] vs [\"graphs\"]")
n = 101
N(min(1, 10 * math.log(n) / n), 4, "fraction of mappings kept", "E6: -x auto fraction min(1, 10 ln n / n), n = 101 (JSON stores x_auto_fraction)", "computed; stored " + J6 + "[\"x_auto_fraction\"]")
chk("E6 x_auto_fraction", min(1, 10 * math.log(n) / n), E6["x_auto_fraction"], 5e-5)
# in-SD F1 per caller, from tier4_e6 per_hap
FK = {"vg deconstruct": "truth_a10k", "path-walk": "truth_pathwalk_refill"}
med_ = {}
for cn, key in FK.items():
    for lay in ("mono", "monox", "windows0"):
        for r in (1, 2):
            med_[cn, lay, r] = hap_sd(T6[r], f"r17.{lay}", key)
    for r in (1, 2):
        N(f"{med(med_[cn, 'mono', r].values()):.3f}", None, "F1", f"E6: median per-haplotype in-SD F1, mono, {cn}, 40 E3 haplotypes inside the 100-haplotype graph, rep {r} (write-up {'0.815 / 0.793' if key == 'truth_a10k' else '0.957 / 0.951'})", f"tier4_e6_n100_p98k311_rep{r}.json [\"graphs\"][\"r17.mono\"][\"{key}\"][\"per_hap\"]")
    band = abs(med(med_[cn, "mono", 1].values()) - med(med_[cn, "mono", 2].values()))
    N(band, 4, "F1", f"E6: noise band = |mono rep 1 - rep 2| median in-SD F1, {cn} (write-up {'0.022' if key == 'truth_a10k' else '0.005 table / 0.0054 text'})", "computed")
    for lay in ("monox", "windows0"):
        dl = [med(med_[cn, lay, r].values()) - med(med_[cn, "mono", r].values()) for r in (1, 2)]
        verd = "beyond noise" if dl[0] * dl[1] > 0 and min(abs(x) for x in dl) > 2 * band else "within replicate noise"
        N(f"{dl[0]:+.4f}, {dl[1]:+.4f} -> {verd} (needs > {2 * band:.4f} in both, same sign)", None, "F1 (layout minus mono)", f"E6: difference in median in-SD F1, {lay} minus mono, {cn}, rep 1 and 2 (write-up: monox {'+0.003, +0.027' if key == 'truth_a10k' else '-0.002, +0.009'}; windows0 {'+0.095, +0.132' if key == 'truth_a10k' else '+0.0095, +0.0135'})", "tier4_e6 per_hap f1_sd medians; rule of FRONTIER_E6 section 3")
        stored = [G[r][lay][f"in_sd_f1_{'deconstruct_a10k' if key == 'truth_a10k' else 'pathwalk_refill'}"]["median_per_hap"] - G[r]["mono"][f"in_sd_f1_{'deconstruct_a10k' if key == 'truth_a10k' else 'pathwalk_refill'}"]["median_per_hap"] for r in (1, 2)]
        chk(f"E6 {cn} {lay} diff vs frontier_e6.json", dl[0], stored[0], 6e-4)
        chk(f"E6 {cn} {lay} diff rep2 vs frontier_e6.json", dl[1], stored[1], 6e-4)
        chk(f"E6 {cn} {lay} reading", verd, {("vg deconstruct", "monox"): "within replicate noise", ("vg deconstruct", "windows0"): "beyond noise", ("path-walk", "monox"): "within replicate noise", ("path-walk", "windows0"): "within replicate noise"}[cn, lay])
N(f"{E40['mono']['in_sd_f1_deconstruct_a10k']['median_per_hap']:.3f} / {E40['mono']['in_sd_f1_pathwalk_refill']['median_per_hap']:.3f}", None, "F1", "E6 descriptive: same 40 haplotypes in E3's 40-haplotype mono build, median in-SD F1, vg deconstruct / path-walk (write-up 0.852 / 0.965)", "frontier_e6.json [\"e3_40_haplotypes\"][\"graphs\"][\"mono\"]")
ed = E6["edit_distance"]
def dpm(k):
    return 1e6 * ed[k]["D"] / ed[k]["compared_bp"]
for k in ed:
    chk(f"E6 D per Mb {k}", dpm(k), ed[k]["D_per_mb"], 0.01)
FL = {"mono": "mono_rep1_vs_rep2", "monox": "monox_rep1_vs_rep2", "windows0": "windows0_rep1_vs_rep2"}
for lay, k in FL.items():
    N(dpm(k), 0, "splits+merges per Mb", f"E6: reproducibility floor, {lay} rep 1 vs rep 2, 101 shared paths, rs-pancat-compare (write-up {dict(mono=880, monox=913, windows0=300)[lay]})", J6 + f"[\"edit_distance\"][\"{k}\"][\"D\"] / [\"compared_bp\"]")
N(dpm("e3_p95k79_mono_rep1_vs_spot1"), 0, "per Mb", "E6: E3 40-haplotype mono -p 95 -k 79 rep 1 vs spot-check (write-up 2,823; not comparable to E6 floors)", J6 + "[\"edit_distance\"][\"e3_p95k79_mono_rep1_vs_spot1\"]")
floor = {l: dpm(k) for l, k in FL.items()}
for a_, b_ in (("mono", "monox"), ("mono", "windows0"), ("monox", "windows0")):
    v = [dpm(f"{a_}_vs_{b_}_rep{r}") for r in (1, 2)]
    fl = max(floor[a_], floor[b_])
    N(f"{v[0]:,.0f} and {v[1]:,.0f}; {min(v) / fl:.1f}-{max(v) / fl:.1f} x larger floor ({fl:.0f})", None, "per Mb (rep 1, rep 2)", f"E6: layout distance {a_} vs {b_} (write-up {dict(mono_monox='2,265 / 2,205', mono_windows0='6,368 / 6,412', monox_windows0='6,090 / 6,069')[a_ + '_' + b_]})", J6 + f"[\"edit_distance\"][\"{a_}_vs_{b_}_rep1\"/\"_rep2\"]")
    chk(f"E6 {a_} vs {b_} above floor in both reps", min(v) > fl, True)
N(dpm("mono_n40_vs_n100_rep1"), 0, "per Mb", "E6 descriptive: E3 mono 40 haplotypes vs E6 mono 100 haplotypes, rep 1, 41 shared paths (write-up 6,967)", J6 + "[\"edit_distance\"][\"mono_n40_vs_n100_rep1\"]")
N(f"{1e6 / floor['mono'] / 1000:.1f} kb mono; {1e6 / floor['windows0'] / 1000:.1f} kb chunked", None, "path bp per split or merge", "E6: replicate floor expressed as one edit per X kb of path (write-up 1.1 kb and 3.3 kb)", "computed from the floors")
N(f"{G[1]['windows0']['path_revisit_share']['median_haplotype']:.3f} vs {G[1]['mono']['path_revisit_share']['median_haplotype']:.3f}", None, "median haplotype revisit share", "E6 post hoc: windows0 vs mono, rep 1 (write-up 0.048 vs 0.112)", J6 + "[\"graphs\"][\"rep1\"][...][\"path_revisit_share\"][\"median_haplotype\"]")
rc = []
for k in ("mono_vs_monox_rep1", "mono_vs_monox_rep2", "mono_vs_windows0_rep1", "mono_vs_windows0_rep2", "monox_vs_windows0_rep1", "monox_vs_windows0_rep2", "mono_rep1_vs_rep2", "monox_rep1_vs_rep2", "windows0_rep1_vs_rep2"):
    pp = ed[k]["per_path"]
    rcv = [v for p, v in pp.items() if p.endswith("_RC")]
    fw = [v for p, v in pp.items() if not p.endswith("_RC")]
    rc.append((k, len(rcv), med(rcv) / med(fw)))
N(f"{min(x[1] for x in rc)}-{max(x[1] for x in rc)} RC paths; ratio of medians {min(x[2] for x in rc):.2f}-{max(x[2] for x in rc):.2f}", None, "RC path edits / forward path edits", "E6: reverse-complemented paths' median edit count over forward paths', across the 9 101-path pairs (write-up: 13 RC paths, 1.4-1.9 x; cause untested)", J6 + "[\"edit_distance\"][*][\"per_path\"] names ending _RC")
# Added 2026-12-13 for the manuscript (Reviewer A finding 1): vg deconstruct medians, chunked vs monolithic, in all four E3c cells.
for _J, _jn, _set in ((P95, "p95k79_rep1", "-p 95 -k 79"), (P98, "p98k311_rep1", "-p 98 -k 311")):
    for _r, _loc in (("r22", "22q11.2"), ("r17", "17q21.31")):
        _m, _c = med(sd(_J, f"{_r}.mono", DV).values()), med(sd(_J, f"{_r}.windows0", DV).values())
        N(f"{_c:.3f} vs {_m:.3f}", None, "F1", f"E3c context: median per-haplotype in-SD F1 by vg deconstruct (vcfbub -a 10000), chunked windows0 vs monolithic, {_loc}, {_set}, 40 haplotypes, 1 build", f"tier4_e3_n40_{_jn}.json truth_a10k per_hap")
# Added 2026-12-24: the build difference on the scale Table 5b uses for the chunked graphs (a median of paired differences).
_a, _b = sd(SPOT, "r17.mono"), M95
N(abs(med([_a[h] - _b[h] for h in _a if h in _b])), 4, "F1 (|median difference|)", "E3 build noise: spot-check M vs rep 1 M, size of the median paired in-SD path-walk F1 difference, 17q21.31, -p 95 -k 79, 40 haplotypes", "tier4_e3 repspot1 vs rep1, r17.mono")

# ------------------------------------------------------------------ output
print("# Ledger tables (generated by docs/paper/ledger/frontier.py)\n")
print("## Numbers\n\n| N-id | value | unit | what it is | source file + key path or computation |\n|---|---|---|---|---|")
for r in rows:
    print("| " + " | ".join(str(c).replace("|", "/") for c in r) + " |")
print("\n## Recomputation checks (recomputed vs JSON-stored field or write-up literal)\n\n| check | recomputed | stored / claimed | status |\n|---|---|---|---|")
for c in checks:
    f = lambda x: f"{x:.4f}" if isinstance(x, float) else str(x)  # noqa: E731
    print(f"| {c[0]} | {f(c[1])} | {f(c[2])} | {c[3]} |")
print(f"\n{len(rows)} N-ids; {len(checks)} checks; {sum(c[3] != 'ok' for c in checks)} mismatches.")
print("\n## SHA-256 of files read\n\n| file | sha256 |\n|---|---|")
for p, h in sorted(HASHES.items()):
    print(f"| {p} | {h} |")
for p in WRITEUPS:
    print(f"| {p} (not parsed; hashed for the ledger) | {hashlib.sha256(open(p, 'rb').read()).hexdigest()} |")
