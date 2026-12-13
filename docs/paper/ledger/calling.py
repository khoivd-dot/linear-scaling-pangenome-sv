#!/usr/bin/env python3
"""Evidence ledger for the SD-calling and genotyping part of the paper.
Run from the repo root: python3 docs/paper/ledger/calling.py
Every value is computed from the committed JSON files; the only typed numbers are the write-up claims in CHECKS,
which are compared with the computed values and flagged on mismatch. Stdlib only."""
from decimal import Decimal, ROUND_HALF_UP
import hashlib, json, os, statistics, sys

sys.path.insert(0, "pipeline/benchmark/frontier")
import realistic as RZ   # pre-registered analysis: bootstrap_ci, verdict (stdlib only)

FR, T4 = "docs/results/frontier_runs/", "docs/results/tier4_runs/"
_cache, ROWS, CHECKS = {}, [], []


def J(path):
    if path not in _cache:
        raw = open(path, "rb").read()
        _cache[path] = (json.loads(raw), hashlib.sha256(raw).hexdigest())
    return _cache[path][0]


def N(value, fmt, unit, what, src):
    if fmt.endswith("f") and isinstance(value, float):   # round half up, as the write-ups do (0.0595 -> 0.060)
        value = float(Decimal(repr(round(value, 6))).quantize(Decimal(1).scaleb(-int(fmt[-2])), ROUND_HALF_UP))
    ROWS.append((f"N-K{len(ROWS) + 1:03d}", format(value, fmt), unit, what, src))
    return value


def check(label, computed, claimed, tol=0.0006):
    CHECKS.append((label, computed, claimed, abs(computed - claimed) <= tol))


def med(x): return statistics.median(x)


TV, VE = "F1 (truvari)", "F1 (vcfeval GT)"

# ---------------- E2: released HPRC r2 VCF (frontier_e2_rep1.json) ----------------
f = FR + "frontier_e2_rep1.json"
E2 = J(f)["builds"]["p98-k311"]
LOC = {"r22": "22q11.2", "r5": "SMN1/SMN2", "r17": "17q21.31", "r7": "7q11.23", "r16": "16p11.2"}
for l, nm in LOC.items():
    base = f"E2 {nm}, released HPRC r2 p98-k311 VCF, all variant sizes, truvari vs assembly truth (winnowmap), 3 samples = 6 haplotypes (4 in 17q21.31), "
    N(E2[l]["released"]["all"]["sd"]["f1"], ".3f", TV, base + "IN-SD, every record (no vcfbub)", f + f" builds.p98-k311.{l}.released.all.sd.f1")
    N(E2[l]["a10k"]["all"]["sd"]["f1"], ".3f", TV, base + "IN-SD, vcfbub -l 0 -a 10000 (the figure the E2 prose quotes)", f + f" builds.p98-k311.{l}.a10k.all.sd.f1")
    N(E2[l]["a10k"]["all"]["other"]["f1"], ".3f", TV, base + "OUTSIDE SD, vcfbub -a 10000", f + f" builds.p98-k311.{l}.a10k.all.other.f1")
for l in ("r22", "r5", "r17"):
    N(E2[l]["a10k"]["all"]["sd"]["recall"], ".3f", "recall (truvari)", f"E2 {LOC[l]} released p98-k311, in-SD recall, a10k (about half of SD truth variants match no call)", f + f" builds.p98-k311.{l}.a10k.all.sd.recall")
N(E2["r16"]["a10k"]["all"]["sd"]["recall"], ".3f", "recall (truvari)", "E2 16p11.2 released p98-k311 in-SD recall after vcfbub -a 10000 (vcfbub trap)", f + " builds.p98-k311.r16.a10k.all.sd.recall")

# ---------------- E1: path-walk on the monolithic Tier 4 graph (tier4_hard_n6_*_repe1.json) ----------------
def t4(pgg, key): return J(T4 + f"tier4_hard_n6_{pgg}_repe1.json")["graphs"][key]
for pgg in ("p98", "p98k311", "p95k79"):
    src = T4 + f"tier4_hard_n6_{pgg}_repe1.json"
    b = f"E1 22q11.2, Tier 4 6-haplotype PGGB {pgg}, in-SD, truvari, assembly truth, "
    N(t4(pgg, "r22.mono")["truth_a10k"]["all"]["sd"]["f1"], ".3f", TV, b + "vg deconstruct on MONOLITHIC graph", src + " graphs.r22.mono.truth_a10k.all.sd.f1")
    N(t4(pgg, "r22.mono")["truth_pathwalk"]["all"]["sd"]["f1"], ".3f", TV, b + "path-walk on monolithic graph", src + " graphs.r22.mono.truth_pathwalk.all.sd.f1")
    N(t4(pgg, "r22.windows0")["truth_a10k"]["all"]["sd"]["f1"], ".3f", TV, b + "vg deconstruct on CHUNKED graph (windows0)", src + " graphs.r22.windows0.truth_a10k.all.sd.f1")
src = T4 + "tier4_hard_n6_p98_repe1.json"
b = "E1 17q21.31, Tier 4 6-haplotype PGGB p98, in-SD, truvari, assembly truth, monolithic graph, "
N(t4("p98", "r17.mono")["truth_a10k"]["all"]["sd"]["f1"], ".3f", TV, b + "vg deconstruct", src + " graphs.r17.mono.truth_a10k.all.sd.f1")
N(t4("p98", "r17.mono")["truth_pathwalk"]["all"]["sd"]["f1"], ".3f", TV, b + "plain path-walk (loses)", src + " graphs.r17.mono.truth_pathwalk.all.sd.f1")
N(t4("p98", "r17.mono")["truth_pathwalk_refill"]["all"]["sd"]["f1"], ".3f", TV, b + "path-walk --refill-ends", src + " graphs.r17.mono.truth_pathwalk_refill.all.sd.f1")
N(t4("p98", "r17.windows0")["truth_a10k"]["all"]["sd"]["f1"], ".3f", TV, b.replace("monolithic", "CHUNKED") + "vg deconstruct", src + " graphs.r17.windows0.truth_a10k.all.sd.f1")

# ---------------- E1b / validation: path-walk on the released graph (frontier_e1b_rep1/rep2) ----------------
for rep, note in (("rep1", "before inversion fix"), ("rep2", "after inversion fix")):
    f = FR + f"frontier_e1b_{rep}.json"
    L = J(f)["loci"]
    b = f"E1b 22q11.2 released p98-k311 graph re-called by path-walk ({note}), in-SD recall, truvari, 3 samples/6 hap, in the graph, "
    if rep == "rep1":
        N(L["r22"]["released_vcf_a10k"]["all"]["sd"]["recall"], ".2f", "recall (truvari)", b.split(" re-called")[0] + " released VCF a10k in-SD recall (baseline)", f + " loci.r22.released_vcf_a10k.all.sd.recall")
    N(L["r22"]["pathwalk"]["all"]["sd"]["recall"], ".3f", "recall (truvari)", b + "path-walk", f + " loci.r22.pathwalk.all.sd.recall")
    N(L["r22"]["pathwalk"]["all"]["sd"]["f1"], ".3f", TV, b.replace("recall", "F1") + "path-walk", f + " loci.r22.pathwalk.all.sd.f1")
    g = L["r5"]["genes"]
    for m in ("pathwalk", "released_a10k"):
        if rep == "rep2" and m != "pathwalk":
            continue
        N(g[m]["SMN2"]["tp_base"], "d", "truth variants found", f"E1b SMN2, {m}, out of {g[m]['SMN2']['tp_base'] + g[m]['SMN2']['fn']} truth variants ({note})", f + f" loci.r5.genes.{m}.SMN2.tp_base (+fn)")
    N(L["r17"]["pathwalk_refill"]["all"]["sd"]["f1"], ".3f", TV, f"E1b 17q21.31 released graph, path-walk --refill-ends in-SD F1 ({note})", f + " loci.r17.pathwalk_refill.all.sd.f1")
    N(L["r17"]["pathwalk_refill"]["all"]["sd"]["recall"], ".3f", "recall (truvari)", f"E1b 17q21.31 released graph, path-walk --refill-ends in-SD recall ({note})", f + " loci.r17.pathwalk_refill.all.sd.recall")
e1b1, e1b2 = J(FR + "frontier_e1b_rep1.json")["loci"], J(FR + "frontier_e1b_rep2.json")["loci"]
smn = lambda L, m: (L["r5"]["genes"][m]["SMN2"]["tp_base"], L["r5"]["genes"][m]["SMN2"]["tp_base"] + L["r5"]["genes"][m]["SMN2"]["fn"])

# ---------------- planted variants (frontier_plant_rep1.json) ----------------
f = FR + "frontier_plant_rep1.json"
P = J(f)["callers"]
for cn, cl in (("pathwalk", "path-walk"), ("vg_deconstruct_a10k", "vg deconstruct (vcfbub -a 10000)")):
    for k in ("right_copy", "wrong_copy", "missed"):
        N(P[cn]["all"][k], "d", "of 500 planted variants", f"planted paralog-specific variants, 22q11.2 monolithic p98 graph, {cl}: {k}", f + f" callers.{cn}.all.{k}")

# ---------------- held-out PanGenie, REGION READS ONLY, truvari (frontier_heldout_*.json) ----------------
def ho(run, s, p, part="sd"): return J(FR + f"frontier_heldout_{run}.json")["samples"][s][p]["score"]["all"][part]
for run, s, lab in (("repmm1", "HG00733", "HG00733 held out, fairness rerun (no missing-haplotype filter)"),
                    ("reploo3", "HG00673", "HG00673 held out, leave-3-out build"),
                    ("reploo3", "HG00733", "HG00733 replicate on new graph, leave-3-out build")):
    for p in ("pathwalk", "deconstruct"):
        N(ho(run, s, p)["f1"], ".3f", TV, f"held-out PanGenie, in-SD, {lab}, {p} panel, REGION READS ONLY (not whole-genome)", FR + f"frontier_heldout_{run}.json samples.{s}.{p}.score.all.sd.f1")
for p in ("pathwalk", "deconstruct"):
    h = ho("reploo3c", "HG002", p)
    N(h["tp_base"], "d", "of %d SD truth variants" % (h["tp_base"] + h["fn"]), f"held-out HG002 vs GIAB Q100 v5.0q, {p} panel, region reads only (unplaced reads dropped, post hoc), found", FR + f"frontier_heldout_reploo3c.json samples.HG002.{p}.score.all.sd.tp_base (+fn)")
    N(h["fp"], "d", "false calls", f"held-out HG002 vs GIAB Q100, {p} panel, in-SD false positives (truvari fp)", FR + f"frontier_heldout_reploo3c.json samples.HG002.{p}.score.all.sd.fp")
    N(h["f1"], ".3f", TV, f"held-out HG002 vs GIAB Q100, {p} panel, in-SD F1, region reads only", FR + f"frontier_heldout_reploo3c.json samples.HG002.{p}.score.all.sd.f1")
for s_ in ("HG002", "HG00733", "HG00673"):
    for p in ("pathwalk", "deconstruct"):
        N(J(FR + "frontier_heldout_reploo3c.json")["samples"][s_][p]["score"]["all"]["genotype"]["sd"]["gt_match"], ",d", "genotype-correct SD calls", f"held-out {s_}, {p} panel, in-SD genotype-exact calls, region reads only (write-up: 368/359 HG002, 1,355/1,264 HG00733, 1,541/1,351 HG00673)", FR + f"frontier_heldout_reploo3c.json samples.{s_}.{p}.score.all.genotype.sd.gt_match")
for run in ("reploo3", "reploo3b"):
    N(ho(run, "HG002", "pathwalk")["f1"] - ho(run, "HG002", "deconstruct")["f1"], "+.3f", TV, f"held-out HG002 vs GIAB, in-SD F1 gain with the EARLIER read set ({run}; pre-post-hoc, includes unplaced reads); write-up quotes -0.006 / +0.002", FR + f"frontier_heldout_{run}.json samples.HG002.*.score.all.sd.f1 pathwalk minus deconstruct")

N(J(FR + "frontier_heldout_reploo3.json")["panel_haplotypes"], "d", "haplotypes", "bookkeeping: panel_haplotypes recorded in the leave-3-out run (actual panel: see next row)", FR + "frontier_heldout_reploo3.json panel_haplotypes")
N(J(FR + "frontier_heldout_reploo3.json")["panels"]["pathwalk"]["haplotypes"], "d", "haplotypes", "bookkeeping: panels.pathwalk.haplotypes in the same run (the real panel size)", FR + "frontier_heldout_reploo3.json panels.pathwalk.haplotypes")

# ---------------- realistic tests ----------------
def gains(d, key="vcfeval"):
    # sorted by sample: the bootstrap is order-dependent and realistic.analyse uses sorted order
    return {s: round(x["pathwalk"][key]["sd"]["f1"] - x["deconstruct"][key]["sd"]["f1"], 5) for s, x in sorted(d["samples"].items())}


def realistic(tag, f, r3, r3truth, n_new):
    d = J(f); G = gains(d); a = d["analysis"]
    g = list(G.values()); ci = RZ.bootstrap_ci(g)
    for s in sorted(G, key=lambda s: -G[s]):
        N(G[s], "+.3f", VE, f"{tag}: per-person in-SD gain (path-walk minus deconstruct panel), {s}" + (f" [rule-3 person vs {r3truth}]" if s == r3 else ""), f + f" computed: samples.{s}.pathwalk.vcfeval.sd.f1 - samples.{s}.deconstruct.vcfeval.sd.f1")
    N(med(g), "+.3f", VE, f"{tag}: median per-person in-SD gain, {len(g)} people (kill rule 1: < 0.01)", f + " computed: median of per-sample sd gain")
    N(statistics.mean(g), "+.3f", VE, f"{tag}: mean per-person in-SD gain, {len(g)} people", f + " computed: mean of per-sample sd gain")
    N(ci[0], "+.3f", VE, f"{tag}: lower 95% bootstrap bound of mean gain (10,000 resamples of people, seed 20261130; rule 2: includes 0 kills)", f + " computed: realistic.bootstrap_ci")
    N(ci[1], "+.3f", VE, f"{tag}: upper 95% bootstrap bound of mean gain", f + " computed: realistic.bootstrap_ci")
    N(sum(x > 0 for x in g), "d", f"people of {len(g)}", f"{tag}: people with positive in-SD gain", f + " computed: count gain>0")
    ng = [G[s] for s in G if s != r3]
    cng = RZ.bootstrap_ci(ng)
    N(med(ng), "+.3f", VE, f"{tag}: sensitivity, median gain without {r3} (not the verdict)", f + " computed")
    N(cng[0], "+.3f", VE, f"{tag}: sensitivity, lower bootstrap bound without {r3}", f + " computed")
    N(cng[1], "+.3f", VE, f"{tag}: sensitivity, upper bootstrap bound without {r3}", f + " computed")
    v = RZ.verdict(g, G[r3], r3, r3truth, n_new)
    ok = (v["claim"] == a["verdict"]["claim"] and all(v[k]["killed"] == a["verdict"][k]["killed"] for k in ("1_median", "2_bootstrap_ci", "3_hg002"))
          and abs(med(g) - a["median_gain"]) < 1e-5 and ci == a["bootstrap_ci95_mean"])
    CHECKS.append((f"{tag}: recomputed verdict '{v['claim']}' matches JSON analysis.verdict '{a['verdict']['claim']}', median and CI", None, None, ok))
    return d, G


f1_ = FR + "frontier_realistic_combined.json"
d1, G1 = realistic("realistic test 1 (pre-registered, whole-genome reads, standard index, 11 people)", f1_, "HG002", "GIAB Q100 v5.0q", None)
N(1 if RZ.verdict(list(G1.values()), G1["HG002"])["claim"] == "dropped" else 0, "d", "1 = dropped", "realistic test 1 verdict: claim dropped (kill rules 2 and 3 fire; recomputed with realistic.verdict)", f1_ + " computed; JSON analysis.verdict.claim")
tc = d1["analysis"]["transfer_check"]["people"]["HG002"]
for p in ("deconstruct", "pathwalk"):
    N(tc[p]["region_only"], ".3f", "recall (truvari)", f"test 1 transfer check, HG002 {p} in-SD recall with REGION reads (heldout reploo3c)", f1_ + f" analysis.transfer_check.people.HG002.{p}.region_only")
    N(tc[p]["whole_genome"], ".3f", "recall (truvari)", f"test 1 transfer check, HG002 {p} in-SD recall with WHOLE-GENOME recruited reads", f1_ + f" analysis.transfer_check.people.HG002.{p}.whole_genome")

f2_ = FR + "frontier_realistic_rept2.json"
d2, G2 = realistic("realistic test 2 (pre-registered, masked index, 10 new people + NA12878)", f2_, "NA12878", "GIAB HG001 v4.2.1", 10)
S2 = d2["samples"]
loss = [S2[s]["deconstruct"]["vcfeval"]["other"]["f1"] - S2[s]["pathwalk"]["vcfeval"]["other"]["f1"] for s in S2]
N(min(loss), ".3f", VE, "test 2: smallest OUTSIDE-SD F1 loss of path-walk vs standard panel across 11 people (positive = path-walk worse)", f2_ + " computed: deconstruct minus pathwalk samples.*.vcfeval.other.f1")
N(max(loss), ".3f", VE, "test 2: largest OUTSIDE-SD F1 loss of path-walk vs standard panel across 11 people", f2_ + " computed")
N(sum(x > 0 for x in loss), "d", "people of 11", "test 2: people for whom path-walk is worse outside SDs", f2_ + " computed")
n = S2["NA12878"]
N(n["pathwalk"]["vcfeval"]["sd"]["tp_base"] + n["pathwalk"]["vcfeval"]["sd"]["fn"], "d", "truth records", "test 2: NA12878 in-SD truth records (GIAB HG001 v4.2.1, small variants only, 326 kb of SD sequence)", f2_ + " samples.NA12878.pathwalk.vcfeval.sd.tp_base + fn")
N(n["deconstruct"]["vcfeval"]["sd"]["fp"], "d", "false positives", "test 2: NA12878 in-SD false positives, standard panel", f2_ + " samples.NA12878.deconstruct.vcfeval.sd.fp")
N(n["pathwalk"]["vcfeval"]["sd"]["fp"], "d", "false positives", "test 2: NA12878 in-SD false positives, path-walk panel", f2_ + " samples.NA12878.pathwalk.vcfeval.sd.fp")
for p in ("deconstruct", "pathwalk"):
    N(n[p]["vcfeval"]["sd"]["recall"], ".3f", "recall (vcfeval)", f"test 2: NA12878 in-SD recall, {p} panel", f2_ + f" samples.NA12878.{p}.vcfeval.sd.recall")
conc = [S2[s]["deconstruct"]["score"]["all"]["genotype"]["other"]["concordance"] for s in S2]
N(min(conc), ".3f", "GT concordance (truvari)", "test 2 QC: outside-SD genotype concordance, standard panel, minimum over 11 people (gate 0.95)", f2_ + " samples.*.deconstruct.score.all.genotype.other.concordance")
N(max(conc), ".3f", "GT concordance (truvari)", "test 2 QC: outside-SD genotype concordance, standard panel, maximum over 11 people", f2_ + " same")
ik = d2["index"]
for p in ("deconstruct", "pathwalk"):
    N(ik[p]["unique_kmers"]["masked_index"]["unique_kmers"], ",d", "k-mers", f"test 2 index, {p} panel: unique k-mers, masked index (first-test index: {ik[p]['unique_kmers']['first_test_index_chr22_plus_partners']['unique_kmers']:,})", f2_ + f" index.{p}.unique_kmers.masked_index.unique_kmers")

# ---------------- diagnose (k-mer coverage peaks) ----------------
D = {r: J(FR + f"frontier_diagnose_{r}.json")["people"] for r in ("rep1", "rep2", "rep3")}
cpeak = {}   # arm C (recruited reads, first-test index): peak per person, rep1 else rep3
for s, p in D["rep1"].items():
    pk = p["arms"]["C"]["deconstruct"].get("kmer_abundance_peak") or D["rep3"].get(s, {}).get("arms", {}).get("C", {}).get("deconstruct", {}).get("kmer_abundance_peak")
    cpeak[s] = (pk, "rep1" if p["arms"]["C"]["deconstruct"].get("kmer_abundance_peak") else "rep3")
rep1_peaks = {s: p["arms"]["C"]["deconstruct"].get("kmer_abundance_peak") for s, p in D["rep1"].items()}
src = FR + "frontier_diagnose_rep1.json"
N(sum(v == 1 for v in rep1_peaks.values()), "d", "people", "diagnose arm C (recruited reads, first-test chr22 index): people with PanGenie k-mer coverage peak = 1, among those with a log in rep1 (write-up: 5)", src + " people.*.arms.C.deconstruct.kmer_abundance_peak")
N(sum(v is not None and v > 1 for v in rep1_peaks.values()), "d", "people", "diagnose arm C rep1: people with peak > 1 (25-26)", src + " same")
N(min(v for v in rep1_peaks.values() if v and v > 1), "d", "k-mer coverage", "diagnose arm C rep1: lowest peak among people with peak > 1", src + " same")
N(max(v for v in rep1_peaks.values() if v and v > 1), "d", "k-mer coverage", "diagnose arm C rep1: highest peak among people with peak > 1", src + " same")
N(sum(v is None for v in rep1_peaks.values()), "d", "people", "diagnose arm C rep1: people with NO log (peak null)", src + " same")
N(sum(v[0] == 1 for v in cpeak.values()), "d", "people of 11", "diagnose arm C, rep1 plus rep3 (re-streamed reads for the 4 no-log people): people with peak = 1 (NOT stated in write-ups; they say 5)", FR + "frontier_diagnose_rep1.json + rep3.json arms.C")
for arm, lab in (("A", "REGION reads, first-test index"), ("CM", "recruited reads, MASKED index (the fix)"), ("AM", "region reads, masked index (control)"), ("Cc", "recruited reads, first index + PanGenie -c (rejected)")):
    vals = [p["arms"][arm]["deconstruct"]["kmer_abundance_peak"] for r in ("rep2", "rep3") for p in D[r].values() if arm in p["arms"]]
    conc = [p["arms"][arm]["deconstruct"]["truvari_other_gt_concordance"] for r in ("rep2", "rep3") for p in D[r].values() if arm in p["arms"]]
    N(min(vals), "d", "k-mer coverage", f"diagnose {arm} ({lab}): minimum PanGenie k-mer coverage peak, rep2+rep3 people", FR + "frontier_diagnose_rep2.json,rep3.json people.*.arms." + arm)
    N(max(vals), "d", "k-mer coverage", f"diagnose {arm} ({lab}): maximum peak", FR + "frontier_diagnose_rep2.json,rep3.json")
    N(min(conc), ".3f", "GT concordance (truvari)", f"diagnose {arm} ({lab}): min outside-SD GT concordance, standard panel, truvari", FR + "frontier_diagnose_rep2.json,rep3.json")
    N(max(conc), ".3f", "GT concordance (truvari)", f"diagnose {arm} ({lab}): max outside-SD GT concordance", FR + "frontier_diagnose_rep2.json,rep3.json")
c1 = [p["arms"]["C"]["deconstruct"]["truvari_other_gt_concordance"] for p in D["rep1"].values()]
N(min(c1), ".3f", "GT concordance (truvari)", "diagnose C (first test, recruited reads): min outside-SD GT concordance, standard panel, 11 people", src)
N(max(c1), ".3f", "GT concordance (truvari)", "diagnose C: max outside-SD GT concordance, 11 people", src)
dev = {}
for r in ("rep2", "rep3"):
    for s, p in D[r].items():
        dev[s] = p["arms"]
for arm, lab in (("CM", "masked index, recruited reads (the chosen fix)"), ("Cc", "first index + -c"), ("C", "first-test index, recruited reads"), ("A", "region reads")):
    gs = {s: a[arm]["pathwalk"]["vcfeval_sd_f1"] - a[arm]["deconstruct"]["vcfeval_sd_f1"] for s, a in dev.items() if arm in a}
    sub = {s: v for s, v in gs.items() if s in D["rep2"]}   # the 7 fix-search people
    N(med(list(sub.values())), "+.3f", VE, f"diagnose DEVELOPMENT data, arm {arm} ({lab}): median in-SD gain over the 7 fix-search people (not a verdict; numbers visible when the fix was chosen)", FR + "frontier_diagnose_rep2.json people.*.arms." + arm + ".*.vcfeval_sd_f1")
    if arm == "CM":
        N(med(list(gs.values())), "+.3f", VE, "diagnose DEVELOPMENT, arm CM: median in-SD gain over all 11 people (rep2+rep3)", FR + "frontier_diagnose_rep2.json,rep3.json")
        N(sum(v > 0 for v in gs.values()), "d", "people of 11", "diagnose DEVELOPMENT, arm CM: people with positive gain (HG002 the loss)", FR + "frontier_diagnose_rep2.json,rep3.json")
        ci = RZ.bootstrap_ci(list(gs.values())); N(ci[0], "+.3f", VE, "diagnose DEVELOPMENT, arm CM, 11 people: lower bootstrap bound of mean", "computed"); N(ci[1], "+.3f", VE, "diagnose DEVELOPMENT, arm CM, 11 people: upper bootstrap bound of mean", "computed")
ga = {s: p["arms"]["A"]["pathwalk"]["vcfeval_sd_f1"] - p["arms"]["A"]["deconstruct"]["vcfeval_sd_f1"] for s, p in D["rep1"].items()}
N(med(list(ga.values())), "+.3f", VE, "diagnose POST HOC, arm A (region reads, first-test index), 11 people: median in-SD gain", src + " people.*.arms.A.*.vcfeval_sd_f1")
N(sum(v > 0 for v in ga.values()), "d", "people of 11", "diagnose POST HOC arm A: people with positive gain", src)
N(ga["HG002"], "+.3f", VE, "diagnose POST HOC arm A: HG002 gain vs GIAB Q100", src)
ny = [(p["nygc_vs_truth"] or {}) for p in D["rep1"].values() if p.get("nygc_vs_truth")]
N(min(x["other"] for x in ny), ".3f", VE, "diagnose truth check: NYGC 30x GATK calls vs assembly truth, OUTSIDE SD, minimum over people with a check", src + " people.*.nygc_vs_truth.other")
N(max(x["other"] for x in ny), ".3f", VE, "diagnose truth check: NYGC calls vs assembly truth, OUTSIDE SD, maximum", src)
N(min(x["sd"] for x in ny), ".3f", VE, "diagnose truth check: NYGC calls vs assembly truth, IN-SD, minimum", src + " people.*.nygc_vs_truth.sd")
N(max(x["sd"] for x in ny), ".3f", VE, "diagnose truth check: NYGC calls vs assembly truth, IN-SD, maximum", src)
# Added 2026-12-13 (Reviewer A finding 3): released calls as shipped (every record, no vcfbub), in-SD recall.
for _l in ("r22", "r5", "r17"):
    N(E2[_l]["released"]["all"]["sd"]["recall"], ".3f", "recall (truvari)", f"E2 {LOC[_l]} released p98-k311, in-SD recall, every record (no vcfbub), as shipped", FR + f"frontier_e2_rep1.json builds.p98-k311.{_l}.released.all.sd.recall")

# ---------------- write-up claims vs computed (typed claims, to catch mismatches) ----------------
check("E2 22q11.2 in-SD a10k (write-up 0.647/0.65)", E2["r22"]["a10k"]["all"]["sd"]["f1"], 0.647, 0.0006)
check("E2 SMN in-SD a10k (0.638/0.64)", E2["r5"]["a10k"]["all"]["sd"]["f1"], 0.638)
check("E2 17q21.31 in-SD a10k (0.710)", E2["r17"]["a10k"]["all"]["sd"]["f1"], 0.710)
check("E2 7q11.23 in-SD a10k (0.895)", E2["r7"]["a10k"]["all"]["sd"]["f1"], 0.895)
check("E2 16p11.2 in-SD a10k (0.255)", E2["r16"]["a10k"]["all"]["sd"]["f1"], 0.255)
check("E2 16p11.2 in-SD released (0.819)", E2["r16"]["released"]["all"]["sd"]["f1"], 0.819)
check("E1 22q11.2 mono deconstruct in-SD (0.868)", t4("p98", "r22.mono")["truth_a10k"]["all"]["sd"]["f1"], 0.868)
check("E1 22q11.2 mono path-walk in-SD (0.942)", t4("p98", "r22.mono")["truth_pathwalk"]["all"]["sd"]["f1"], 0.942)
check("E1 22q11.2 chunked in-SD (0.946)", t4("p98", "r22.windows0")["truth_a10k"]["all"]["sd"]["f1"], 0.946)
check("E1 17q21.31 refill (0.976)", t4("p98", "r17.mono")["truth_pathwalk_refill"]["all"]["sd"]["f1"], 0.976)
check("E1b rep1 recall released a10k (0.51)", e1b1["r22"]["released_vcf_a10k"]["all"]["sd"]["recall"], 0.51, 0.006)
check("E1b rep1 path-walk recall (0.94)", e1b1["r22"]["pathwalk"]["all"]["sd"]["recall"], 0.94, 0.0006)
check("E1b rep2 path-walk recall (0.985)", e1b2["r22"]["pathwalk"]["all"]["sd"]["recall"], 0.985, 0.0006)
check("E1b rep2 SMN2 found (65)", smn(e1b2, "pathwalk")[0], 65, 0)
check("E1b rep2 SMN2 truth total (65)", smn(e1b2, "pathwalk")[1], 65, 0)
check("planted path-walk right copy (490)", P["pathwalk"]["all"]["right_copy"], 490, 0)
check("planted deconstruct right copy (428)", P["vg_deconstruct_a10k"]["all"]["right_copy"], 428, 0)
check("planted deconstruct wrong copy (54)", P["vg_deconstruct_a10k"]["all"]["wrong_copy"], 54, 0)
check("planted deconstruct missed (18)", P["vg_deconstruct_a10k"]["all"]["missed"], 18, 0)
for lab, run, s, w in (("HG00733 pw", "repmm1", "HG00733", 0.947), ("HG00673 pw", "reploo3", "HG00673", 0.942), ("HG00733 replicate pw", "reploo3", "HG00733", 0.951)):
    check(f"held-out {lab} (write-up {w})", ho(run, s, "pathwalk")["f1"], w)
for lab, run, s, w in (("HG00733 dec", "repmm1", "HG00733", 0.914), ("HG00673 dec", "reploo3", "HG00673", 0.909), ("HG00733 replicate dec", "reploo3", "HG00733", 0.917)):
    check(f"held-out {lab} (write-up {w})", ho(run, s, "deconstruct")["f1"], w)
check("held-out HG002 path-walk found (382)", ho("reploo3c", "HG002", "pathwalk")["tp_base"], 382, 0)
check("held-out HG002 deconstruct found (379)", ho("reploo3c", "HG002", "deconstruct")["tp_base"], 379, 0)
check("held-out HG002 SD truth total (399)", ho("reploo3c", "HG002", "pathwalk")["tp_base"] + ho("reploo3c", "HG002", "pathwalk")["fn"], 399, 0)
check("held-out HG002 false calls path-walk (10)", ho("reploo3c", "HG002", "pathwalk")["fp"], 10, 0)
check("held-out HG002 false calls deconstruct (20)", ho("reploo3c", "HG002", "deconstruct")["fp"], 20, 0)
check("test 1 median (+0.037; JSON 0.0366)", med(list(G1.values())), 0.037, 0.0005)
check("test 1 HG002 (-0.091)", G1["HG002"], -0.091, 0.0005)
check("test 1 CI low (-0.022)", RZ.bootstrap_ci(list(G1.values()))[0], -0.022, 0.0005)
check("test 1 CI high (+0.047)", RZ.bootstrap_ci(list(G1.values()))[1], 0.047, 0.0005)
check("test 2 median (+0.060)", med(list(G2.values())), 0.060, 0.0006)
check("test 2 CI low (0.038)", RZ.bootstrap_ci(list(G2.values()))[0], 0.038, 0.0005)
check("test 2 CI high (0.080)", RZ.bootstrap_ci(list(G2.values()))[1], 0.080, 0.0005)
check("test 2 NA12878 (+0.011)", G2["NA12878"], 0.011, 0.0005)
check("test 2 positive people (11)", sum(v > 0 for v in G2.values()), 11, 0)
check("test 2 outside-SD loss min (0.004)", min(loss), 0.004, 0.0006)
check("test 2 outside-SD loss max (0.022)", max(loss), 0.022, 0.0006)
check("test 2 NA12878 truth records (521)", n["pathwalk"]["vcfeval"]["sd"]["tp_base"] + n["pathwalk"]["vcfeval"]["sd"]["fn"], 521, 0)
check("dev CM 11-person median (+0.082)", med([a["CM"]["pathwalk"]["vcfeval_sd_f1"] - a["CM"]["deconstruct"]["vcfeval_sd_f1"] for a in dev.values()]), 0.082, 0.0006)
check("diag arm-C rep1 peak=1 count (5)", sum(v == 1 for v in rep1_peaks.values()), 5, 0)
check("diag CM peak range low (25)", min(p["arms"]["CM"]["deconstruct"]["kmer_abundance_peak"] for r in ("rep2", "rep3") for p in D[r].values()), 25, 0)
check("diag Cc peak range max (156)", max(p["arms"]["Cc"]["deconstruct"]["kmer_abundance_peak"] for p in D["rep2"].values()), 156, 0)

# ---------------- print ----------------
print("| N-id | value | unit | what it is | source (file + JSON key path, or computation) |\n|---|---|---|---|---|")
for r in ROWS:
    print("| " + " | ".join(x.replace("|", "/") for x in r) + " |")
print("\n## Checks: computed vs the number typed in the write-up\n\n| check | computed | write-up | ok |\n|---|---|---|---|")
for lab, c, w, ok in CHECKS:
    print(f"| {lab} | {'' if c is None else round(c, 4)} | {'' if w is None else w} | {'OK' if ok else 'MISMATCH'} |")
print("\n## SHA-256 of files read\n\n| file | sha256 |\n|---|---|")
for p, (_, h) in sorted(_cache.items()):
    print(f"| {p} | {h} |")
print(f"\n{len(ROWS)} N-ids; {sum(not c[3] for c in CHECKS)} check mismatches.")
