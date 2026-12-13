#!/usr/bin/env python3
"""Build the two summary figures shown in README.md, with source data and legends.

Every plotted number is read from the committed result files:
  docs/results/tier1_controls.json                         Fig. 1a-b
  docs/results/tier4_runs/tier4_arm_n*_p90_rep1.json       Fig. 1c-d
  docs/results/tier4_runs/tier4_cuts_n6_*_rep{1,2}.json    Fig. 2a
  docs/results/tier4_runs/tier4_hard_n6_*_repe1.json       Fig. 2b
  docs/results/frontier_runs/frontier_realistic_rept2.json Fig. 2c-d

Outputs go to docs/figures/: figure-N.{png,svg}, source-data/figN<panel>.csv and
README.md (the generated legends). Output is byte-stable across runs.

    python3 scripts/make_readme_figures.py
"""
import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
DOCS = ROOT / "docs"
OUT = DOCS / "figures"
RES = DOCS / "results"
SRC = OUT / "source-data"

MM = 1 / 25.4
WIDTH = 183 * MM  # double-column width

# Okabe-Ito colours, same entity -> colour map as scripts/make_paper_figures.py
C = {
    "mono": "#222222", "windows": "#56B4E9", "windows0": "#0072B2",
    "hotspots300": "#D55E00", "hotspots50": "#CC79A7", "hotspots1m": "#D55E00",
    "windows1m": "#009E73", "shift": "#E69F00", "random": "#999999",
    "sdsplit": "#CC79A7", "ctrl": "#E69F00", "pathwalk": "#009E73",
    "refill": "#56B4E9", "limit": "#B22222",
}

ARM_MB = 31.0  # chr21:15-46 Mb, the Tier 4 arm (docs/tiers/TIER4.md)
RUNNER_GB = 16  # memory of a standard GitHub runner


def theme():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size": 6, "axes.labelsize": 6, "xtick.labelsize": 5.5, "ytick.labelsize": 5.5,
        "legend.fontsize": 5.5, "axes.linewidth": 0.5, "xtick.major.width": 0.5,
        "ytick.major.width": 0.5, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#333333",
        "legend.frameon": False, "legend.handlelength": 1.2, "legend.borderaxespad": 0.2,
        "svg.fonttype": "none", "svg.hashsalt": "readme-figures",
        "lines.linewidth": 0.8, "patch.linewidth": 0.4,
        "savefig.dpi": 300, "pdf.fonttype": 42,
    })


def load(rel):
    return json.load(open(RES / rel))


def letter(ax, s, x=-0.16):
    ax.text(x, 1.06, s, transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom", ha="left")


def write_csv(name, header, rows):
    with open(SRC / name, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def save(fig, stem):
    fig.savefig(OUT / f"{stem}.png", dpi=300, metadata={"Software": None})
    fig.savefig(OUT / f"{stem}.svg", metadata={"Date": None, "Creator": None})
    plt.close(fig)
    svg = (OUT / f"{stem}.svg").read_text()
    (OUT / f"{stem}.svg").write_text("\n".join(line.rstrip() for line in svg.splitlines()) + "\n")


def spread(values, width=0.32):
    """Deterministic horizontal offsets: rank order spread evenly over +-width."""
    order = sorted(range(len(values)), key=lambda i: values[i])
    n = len(values)
    off = [0.0] * n
    for rank, i in enumerate(order):
        off[i] = -width + 2 * width * rank / (n - 1) if n > 1 else 0.0
    return off


# ----------------------------------------------------------------- Figure 1
def figure1():
    t1 = load("tier1_controls.json")
    reps = t1["replicates"]
    layouts = [("windows", "windows\n(50 kb overlap)"), ("windows0", "windows0"),
               ("hotspots300", "hotspots300"), ("hotspots50", "hotspots50")]
    rows_a = []
    for rep in ("rep1", "rep2", "rep3"):
        for g, _ in layouts:
            v = reps[rep][g]
            rows_a.append([g, rep, len(v["cuts"]), v["excess_bp"], v["truvari_f1"]])
    for g in ("shift50", "shift100"):
        v = reps["rep1"][g]
        rows_a.append([g, "rep1", len(v["cuts"]), v["excess_bp"], v["truvari_f1"]])
    rand = sorted(k for k in reps["rep1"] if k.startswith("random_"))
    for g in rand:
        v = reps["rep1"][g]
        rows_a.append([g, "rep1", len(v["cuts"]), v["excess_bp"], v["truvari_f1"]])
    write_csv("fig1ab_tier1_seams.csv",
              ["layout", "replicate", "cuts", "extra_node_bp_vs_monolithic", "truvari_f1_vs_monolithic"], rows_a)

    arms = {}
    for f in sorted((RES / "tier4_runs").glob("tier4_arm_n*_p90_rep1.json")):
        d = json.load(open(f))
        arms[d["n_haplotypes"]] = d
    ns = sorted(arms)
    rows_c = []
    for n in ns:
        for g, v in sorted(arms[n]["graphs"].items()):
            c = v["cost"]
            ok = not v["missing"] and c["cpu_s"] > 0
            rows_c.append([n, g.split(".", 1)[1], v["chunks"], "yes" if ok else "no",
                           c["cpu_s"] if ok else "", round(c["cpu_s"] / ARM_MB / n, 1) if ok else "",
                           c["max_wall_s"] if ok else "", c["max_peak_rss_mb"] if ok else ""])
    write_csv("fig1cd_tier4_arm_cost.csv",
              ["haplotypes", "graph", "builds", "finished", "cpu_s", "cpu_s_per_mb_per_haplotype",
               "longest_build_wall_s", "largest_build_peak_rss_mb"], rows_c)

    fig = plt.figure(figsize=(WIDTH, 112 * MM))
    gs = fig.add_gridspec(2, 2, left=0.075, right=0.985, top=0.93, bottom=0.12, hspace=0.62, wspace=0.26)

    # (a) extra node sequence, symlog
    cats = layouts + [("shift", "shifted\n(50, 100 kb)"), ("random", "20 random\ncut sets")]
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    for ax, key in ((ax_a, "excess_bp"), (ax_b, "truvari_f1")):
        for x, (g, _) in enumerate(cats):
            if g in dict(layouts):
                vals = [reps[r][g][key] for r in ("rep1", "rep2", "rep3")]
                col = C[g]
            elif g == "shift":
                vals = [reps["rep1"][s][key] for s in ("shift50", "shift100")]
                col = C["shift"]
            else:
                vals = [reps["rep1"][r][key] for r in rand]
                col = C["random"]
            off = spread(vals, 0.30 if len(vals) > 3 else 0.12)
            ax.scatter([x + o for o in off], vals, s=9, color=col, edgecolor="white", linewidth=0.3, zorder=3)
            mean = sum(vals) / len(vals)
            ax.plot([x - 0.3, x + 0.3], [mean, mean], color="#333333", lw=0.7, zorder=4)
        ax.set_xticks(range(len(cats)))
        ax.set_xticklabels([lab for _, lab in cats])
        ax.set_xlim(-0.6, len(cats) - 0.4)
    ax_a.axhline(0, color="#999999", lw=0.5, zorder=1)
    ax_a.set_yscale("symlog", linthresh=100, linscale=1.0)
    ax_a.set_yticks([-100, 0, 100, 1000, 10000])
    ax_a.set_yticklabels(["-100", "0", "100", "1,000", "10,000"])
    ax_a.set_ylim(-200, 12000)
    ax_a.set_ylabel("Extra node sequence vs monolithic (bp)")
    letter(ax_a, "a", -0.13)

    mm = t1["monolithic_vs_monolithic_truvari_f1"]
    mm_mean = sum(mm.values()) / len(mm)
    ax_b.axhline(mm_mean, color="#555555", lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax_b.text(-0.5, mm_mean + 0.00008, "monolithic vs monolithic (mean)", ha="left", va="bottom",
              fontsize=5, color="#555555")
    ax_b.set_ylim(0.9955, 1.0003)
    ax_b.set_ylabel("Truvari F1 vs monolithic")
    letter(ax_b, "b", -0.13)

    # (c) CPU per Mb per haplotype, (d) peak memory
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])
    for g, lab, mk in (("arm.hotspots1m", "hotspots1m (29 chunks)", "o"), ("arm.windows1m", "windows1m (31 chunks)", "s")):
        st = g.split(".")[1]
        xs = [n for n in ns if g in arms[n]["graphs"]]
        ax_c.plot(xs, [arms[n]["graphs"][g]["cost"]["cpu_s"] / ARM_MB / n for n in xs], marker=mk, ms=3.5,
                  color=C[st], label=lab)
        ax_d.plot(xs, [arms[n]["graphs"][g]["cost"]["max_peak_rss_mb"] / 1000 for n in xs], marker=mk, ms=3.5,
                  color=C[st], label=lab)
    for ax, val in ((ax_c, lambda c, n: c["cpu_s"] / ARM_MB / n), (ax_d, lambda c, n: c["max_peak_rss_mb"] / 1000)):
        done = [n for n in ns if not arms[n]["graphs"]["arm.mono"]["missing"] and arms[n]["graphs"]["arm.mono"]["cost"]["cpu_s"] > 0]
        ax.scatter(done, [val(arms[n]["graphs"]["arm.mono"]["cost"], n) for n in done], marker="D", s=14,
                   color=C["mono"], zorder=4, label="monolithic")
        ax.set_xticks(ns)
        ax.set_xlabel("Haplotypes (N)")
        ax.set_xlim(0, 44)
    failed = [n for n in ns if n not in done]
    ax_d.scatter(failed, [RUNNER_GB] * len(failed), marker="x", s=16, color=C["mono"], linewidth=0.8, zorder=5,
                 label="monolithic, no result")
    ax_d.axhline(RUNNER_GB, color=C["limit"], lw=0.6, ls=(0, (3, 2)))
    ax_d.text(43.5, RUNNER_GB - 0.5, f"{RUNNER_GB} GB runner", ha="right", va="top", fontsize=5, color=C["limit"])
    ax_c.set_ylim(0, 90)
    ax_c.set_ylabel("CPU-seconds per Mb per haplotype")
    ax_c.legend(loc="lower right")
    ax_d.set_ylim(0, 18)
    ax_d.set_ylabel("Peak memory of largest build (GB)")
    ax_d.legend(loc="center right", bbox_to_anchor=(1.0, 0.5))
    letter(ax_c, "c", -0.13)
    letter(ax_d, "d", -0.13)
    save(fig, "figure-1")

    rr = [reps["rep1"][r] for r in rand]
    return {
        "rand_n": len(rand),
        "rand_bp": (min(v["excess_bp"] for v in rr), max(v["excess_bp"] for v in rr)),
        "rand_f1": (min(v["truvari_f1"] for v in rr), max(v["truvari_f1"] for v in rr)),
        "windows_bp": sorted({reps[r]["windows"]["excess_bp"] for r in ("rep1", "rep2", "rep3")}),
        "mm": mm, "mm_mean": mm_mean,
        "mono6": arms[6]["graphs"]["arm.mono"]["cost"], "failed": failed,
        "hs": {n: arms[n]["graphs"]["arm.hotspots1m"]["cost"] for n in ns},
        "region": t1["region"],
    }


# ----------------------------------------------------------------- Figure 2
def figure2():
    loci = [("r22", "22q11.2"), ("r17", "17q21.31")]
    cut_graphs = [("mono", "monolithic"), ("windows0", "windows0"), ("sdsplit", "sdsplit"), ("ctrl", "ctrl")]
    cuts = {(p, r): load(f"tier4_runs/tier4_cuts_n6_{p}_rep{r}.json") for p in ("p90", "p98") for r in (1, 2)}

    def sd_f1(graph):
        return graph["truth_a10k"]["all"]["sd"]["f1"]

    rows_a = []
    for reg, ln in loci:
        for p in ("p90", "p98"):
            for g, _ in cut_graphs:
                for r in (1, 2):
                    gg = cuts[(p, r)]["graphs"].get(f"{reg}.{g}")
                    ok = gg is not None and not gg["missing"]
                    rows_a.append([ln, p, g, r, sd_f1(gg) if ok else "",
                                   gg["truth_a10k"]["all"]["sd"]["recall"] if ok else "",
                                   gg["truth_a10k"]["all"]["sd"]["precision"] if ok else ""])
    write_csv("fig2a_tier5_cuts_in_sd.csv",
              ["locus", "pggb", "graph", "replicate", "in_sd_f1", "in_sd_recall", "in_sd_precision"], rows_a)

    settings = [("p98", "-p 98"), ("p98k311", "-p 98 -k 311"), ("p95k79", "-p 95 -k 79")]
    e1 = {s: load(f"tier4_runs/tier4_hard_n6_{s}_repe1.json") for s, _ in settings}
    callers = [("dec", "monolithic, vg deconstruct", C["mono"]),
               ("pw", "monolithic, path-walk", C["pathwalk"]),
               ("pwr", "monolithic, path-walk --refill-ends", C["refill"]),
               ("w0", "windows0, vg deconstruct", C["windows0"])]

    def e1_val(s, reg, caller):
        m = e1[s]["graphs"][f"{reg}.mono"]
        return {"dec": m["truth_a10k"], "pw": m["truth_pathwalk"], "pwr": m["truth_pathwalk_refill"],
                "w0": e1[s]["graphs"][f"{reg}.windows0"]["truth_a10k"]}[caller]["all"]["sd"]["f1"]

    rows_b = [[ln, s, k, e1_val(s, reg, k)] for reg, ln in loci for s, _ in settings for k, _, _ in callers]
    write_csv("fig2b_e1_callers_in_sd.csv", ["locus", "pggb", "graph_and_caller", "in_sd_f1"], rows_b)

    rt = load("frontier_runs/frontier_realistic_rept2.json")
    an = rt["analysis"]
    people = an["people"]
    dec = {p: an["in_sd_vcfeval"][p]["deconstruct"]["f1"] for p in people}
    pw = {p: an["in_sd_vcfeval"][p]["pathwalk"]["f1"] for p in people}
    gain = an["paired_in_sd_f1_gain"]
    for p in people:  # the stored gain must equal the stored F1 difference
        assert abs((pw[p] - dec[p]) - gain[p]) < 6e-4, p
    write_csv("fig2cd_realistic2_in_sd.csv",
              ["person", "in_sd_f1_standard_panel", "in_sd_f1_pathwalk_panel", "gain",
               "tp_base_standard", "fn_standard", "fp_standard", "tp_base_pathwalk", "fn_pathwalk", "fp_pathwalk"],
              [[p, dec[p], pw[p], gain[p]] + [an["in_sd_vcfeval"][p][k][m] for k in ("deconstruct", "pathwalk")
                                               for m in ("tp_base", "fn", "fp")] for p in people])

    fig = plt.figure(figsize=(WIDTH, 118 * MM))
    gs = fig.add_gridspec(2, 2, left=0.075, right=0.985, top=0.93, bottom=0.14, hspace=0.75, wspace=0.26,
                          width_ratios=[1, 1])

    # (a) Tier 4/5 graphs
    ax = fig.add_subplot(gs[0, 0])
    bw = 0.19
    groups = [(reg, ln, p) for reg, ln in loci for p in ("p90", "p98")]
    for gi, (reg, ln, p) in enumerate(groups):
        for k, (g, lab) in enumerate(cut_graphs):
            x = gi + (k - 1.5) * bw
            g1 = cuts[(p, 1)]["graphs"][f"{reg}.{g}"]
            ax.bar(x, sd_f1(g1), bw * 0.92, color=C[g], label=lab if gi == 0 else None)
            g2 = cuts[(p, 2)]["graphs"].get(f"{reg}.{g}")
            if g2 is not None and not g2["missing"]:
                ax.scatter(x, sd_f1(g2), s=6, facecolor="white", edgecolor="#222222", linewidth=0.5, zorder=4)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([f"-p {p[1:]}" for _, _, p in groups])
    for i, (_, ln) in enumerate(loci):
        ax.text(2 * i + 0.5, -0.2, ln, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6)
    ax.set_ylim(0, 1)
    ax.set_ylabel("In-SD F1 vs truth calls")
    h, lab = ax.get_legend_handles_labels()
    h.append(Line2D([], [], marker="o", ls="", ms=3, mfc="white", mec="#222222", mew=0.5))
    lab.append("replicate 2")
    ax.legend(h, lab, ncol=5, loc="lower left", bbox_to_anchor=(0, 1.0), columnspacing=0.8, handletextpad=0.4)
    letter(ax, "a", -0.13)

    # (b) E1 callers
    ax = fig.add_subplot(gs[0, 1])
    bw = 0.19
    groups_b = [(reg, ln, s, sl) for reg, ln in loci for s, sl in settings]
    for gi, (reg, ln, s, sl) in enumerate(groups_b):
        for k, (key, lab, col) in enumerate(callers):
            ax.bar(gi + (k - 1.5) * bw, e1_val(s, reg, key), bw * 0.92, color=col, label=lab if gi == 0 else None)
    ax.set_xticks(range(len(groups_b)))
    ax.set_xticklabels([sl.replace(" -k", "\n-k") for _, _, _, sl in groups_b], fontsize=5)
    for i, (_, ln) in enumerate(loci):
        ax.text(3 * i + 1, -0.27, ln, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6)
    ax.axvline(2.5, color="#cccccc", lw=0.5)
    ax.set_ylim(0, 1)
    ax.set_ylabel("In-SD F1 vs truth calls")
    ax.legend(ncol=2, loc="lower left", bbox_to_anchor=(0, 1.0), columnspacing=0.8, handletextpad=0.4)
    letter(ax, "b", -0.13)

    # (c) paired slope plot
    ax = fig.add_subplot(gs[1, 0])
    for p in people:
        hi = p == an["rule3_person"]
        col = C["hotspots300"] if hi else "#888888"
        ax.plot([0, 1], [dec[p], pw[p]], color=col, lw=0.9 if hi else 0.6, zorder=3 if hi else 2)
        ax.scatter([0], [dec[p]], s=8, color=C["mono"], zorder=4)
        ax.scatter([1], [pw[p]], s=8, color=C["pathwalk"], zorder=4)
    p0 = an["rule3_person"]
    ax.text(1.05, pw[p0], p0, va="center", ha="left", fontsize=5, color=C["hotspots300"])
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["standard panel\n(vg deconstruct)", "path-walk panel"])
    ax.set_xlim(-0.35, 1.45)
    ax.set_ylabel("In-SD genotype F1 (vcfeval)")
    letter(ax, "c", -0.13)

    # (d) per-person gain with mean CI
    ax = fig.add_subplot(gs[1, 1])
    order = sorted(people, key=lambda p: gain[p])
    lo, hi_ = an["bootstrap_ci95_mean"]
    ax.axhspan(lo, hi_, color=C["pathwalk"], alpha=0.15, lw=0, zorder=1)
    ax.axhline(an["mean_gain"], color=C["pathwalk"], lw=0.7, zorder=2)
    ax.axhline(an["median_gain"], color="#333333", lw=0.6, ls=(0, (3, 2)), zorder=2)
    ax.axhline(0, color="#999999", lw=0.5, zorder=1)
    ax.scatter(range(len(order)), [gain[p] for p in order], s=10, zorder=4,
               color=[C["hotspots300"] if p == p0 else C["pathwalk"] for p in order])
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, rotation=55, ha="right", fontsize=5)
    ax.set_ylim(-0.01, 0.14)
    ax.set_ylabel("In-SD F1 gain, path-walk \u2212 standard")
    ax.legend(handles=[Line2D([], [], color=C["pathwalk"], lw=0.7), Patch(color=C["pathwalk"], alpha=0.15, lw=0),
                       Line2D([], [], color="#333333", lw=0.6, ls=(0, (3, 2)))],
              labels=["mean", "95% bootstrap CI of mean", "median"], loc="upper left")
    letter(ax, "d", -0.13)
    save(fig, "figure-2")

    return {"cuts": cuts, "an": an, "n": len(people), "p0": p0, "gain": gain,
            "pos": sum(1 for p in people if gain[p] > 0), "graph": rt.get("graph"), "lost": [
                (ln, p, g, r) for ln, p, g, r, f1, _, _ in rows_a if f1 == ""]}


def legend_md(f1, f2):
    an = f2["an"]
    lo, hi = an["bootstrap_ci95_mean"]
    mono6, hs = f1["mono6"], f1["hs"]
    lost = "; ".join(f"{g} replicate {r} at {ln} `-{p[0]} {p[1:]}`" for ln, p, g, r in f2["lost"]) or "none"
    return f"""# Figures

Generated by `python3 scripts/make_readme_figures.py`; do not edit by hand. Each panel's numbers are in
[`source-data/`](source-data/), copied from the result files named in the legend. The paper draft has its own
figure set in [`docs/paper/figures/`](../paper/figures/).

## Figure 1. Chunk seams and the cost of building a chromosome arm

![Figure 1](figure-1.png)

**a**, Extra node sequence in the stitched graph relative to the monolithic graph of the same region,
{f1["region"]}. Each point is one build; horizontal lines are means. windows, windows0, hotspots300 and
hotspots50 have three replicates each; shift50 and shift100 one each; {f1["rand_n"]} random zero-overlap cut sets
one each. Windows with 50 kb overlap add {f1["windows_bp"][0]:,}-{f1["windows_bp"][-1]:,} bp; every zero-overlap layout
stays within {f1["rand_bp"][0]} to +{f1["rand_bp"][1]} bp. The y axis is linear between -100 and 100 bp and
logarithmic beyond. **b**, Truvari F1 of each chunked callset against the monolithic callset, same builds. The
dashed line is the mean F1 between monolithic replicates ({f1["mm_mean"]:.4f}; pairs
{", ".join(f"{v}" for v in f1["mm"].values())}). Random cut sets span F1 {f1["rand_f1"][0]}-{f1["rand_f1"][1]}.
**c**, CPU time per Mb per haplotype for the 31 Mb chr21 long arm (chr21:15-46 Mb, PGGB `-p 90`, one replicate),
against the number of haplotypes. **d**, Peak memory of the largest single build in the same runs. The monolithic
build at N = 6 used {mono6["max_peak_rss_mb"] / 1000:.1f} GB and {mono6["max_wall_s"] / 60:.1f} min; at N =
{" and ".join(str(n) for n in f1["failed"])} it gave no result on a {RUNNER_GB} GB GitHub runner (killed, then runner
lost; crosses drawn at the limit). hotspots1m peaked at
{", ".join(f"{hs[n]['max_peak_rss_mb'] / 1000:.2f} GB" for n in sorted(hs))} for N = {", ".join(str(n) for n in sorted(hs))}.
Data: `docs/results/tier1_controls.json`, `docs/results/tier4_runs/tier4_arm_n*_p90_rep1.json`. Write-ups:
[TIER1_CONTROLS.md](../tiers/TIER1_CONTROLS.md), [TIER4.md](../tiers/TIER4.md).

## Figure 2. Accuracy inside segmental duplications

![Figure 2](figure-2.png)

In panels a-b, in-SD F1 is the truvari F1 of graph calls (all variant sizes) against assembly-based truth calls inside the
segmental duplications of 22q11.2 and 17q21.31; 6 haplotypes (HG00673, HG00733, HG002) plus GRCh38; graph VCFs
filtered with `vcfbub -l 0 -a 10000`. **a**, Monolithic, windows0, sdsplit (an extra cut between two paralogous
copies that share a chunk) and ctrl (a cut of the same size away from any paralog) graphs at PGGB `-p 90` and
`-p 98 -s 10000 -k 47`. Bars are replicate 1, open circles replicate 2. Not scored: {lost} (a chunk was lost on its
runner). **b**, The same loci, one replicate per setting: vg deconstruct calls from the monolithic graph, path-walk
calls (each haplotype called along its own graph path) from the same graph with and without `--refill-ends`, and vg
deconstruct calls from the zero-overlap chunked graph. **c**, Genotyping held-out people at 22q11.2 with PanGenie (region-masked
index) from reads recruited out of each person's whole-genome 30x file. The two panels come from one monolithic
graph of 20 other people (`-p 98 -s 10000 -k 47`): vg deconstruct (standard) and path-walk. Score: rtg vcfeval
genotype-match F1 inside the truth's callable regions and the GIAB v3.3 segmental-duplication stratification. Truth
is each person's assembly-based diploid calls (winnowmap alignments of the HPRC assemblies), except
{f2["p0"]} (orange), scored against GIAB HG001 v4.2.1. Lines join one person's two panels. **d**, The paired gain per person, sorted. {f2["pos"]} of {f2["n"]} gains are above zero; median
{an["median_gain"]:+.4f}, mean {an["mean_gain"]:+.4f}, 95% bootstrap CI of the mean {lo:+.4f} to {hi:+.4f}
({an["bootstrap"]["resamples"]:,} resamples). The test was pre-registered with three kill rules; none fired.
Data: `docs/results/tier4_runs/tier4_cuts_n6_*_rep{{1,2}}.json`, `docs/results/tier4_runs/tier4_hard_n6_*_repe1.json`,
`docs/results/frontier_runs/frontier_realistic_rept2.json`. Write-ups: [TIER5.md](../tiers/TIER5.md),
[FRONTIER_E1.md](../frontier/FRONTIER_E1.md), [FRONTIER_REALISTIC2.md](../frontier/FRONTIER_REALISTIC2.md).
"""


def main():
    theme()
    SRC.mkdir(parents=True, exist_ok=True)
    f1 = figure1()
    f2 = figure2()
    (OUT / "README.md").write_text(legend_md(f1, f2))
    print("wrote", ", ".join(sorted(p.name for p in OUT.iterdir())))


if __name__ == "__main__":
    main()
