#!/usr/bin/env python3
"""Build the figures of README.md and docs/RESULTS.md, with source data and legends.

overview.png is an illustration without data. part-1 to part-3 are the plain charts of README.md, and
figure-1 to figure-18 the detailed ones of docs/RESULTS.md. Every plotted number is read from the committed
result files; the legends name them. The main ones:
  docs/results/tier1_controls.json                         Fig. 1a-b
  docs/results/tier4_runs/tier4_arm_n*_p90_rep1.json       Fig. 1c-d
  docs/results/tier4_runs/tier4_cuts_n6_*_rep{1,2}.json    Fig. 2a
  docs/results/tier4_runs/tier4_hard_n6_*_repe1.json       Fig. 2b
  docs/results/frontier_runs/frontier_realistic_rept2.json Fig. 2c-d
  docs/results/frontier_runs/frontier_e3_p95k79_rep1.json  Fig. 3a
  docs/results/frontier_runs/frontier_e4_rep1.json         Fig. 3b
  docs/results/frontier_runs/frontier_e6.json              Fig. 3c-d
  docs/results/gene_benchmark/pilot_gate_cyp2d6.json       Fig. 4a
  docs/results/gene_benchmark/marker_limits.json           Fig. 4b
  docs/results/gene_benchmark/{smn,cyp2d6}_variant_count.json Fig. 4c
  docs/results/gene_benchmark/families_*_counts_*.json     Fig. 4d
  docs/results/gene_benchmark/molecule_reach.json          Fig. 5a-c
  docs/results/gene_benchmark/long_read_sets.json          Fig. 5d
  docs/results/region_screen.json                          Fig. 6a-c
  docs/results/region_people.json                          Fig. 6c
  docs/results/region_study_size.json                      Fig. 6d-e
  docs/results/region_panels_development.json              Fig. 7a-c

Outputs go to docs/figures/: {overview,part-N,figure-N}.{png,svg}, source-data/*.csv and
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
    "refill": "#56B4E9", "limit": "#B22222", "monox": "#E69F00", "direct": "#999999",
    "smn": "#0072B2", "cyp2d6": "#D55E00", "nopanel": "#0072B2",
    "mc": "#56B4E9", "ctyper": "#D55E00",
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


# ----------------------------------------------------------------- Figure 3
def forest(ax, labels, mids, los, his, color):
    """Point and interval per row, first row on top."""
    ys = list(range(len(labels)))[::-1]
    ax.hlines(ys, los, his, color=color, lw=0.9, zorder=2)
    ax.scatter(mids, ys, s=14, color=color, zorder=3)
    ax.set_yticks(ys)
    ax.set_yticklabels(labels)
    ax.set_ylim(-0.6, len(labels) - 0.4)


def figure3():
    e3 = load("frontier_runs/frontier_e3_p95k79_rep1.json")
    arms = [("r17.F", "positional filter, 17q21.31"), ("r17.R", "reciprocal-best, 17q21.31"),
            ("r22.F", "positional filter, 22q11.2"), ("r22.R", "reciprocal-best, 22q11.2")]
    gains = [e3["arms"][a]["pathwalk_refill.f1_sd"] for a, _ in arms]
    write_csv("fig3a_e3_filter_gain.csv", ["arm", "haplotypes", "median_in_sd_f1_gain", "ci95_low", "ci95_high"],
              [[a, g["n"], g["median"], *g["ci95_median"]] for (a, _), g in zip(arms, gains)])

    e4 = load("frontier_runs/frontier_e4_rep1.json")
    sec = e4["secondary"]
    preds = [("excess-copy map (primary)", e4["primary"]), ("SD annotation alone", sec["baseline_segdup_fraction"]),
             ("path revisits in the graph", sec["baseline_graph_revisits"]),
             ("excess-copy map,\npath-walk errors", sec["pathwalk_label"])]
    write_csv("fig3b_e4_auc.csv", ["predictor", "auc", "ci95_low", "ci95_high"],
              [[lab.replace("\n", " "), v["auc"], *v["ci95_block500k"]] for lab, v in preds])

    e6 = load("frontier_runs/frontier_e6.json")
    g6 = e6["graphs"]
    metrics = [("cpu_s", "CPU time"), ("max_wall_s", "longest job"), ("max_peak_rss_mb", "peak memory")]
    lays = [("monox", "monolithic, -x auto"), ("windows0", "windows0 (3 chunks)")]
    ratio = {(m, lay, r): g6[r][lay][m] / g6[r]["mono"][m] for m, _ in metrics for lay, _ in lays for r in ("rep1", "rep2")}
    write_csv("fig3c_e6_cost.csv", ["metric", "layout", "replicate", "value", "monolithic_value", "ratio"],
              [[m, lay, r, g6[r][lay][m], g6[r]["mono"][m], round(ratio[m, lay, r], 4)]
               for m, _ in metrics for lay, _ in lays for r in ("rep1", "rep2")])
    ed = e6["edit_distance"]
    pairs = [("windows0 twice", ["windows0_rep1_vs_rep2"], "windows0"), ("monolithic twice", ["mono_rep1_vs_rep2"], "mono"),
             ("-x auto twice", ["monox_rep1_vs_rep2"], "monox"),
             ("monolithic vs -x auto", ["mono_vs_monox_rep1", "mono_vs_monox_rep2"], None),
             ("-x auto vs windows0", ["monox_vs_windows0_rep1", "monox_vs_windows0_rep2"], None),
             ("monolithic vs windows0", ["mono_vs_windows0_rep1", "mono_vs_windows0_rep2"], None)]
    write_csv("fig3d_e6_edit_distance.csv", ["comparison", "run", "splits_and_merges_per_mb"],
              [[lab, k, ed[k]["D_per_mb"]] for lab, ks, _ in pairs for k in ks])

    fig = plt.figure(figsize=(WIDTH, 108 * MM))
    gs = fig.add_gridspec(2, 2, left=0.165, right=0.985, top=0.94, bottom=0.10, hspace=0.55, wspace=0.52)
    ax = fig.add_subplot(gs[0, 0])
    forest(ax, [lab for _, lab in arms], [g["median"] for g in gains], [g["ci95_median"][0] for g in gains],
           [g["ci95_median"][1] for g in gains], C["pathwalk"])
    ax.axvline(0, color="#999999", lw=0.5, zorder=1)
    ax.axvline(0.05, color=C["limit"], lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.text(0.049, 0.0, "gain the rule\nasked for", ha="right", va="center", fontsize=5, color=C["limit"])
    ax.set_xlim(-0.01, 0.056)
    ax.set_xlabel("Median in-SD F1 gain over the unfiltered graph")
    letter(ax, "a", -0.42)

    ax = fig.add_subplot(gs[0, 1])
    forest(ax, [lab for lab, _ in preds], [v["auc"] for _, v in preds], [v["ci95_block500k"][0] for _, v in preds],
           [v["ci95_block500k"][1] for _, v in preds], C["windows0"])
    ax.axvline(0.5, color="#999999", lw=0.5, zorder=1)
    ax.axvline(0.7, color=C["limit"], lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.text(0.5, 1.0, "chance", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=5, color="#555555")
    ax.text(0.7, 1.0, "bar", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=5, color=C["limit"])
    ax.set_xlim(0.4, 0.9)
    ax.set_xlabel("AUC for the windows with most call errors")
    letter(ax, "b", -0.42)

    ax = fig.add_subplot(gs[1, 0])
    bw = 0.34
    for mi, (m, _) in enumerate(metrics):
        for k, (lay, lab) in enumerate(lays):
            x = mi + (k - 0.5) * bw
            ax.bar(x, ratio[m, lay, "rep1"], bw * 0.92, color=C[lay], label=lab if mi == 0 else None)
            ax.scatter(x, ratio[m, lay, "rep2"], s=8, facecolor="white", edgecolor="#222222", linewidth=0.5, zorder=4)
    ax.axhline(1, color=C["mono"], lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.text(-0.5, 1.015, "monolithic", ha="left", va="bottom", fontsize=5, color="#555555")
    ax.set_xticks(range(len(metrics)))
    ax.set_xticklabels([lab for _, lab in metrics])
    ax.set_xlim(-0.55, len(metrics) - 0.45)
    ax.set_ylim(0, 1.12)
    ax.set_ylabel("Ratio to the monolithic build")
    h, lab = ax.get_legend_handles_labels()
    h.append(Line2D([], [], marker="o", ls="", ms=3, mfc="white", mec="#222222", mew=0.5))
    ax.legend(h, lab + ["replicate 2"], ncol=3, loc="lower left", bbox_to_anchor=(-0.1, 1.0), columnspacing=0.8,
              handletextpad=0.4)
    letter(ax, "c", -0.42)

    ax = fig.add_subplot(gs[1, 1])
    for i, (_, ks, col) in enumerate(pairs):
        y = len(pairs) - 1 - i
        ax.scatter([ed[k]["D_per_mb"] for k in ks], [y] * len(ks), s=16, color=C[col] if col else "#888888",
                   edgecolor="white", linewidth=0.4, zorder=3)
    ax.axhline(2.5, color="#cccccc", lw=0.5)
    ax.text(7000, 2.6, "same settings, built twice", ha="right", va="bottom", fontsize=5, color="#555555")
    ax.text(100, 2.4, "different layouts", ha="left", va="top", fontsize=5, color="#555555")
    ax.set_yticks(range(len(pairs)))
    ax.set_yticklabels([lab for lab, _, _ in pairs][::-1])
    ax.set_ylim(-0.6, len(pairs) - 0.4)
    ax.set_xlim(0, 7200)
    ax.set_xticks([0, 2000, 4000, 6000])
    ax.set_xticklabels(["0", "2,000", "4,000", "6,000"])
    ax.set_xlabel("Node splits and merges per Mb of path")
    letter(ax, "d", -0.42)
    save(fig, "figure-3")
    return {"e3": gains, "e4": preds, "ratio": ratio, "ed": ed}


# ----------------------------------------------------------------- Figure 4
def figure4():
    gb = "gene_benchmark/"
    gate = load(gb + "pilot_gate_cyp2d6.json")
    before = gate["rules"]["k51m3"]["arms"]
    after = gate["after_the_scorer_was_changed"]["rules"]["k51m3"]["arms"]
    assert before[0] == before[1] and after[0] == after[1]  # both graph builds gave the same calls
    names = [("A+", "standard panel", C["mono"]), ("B+", "path-walk panel", C["pathwalk"]), ("C+", "no graph", C["direct"])]
    write_csv("fig4a_cyp2d6_pilot.csv", ["arm", "scoring", "people", "correct", "contradicted", "judged", "mean_recovery"],
              [[a, s, d[0][a]["people"], d[0][a]["claims"]["correct"], d[0][a]["claims"].get("contradicted", 0),
                d[0][a]["judged"], d[0][a]["recovery"]]
               for s, d in (("rules_written_beforehand", before), ("matching_changed_after_the_result", after)) for a, _, _ in names])

    ml = load(gb + "marker_limits.json")
    near, copies = {}, {}
    for locus, genes in (("SMN build 1", ("SMN1", "SMN2")), ("CYP2D6 both builds (identical)", ("CYP2D6", "CYP2D7"))):
        rule = ml[locus]["sources"]["assemblies"]["named_by_the_rule"]
        for g in genes:
            copies[g] = rule["k51"]["copies"][g]
            for k in ("k31", "k51", "k71"):
                near[g, k] = max(b[0] for b in rule[k][g]["best"] if b[1] == 0)
    write_csv("fig4b_gene_markers.csv", ["gene", "copies", "k", "largest_share_of_copies_with_a_kmer_absent_from_the_other_gene"],
              [[g, copies[g], k[1:], v] for (g, k), v in near.items()])

    counts = [("SMN1 + SMN2", "smn", "smn_variant_count.json", "both"), ("CYP2D6", "cyp2d6", "cyp2d6_variant_count.json", "CYP2D6"),
              ("CYP2D6 + CYP2D7", "cyp2d6", "cyp2d6_variant_count.json", "both")]
    var = [(lab, col, load(gb + f)["usable_distinct_variants_per_person"][key]) for lab, col, f, key in counts]
    write_csv("fig4c_variants_per_person.csv", ["genes", "people", "min", "q1", "median", "q3", "max"],
              [[lab, v["people"], v["min"], v["q1"], v["median"], v["q3"], v["max"]] for lab, _, v in var])

    fams = [("SMN1 + SMN2", "families_smn_counts_both.json", C["smn"], "-"),
            ("CYP2D6 + CYP2D7", "families_cyp2d6_counts_both.json", C["cyp2d6"], "-"),
            ("CYP2D6 alone", "families_cyp2d6_counts_cyp2d6_only.json", C["cyp2d6"], (0, (3, 2)))]
    sims = [(lab, load(gb + f), col, ls) for lab, f, col, ls in fams]
    write_csv("fig4d_simulated_power.csv", ["genes", "families", "power"],
              [[lab, c["families"], c["power"]] for lab, d, _, _ in sims for c in d["cells"]])

    fig = plt.figure(figsize=(WIDTH, 112 * MM))
    gs = fig.add_gridspec(2, 2, left=0.115, right=0.985, top=0.93, bottom=0.10, hspace=0.55, wspace=0.36)
    ax = fig.add_subplot(gs[0, 0])
    for x, (a, _, col) in enumerate(names):
        b, c = 100 * before[0][a]["recovery"], 100 * after[0][a]["recovery"]
        ax.plot([x - 0.12, x + 0.12], [b, c], color=col, lw=0.7, zorder=2)
        ax.scatter([x - 0.12], [b], s=20, color=col, zorder=3)
        ax.scatter([x + 0.12], [c], s=20, facecolor="white", edgecolor=col, linewidth=0.9, zorder=3)
        ax.text(x - 0.18, b, f"{b:.1f}", ha="right", va="center", fontsize=5)
        ax.text(x + 0.18, c, f"{c:.1f}", ha="left", va="center", fontsize=5)
    ax.set_xticks(range(3))
    ax.set_xticklabels([f"{a}\n{lab}" for a, lab, _ in names])
    ax.set_xlim(-0.55, 2.55)
    ax.set_ylim(80, 100)
    ax.set_yticks([80, 85, 90, 95, 100])
    ax.set_ylabel("Variants found on the correct copy\n(%, mean of 4 people)")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=3.5, color="#555555"),
                       Line2D([], [], marker="o", ls="", ms=3.5, mfc="white", mec="#555555", mew=0.8)],
              labels=["rules written beforehand", "matching changed after the result"], loc="lower left")
    letter(ax, "a", -0.24)

    ax = fig.add_subplot(gs[0, 1])
    genes = ["SMN1", "SMN2", "CYP2D6", "CYP2D7"]
    for x, g in enumerate(genes):
        v = 100 * near[g, "k51"]
        ax.bar(x, v, 0.6, color=C["smn"] if g.startswith("SMN") else C["cyp2d6"])
        near_line = 80 < v < 90  # the label would sit on the 90% line
        ax.text(x, v - 2 if near_line else v + 1.5, f"{v:.0f}", ha="center", va="top" if near_line else "bottom",
                fontsize=5.5, color="white" if near_line else "black")
    ax.axhline(90, color=C["limit"], lw=0.6, ls=(0, (3, 2)), zorder=3)
    ax.text(-0.45, 91.5, "90% needed", ha="left", va="bottom", fontsize=5, color=C["limit"])
    ax.set_xticks(range(4))
    ax.set_xticklabels([f"{g}\n({copies[g]} copies)" for g in genes])
    ax.set_xlim(-0.5, 3.5)
    ax.set_ylim(0, 112)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_ylabel("Copies that carry the best\ngene-specific sequence (%)")
    letter(ax, "b", -0.24)

    ax = fig.add_subplot(gs[1, 0])
    for i, (lab, col, v) in enumerate(var):
        y = len(var) - 1 - i
        ax.plot([v["min"], v["max"]], [y, y], color=C[col], lw=0.8, zorder=2)
        ax.barh(y, v["q3"] - v["q1"], 0.36, left=v["q1"], color=C[col], zorder=3)
        ax.plot([v["median"]] * 2, [y - 0.18, y + 0.18], color="white", lw=1.2, zorder=4)
        ax.text(v["median"], y + 0.24, f"{v['median']:g}", ha="center", va="bottom", fontsize=5.5)
    ax.set_yticks(range(len(var)))
    ax.set_yticklabels([f"{lab}\n({v['people']} people)" for lab, _, v in var][::-1])
    ax.set_ylim(-0.5, len(var) - 0.4)
    ax.set_xlim(-1, 72)
    ax.set_xlabel("Usable variants per person")
    letter(ax, "c", -0.24)

    ax = fig.add_subplot(gs[1, 1])
    for lab, d, col, ls in sims:
        ax.plot([c["families"] for c in d["cells"]], [100 * c["power"] for c in d["cells"]], color=col, ls=ls,
                marker="o", ms=2.2, lw=0.9, label=lab)
    ax.axhline(90, color=C["limit"], lw=0.6, ls=(0, (3, 2)))
    ax.text(2, 91.5, "90% target", ha="left", va="bottom", fontsize=5, color=C["limit"])
    ax.set_xlim(0, 136)
    ax.set_ylim(0, 102)
    ax.set_xlabel("Families in the study")
    ax.set_ylabel("Simulated studies that\nshow the gain (%)")
    ax.legend(loc="lower right", bbox_to_anchor=(1.0, 0.0), handlelength=2.2)
    letter(ax, "d", -0.24)
    save(fig, "figure-4")
    return {"before": before[0], "after": after[0], "near": near, "copies": copies, "var": var, "sims": sims}


# ----------------------------------------------------------------- Figure 5
def figure5():
    reach = load("gene_benchmark/molecule_reach.json")
    builds = [reach["graph_build_1"], reach["graph_build_2"]]
    ways = [("no panel", "flank", C["nopanel"]), ("standard panel (A)", "panel of A, margin 3", C["mono"]),
            ("path-walk panel (B)", "panel of B, margin 3", C["pathwalk"]), ("no-graph panel (C)", "panel of C, margin 3", C["direct"])]
    kbs = [10, 20, 30, 40, 60, 100]
    mixes = [(15, "N50 15 kb, spread 0.2, depth 15"), (30, "N50 30 kb, spread 0.7, depth 15"),
             (60, "N50 60 kb, spread 0.7, depth 15"), (100, "N50 100 kb, spread 0.7, depth 15")]

    def share(b, reads, way, key):
        return 100 * b["read_sets"][f"{reads}, errors 0.05"]["ways"][way][key]

    def lead(reads, other):  # most favourable for path-walk over builds, error rates and margins
        return 100 * max(b["read_sets"][f"{reads}, errors {e}"]["pairs"][f"B against {other}, margin {m}"]["only_first"]
                         for b in builds for e in ("0.01", "0.05") for m in (1, 3, 5))

    reads = [(f"all {k} kb", f"{k} kb") for k in kbs] + [(f"N50 {k} kb", m) for k, m in mixes]
    write_csv("fig5ac_smn_molecule_reach.csv", ["reads", "graph_build", "way", "share_right_pct", "share_wrong_pct"],
              [[lab, i + 1, w, round(share(b, r, key, "right"), 2), round(share(b, r, key, "wrong"), 2)]
               for lab, r in reads for i, b in enumerate(builds) for w, key, _ in ways])
    leads = {(k, o): lead(m, o) for k, m in mixes for o in ("A", "A-keep")}
    write_csv("fig5b_smn_pathwalk_lead.csv", ["read_n50_kb", "compared_with", "largest_share_only_pathwalk_places_pct"],
              [[k, {"A": "standard panel", "A-keep": "standard panel without the 10 kb limit"}[o], round(v, 2)]
               for (k, o), v in leads.items()])
    sets = load("gene_benchmark/long_read_sets.json")
    rows = [("HPRC new nanopore (R10.4.1)", sets["sets"]["hprc_r10_rerun"]), ("1000 Genomes nanopore, Vienna", sets["sets"]["kg_ont_vienna"]),
            ("HPRC Fiber-seq, nanopore", sets["sets"]["hprc_fiberseq_ont"]), ("HPRC Fiber-seq, HiFi", sets["sets"]["hprc_fiberseq_hifi"]),
            ("1000 Genomes nanopore, consortium", sets["sets"]["kg_ont_consortium"]), ("1000 Genomes HiFi", sets["sets"]["kg_pacbio_hifi"]),
            ("any nanopore set", sets["together"]["rerun_or_consortium_or_vienna_or_fiberseq_ont"])]
    people = [(lab, v["smn_candidates_of_52_55_59"][1]) for lab, v in rows]
    write_csv("fig5d_smn_independent_long_reads.csv", ["set", "smn_candidates_of_55"], people)

    fig = plt.figure(figsize=(WIDTH, 112 * MM))
    gs = fig.add_gridspec(2, 2, left=0.085, right=0.985, top=0.93, bottom=0.10, hspace=0.55, wspace=0.30)
    ax = fig.add_subplot(gs[0, 0])
    for lab, key, col in ways:
        ax.plot(kbs, [share(builds[0], f"{k} kb", key, "right") for k in kbs], color=col, marker="o", ms=3, label=lab)
        ax.scatter(kbs, [share(builds[1], f"{k} kb", key, "right") for k in kbs], s=9, facecolor="white", edgecolor=col,
                   linewidth=0.5, zorder=4)
    ax.set_xticks(kbs)
    ax.set_xlim(5, 104)
    ax.set_ylim(0, 103)
    ax.set_xlabel("Length of every molecule (kb)")
    ax.set_ylabel("Variants placed on the right gene (%)")
    h, lab = ax.get_legend_handles_labels()
    h.append(Line2D([], [], marker="o", ls="", ms=3, mfc="white", mec="#222222", mew=0.5))
    ax.legend(h, lab + ["second graph build"], loc="lower right")
    letter(ax, "a", -0.15)

    ax = fig.add_subplot(gs[0, 1])
    bw = 0.36
    for j, (o, lab, col) in enumerate((("A", "the standard panel", C["mono"]), ("A-keep", "the same without its 10 kb limit", C["monox"]))):
        for i, (k, _) in enumerate(mixes):
            v, x = leads[k, o], i + (j - 0.5) * bw
            ax.bar(x, v, bw * 0.92, color=col, label=lab if i == 0 else None)
            ax.text(x, v + 0.3, f"{v:.2f}" if v < 1 else f"{v:.1f}", ha="center", va="bottom", fontsize=5)
    ax.set_xticks(range(len(mixes)))
    ax.set_xticklabels([f"{k}" for k, _ in mixes])
    ax.set_ylim(0, 21)
    ax.set_yticks([0, 5, 10, 15, 20])
    ax.set_xlabel("Read N50 (kb, mixed lengths)")
    ax.set_ylabel("Variants that only path-walk places\n(%, largest over all settings)")
    ax.legend(title="compared with", title_fontsize=5.5, alignment="left", loc="upper right")
    letter(ax, "b", -0.17)

    ax = fig.add_subplot(gs[1, 0])
    bw = 0.27
    for j, (lab, key, col) in enumerate(ways[1:]):
        for i, (k, m) in enumerate(mixes):
            x = i + (j - 1) * bw
            ax.bar(x, share(builds[0], m, key, "wrong"), bw * 0.92, color=col, label=lab if i == 0 else None)
            ax.scatter(x, share(builds[1], m, key, "wrong"), s=8, facecolor="white", edgecolor="#222222", linewidth=0.5, zorder=4)
    assert not any(share(b, r, "flank", "wrong") for b in builds for _, r in reads)
    ax.set_xticks(range(len(mixes)))
    ax.set_xticklabels([f"{k}" for k, _ in mixes])
    ax.set_ylim(0, 42)
    ax.set_xlabel("Read N50 (kb, mixed lengths)")
    ax.set_ylabel("Variants with 3 or more molecules\nnamed for the wrong gene (%)")
    h, lab = ax.get_legend_handles_labels()
    ax.legend(h + [Line2D([], [], ls="")], lab + ["no panel: 0 everywhere"], loc="upper right")
    letter(ax, "c", -0.15)

    ax = fig.add_subplot(gs[1, 1])
    for i, (lab, v) in enumerate(people):
        y = len(people) - 1 - i
        ax.barh(y, v, 0.62, color="#888888" if i == len(people) - 1 else C["smn"])
        ax.text(v + 0.8, y, f"{v}", ha="left", va="center", fontsize=5.5)
    ax.axvline(55, color="#555555", lw=0.6, ls=(0, (3, 2)))
    ax.text(54.3, 5.6, "all 55\ncandidates", ha="right", va="center", fontsize=5, color="#555555")
    ax.set_yticks(range(len(people)))
    ax.set_yticklabels([lab for lab, _ in people][::-1])
    ax.set_xlim(0, 58)
    ax.set_xlabel("SMN candidates with reads that did not build the reference")
    pos = ax.get_position()  # room for the long row names
    ax.set_position([pos.x0 + 0.09, pos.y0, pos.width - 0.09, pos.height])
    letter(ax, "d", -0.45)
    save(fig, "figure-5")
    best = mixes[-1][1]
    return {"people": builds[0]["people"], "copies": builds[0]["assembled_copies"], "leads": leads,
            "alone": min(share(b, best, "flank", "right") for b in builds),
            "keep_wrong": sorted(share(b, best, "panel of A-keep, margin 3", "wrong") for b in builds),
            "new": people[0][1], "any": people[-1][1]}


# ----------------------------------------------------------------- Figure 6
def figure6():
    d = load("region_screen.json")
    cut, regions, controls = 100 * d["rule"]["cutoff"], d["regions"], d["controls"]
    check = load("region_people_all.json")  # the panel people's assemblies: which drawn regions they cross
    final = load("region_main_regions.json")
    size_of = {"20 to 40%": 15, "40 to 60%": 20, "60% or more": 25}  # random regions of the approved study, by group (scoring write-up, "The final size")
    role, disease, late = {}, set(), []
    for group, order in d["draw"].items():
        kept = check["use"][f"draw, {group}"]  # the first is for development, the next for the main test, the rest are spare
        main = final["random"][f"draw, {group}"]
        # a second check, on the truth of the 25 test people: the study takes the first ones that pass
        assert main == [r for r in kept[1:] if final["judged"].get(r, {}).get("passes")][:size_of[group]]
        for r in order:
            assert check["regions"][r]["passes"] == (r in kept)
            role[r] = ("failed" if r not in kept else "development" if r == kept[0] else "random" if r in main
                       else "spare" if final["judged"].get(r, {}).get("passes", True) else "failed")
        late += [r for r in kept if role[r] == "failed"]
        disease.update(check["use"][f"draw_disease, {group}"])
    assert disease == set(final["with_a_disease_gene"]) and len(late) == 1  # the legend says one
    write_csv("fig6ac_region_screen.csv", ["region_grch38", "length_bp", "duplicated_bp", "readable_share", "passes", "random_draw", "disease_set"],
              [[r["region"], r["length"], r["duplicated"], r["share"], "yes" if r["passes"] else "no", role.get(r["region"], ""),
                "yes" if r["region"] in disease else ""]
               for r in regions])
    write_csv("fig6b_known_places.csv", ["place", "readable_share", "expected"],
              [[k, v["share"], "pass" if v["expected_to_pass"] else "fail"] for k, v in controls.items()])
    npass = sum(r["passes"] for r in regions)
    size = load("region_study_size.json")
    spread_people, people = 8.0, 50  # the write-up's assumption
    at = size["sd_between_people_in_one_region"].index(spread_people)
    power = {(t["regions"], t["sd_between_regions"]): t["smallest_gain"][at] for t in size["table"] if t["people"] == people}
    write_csv("fig6d_study_size.csv", ["regions", "sd_between_regions_points", "smallest_gain_points"],
              [[n, sd, v] for (n, sd), v in power.items()])
    same = size["no_worse"]
    planned = [t for t in same["table"] if t["regions"] == 30]
    assert all(t["chance"][same["true_difference"].index(-1.0)] <= 0.025 for t in planned)  # the legend says so
    chance = {(diff, t["sd_between_regions"]): 100 * c for t in planned for diff, c in zip(same["true_difference"], t["chance"])}
    write_csv("fig6e_no_worse.csv", ["regions", "true_difference_points", "sd_between_regions_points", "chance_percent"],
              [[30, diff, sd, round(v, 1)] for (diff, sd), v in chance.items()])

    fig = plt.figure(figsize=(WIDTH, 116 * MM))
    top = fig.add_gridspec(1, 2, left=0.065, right=0.985, top=0.94, bottom=0.63, wspace=0.2)
    low = fig.add_gridspec(1, 3, left=0.065, right=0.985, top=0.43, bottom=0.095, wspace=0.36)
    ax = fig.add_subplot(top[0])
    for x in range(0, 100, 5):
        n = sum(x <= 100 * r["share"] < x + 5 for r in regions)
        ax.bar(x + 2.5, n, 4.6, color=C["windows0"] if x >= cut else "#bbbbbb")
    assert all(0 <= r["share"] < 1 for r in regions)
    ax.axvline(cut, color=C["limit"], lw=0.6, ls=(0, (3, 2)))
    ax.text(0.03, 1.0, f"{len(regions) - npass} fail", transform=ax.transAxes, ha="left", va="bottom", fontsize=5.5, color="#555555")
    ax.text(0.62, 1.0, f"{npass} pass", transform=ax.transAxes, ha="center", va="bottom", fontsize=5.5)
    ax.set_xlim(0, 100)
    ax.set_xlabel("Readable share of the region (%)")
    ax.set_ylabel("Duplicated regions")
    letter(ax, "a", -0.10)

    ax = fig.add_subplot(top[1])
    for x, (k, v) in enumerate(controls.items()):
        ax.bar(x, 100 * v["share"], 0.6, color=C["windows0"] if v["expected_to_pass"] else "#bbbbbb")
        ax.text(x, 100 * v["share"] + 1.2, f"{100 * v['share']:.0f}", ha="center", va="bottom", fontsize=5.5)
    ax.axhline(cut, color=C["limit"], lw=0.6, ls=(0, (3, 2)))
    ax.text(3.45, cut + 1, f"{cut:.0f}% needed", ha="right", va="bottom", fontsize=5, color=C["limit"])
    ax.set_xticks(range(len(controls)))
    ax.set_xticklabels([f"{k}\n({'pass' if v['expected_to_pass'] else 'fail'})" for k, v in controls.items()])
    ax.set_xlim(-0.5, 3.5)
    ax.set_ylim(0, 70)
    ax.set_ylabel("Readable share (%)")
    letter(ax, "b", -0.10)

    ax = fig.add_subplot(low[0])
    for key, lab, kw in ((None, "not drawn", dict(s=5, color="#cccccc", lw=0)),
                         ("random", "random set", dict(s=15, color=C["pathwalk"], edgecolor="white", linewidth=0.4)),
                         ("development", "development", dict(s=15, color=C["shift"], edgecolor="white", linewidth=0.4)),
                         ("spare", "spare", dict(s=9, color="#9fd8c5", lw=0)),
                         ("failed", "failed a check", dict(s=11, color="#555555", marker="x", linewidth=0.7))):
        pts = [r for r in regions if role.get(r["region"]) == key and (key or r["region"] not in disease)]
        ax.scatter([100 * r["share"] for r in pts], [r["length"] / 1e6 for r in pts], label=f"{lab} ({len(pts)})",
                   zorder=2 if key is None else 3, **kw)
    pts = [r for r in regions if r["region"] in disease]
    ax.scatter([100 * r["share"] for r in pts], [r["length"] / 1e6 for r in pts], label=f"disease genes ({len(pts)})", s=30,
               facecolor="none", edgecolor=C["cyp2d6"], linewidth=0.9, zorder=4)
    ax.axvline(cut, color=C["limit"], lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.set_yscale("log")
    ax.set_yticks([0.1, 0.3, 1, 3])
    ax.set_yticklabels(["0.1", "0.3", "1", "3"])
    ax.minorticks_off()
    ax.set_xlim(0, 100)
    ax.set_xlabel("Readable share of the region (%)")
    ax.set_ylabel("Length of the region (Mb)")
    ax.legend(ncol=2, loc="lower left", bbox_to_anchor=(-0.02, 1.0), columnspacing=0.8, handletextpad=0.2, fontsize=5)
    letter(ax, "c", -0.20)

    ax = fig.add_subplot(low[1])
    for n, col in ((9, "#bbbbbb"), (18, C["windows"]), (30, C["pathwalk"]), (45, C["windows0"])):
        xs = sorted(sd for m, sd in power if m == n)
        ax.plot(xs, [power[n, sd] for sd in xs], color=col, marker="o", ms=2.8, lw=1.4 if n == 30 else 0.8,
                label=f"{n} regions" + (" (first plan)" if n == 30 else ""))
    ax.set_xlim(-0.2, 10.3)
    ax.set_ylim(0, 14.5)
    ax.set_xlabel("Spread of the gain between regions\n(SD, F1 points; unknown)")
    ax.set_ylabel("Smallest mean gain that can\nbe shown (F1 points)")
    ax.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=2, columnspacing=0.8)
    letter(ax, "d", -0.20)

    ax = fig.add_subplot(low[2])
    for diff, lab, col in ((0.5, "0.5 points ahead", C["pathwalk"]), (0.0, "equal", C["mono"]), (-0.5, "0.5 points behind", C["shift"]),
                           (-1.0, "1 point behind", C["limit"])):
        xs = sorted(sd for d_, sd in chance if d_ == diff)
        ax.plot(xs, [chance[diff, sd] for sd in xs], color=col, marker="o", ms=2.8, label=lab)
    ax.set_xlim(-0.1, max(xs) + 0.1)
    ax.set_ylim(0, 103)
    ax.set_xlabel("Spread of the difference between regions\n(SD, F1 points; unknown)")
    ax.set_ylabel("Chance of showing \"no worse than\nHPRC's route\" (%)")
    ax.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=2, columnspacing=0.8, title="Path-walk is truly", title_fontsize=5.5, alignment="left")
    letter(ax, "e", -0.20)
    save(fig, "figure-6")
    return {"n": len(regions), "pass": npass, "mb": sum(r["duplicated"] for r in regions) / 1e6,
            "pass_mb": sum(r["duplicated"] for r in regions if r["passes"]) / 1e6, "failed": sum(v == "failed" for v in role.values()) - len(late), "drawn": len(role), "random": sum(v == "random" for v in role.values()), "spare": sum(v == "spare" for v in role.values()), "rule": check["rule"],
            "hard": [sum(role.get(r) == k for r in d["draw"]["20 to 40%"]) for k in ("failed", "random", "development", "spare")], "disease": len(disease),
            "both": sum(role.get(r) == "random" for r in disease), "power": power, "sd_people": spread_people, "people": people,
            "chance": chance, "no_worse_sd": same["sd_between_people_in_one_region"]}


def figure7():
    d = load("region_panels_development.json")
    names = {"standard": ("Standard\nexport", C["mono"]), "standard_keep": ("Without its\n10 kb limit", C["monox"]),
             "pathwalk": ("Path-walk,\ndefaults", C["pathwalk"]), "mc": ("HPRC's\nroute", C["mc"]),
             "pathwalk_exact": ("Path-walk,\n--exact", C["pathwalk"])}
    chrom = [r.split("_")[0] for r in d]  # one region per chromosome
    kept, rows, wrong_rows = {}, [], []
    for r, v in d.items():
        assert set(v["panels"]) == set(names)
        for p in names:
            x = v["panels"][p]
            assert x["converter"]["haplotypes"] == 40
            n, ok = x["changed_pieces"]["all"], x["changed_pieces"]["recovered"]
            kept[p, r] = 100 * ok / n
            rows.append([r, p, n, ok, round(kept[p, r], 3)])
            st = x["against_the_assemblies"]["status"]
            assert set(st) <= {"verified", "equivalent", "unresolved", "misrepresented"}
            wrong_rows.append([r, p, sum(st.values()), st.get("unresolved", 0), st.get("misrepresented", 0)])
    write_csv("fig7a_changed_pieces.csv", ["region_grch38", "panel", "changed_pieces", "spelled_exactly", "percent"], rows)
    write_csv("fig7b_missing_and_wrong.csv", ["region_grch38", "panel", "pieces_compared", "no_genotype", "different_sequence"], wrong_rows)

    fig = plt.figure(figsize=(WIDTH, 98 * MM))
    gs = fig.add_gridspec(2, 2, left=0.065, right=0.985, top=0.94, bottom=0.10, hspace=0.62, wspace=0.2, height_ratios=[1.45, 1])

    def grouped(ax):
        at = {(p, r): 4 * i + j for i, p in enumerate(names) for j, r in enumerate(d)}
        ax.set_xticks(list(at.values()))
        ax.set_xticklabels([c[3:] for c in chrom] * len(names), fontsize=5)
        ax.tick_params(axis="x", length=0, pad=1.5)
        for i, (lab, _) in enumerate(names.values()):
            ax.text(4 * i + 1, -0.10, lab, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=5.5)
        ax.text(-0.9, -0.018, "chr", transform=ax.get_xaxis_transform(), ha="right", va="top", fontsize=5)
        ax.set_xlim(-0.8, 4 * len(names) - 1.2)
        return at

    ax = fig.add_subplot(gs[0, 0])
    for (p, r), x in grouped(ax).items():
        lost = 100 - kept[p, r]
        ax.bar(x, lost, 0.82, color=names[p][1])
        ax.text(x, lost + 0.1, "0" if lost == 0 else "<0.1" if lost < 0.05 else f"{lost:.1f}", ha="center", va="bottom", fontsize=5)
    ax.set_ylim(0, 8.5)
    ax.set_ylabel("Changed pieces that the panel\ndoes not spell exactly (%)")
    letter(ax, "a", -0.10)

    ax = fig.add_subplot(gs[0, 1])
    at = grouped(ax)
    for r, p, n, missing, wrong in wrong_rows:
        ax.bar(at[p, r], 1e4 * wrong / n, 0.82, color=C["limit"])
        ax.bar(at[p, r], 1e4 * missing / n, 0.82, bottom=1e4 * wrong / n, color="#bbbbbb")
    ax.legend(handles=[Patch(color="#bbbbbb", label="no genotype"), Patch(color=C["limit"], label="another sequence than the assembly")], loc="upper right")
    ax.set_ylabel("Pieces per 10,000 compared")
    letter(ax, "b", -0.10)

    main = load("region_panels_main.json")  # the 62 regions of the main test, without path-walk's defaults
    lost, rows = {p: {} for p in ("standard_keep", "standard", "mc", "pathwalk_exact")}, []
    for r, v in main.items():
        assert set(v["panels"]) | set(v["not_built"]) == set(lost)
        for p, x in v["panels"].items():
            n, ok = x["changed_pieces"]["all"], x["changed_pieces"]["recovered"]
            lost[p][r] = (n, n - ok)
            rows.append([r, p, n, ok, round(100 * ok / n, 3)])
    write_csv("fig7c_main_regions.csv", ["region_grch38", "panel", "changed_pieces", "spelled_exactly", "percent"], rows)
    ax = fig.add_subplot(gs[1, :])
    for p, by in lost.items():
        ys = sorted((100 * miss / n for n, miss in by.values()), reverse=True)
        lab = names[p][0].replace("\n", " ").replace("Without its", "Standard export without its")
        ax.plot(range(1, len(ys) + 1), ys, color=names[p][1], lw=0.8, marker="o", ms=2.6, label=f"{lab} ({len(ys)} regions)")
    ax.set_yscale("symlog", linthresh=0.1, linscale=0.4)
    ax.set_yticks([0, 0.1, 1, 10, 100])
    ax.set_yticklabels(["0", "0.1", "1", "10", "100"])
    ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_ylim(-0.02, 110)
    ax.set_xlim(0, 63)
    ax.set_xticks([1, 10, 20, 30, 40, 50, 62])
    ax.set_xlabel("Regions of the main test, ordered for each panel by what it loses")
    ax.set_ylabel("Changed pieces not\nspelled exactly (%)")
    ax.legend(ncol=4, loc="lower left", bbox_to_anchor=(0, 1.0))
    letter(ax, "c", -0.046)
    save(fig, "figure-7")
    total = {p: 100 - 100 * sum(m for _, m in by.values()) / sum(n for n, _ in by.values()) for p, by in lost.items()}
    whole = {p: sum(100 * m / n <= 1 for n, m in by.values()) for p, by in lost.items()}
    span = {p: [min(kept[p, r] for r in d), max(kept[p, r] for r in d)] for p in names}
    return {"span": span, "regions": list(d), "n": [d[r]["panels"]["mc"]["changed_pieces"]["all"] for r in d], "total": total, "whole": whole, "main": len(main),
            "built": len(lost["standard_keep"]), "worst": sorted((100 - 100 * m / n for n, m in lost["standard_keep"].values()))[:4],
            "mc": [d[r]["panels"]["mc"]["changed_pieces"] for r in d], "gap": max(abs(kept["standard_keep", r] - kept["standard", r]) for r in d)}


def figure8():
    """Two rounds: the check on new people after the repair (a, b), the development people before it (c, d)."""
    check, first = load("gene_benchmark/smn_long_reads_check.json"), load("gene_benchmark/smn_long_reads_development.json")
    assert check["check"]["result"] == "pass"
    rounds = [(f"Check: {check['check']['people']} new people, repaired steps", check["changes_that_can_be_checked"], check["readings"], "check"),
              (f"Before the repair: {first['people_counted']} development people", first["changes_that_can_be_checked"],
               first["by_the_rules_written_before"], "development")]
    ways = [("named", "Molecules named first,\nall reads"), ("named_thinned_to_30x", "The same, thinned to 30x"),
            ("named_thinned_to_15x", "The same, thinned to 15x"), ("ordinary_mapping_without_names", "Ordinary mapping,\nno names")]
    ends = [("right_gene", "right gene", C["nopanel"], "white"), ("wrong_gene", "wrong gene", C["limit"], "white"),
            ("gene_unknown", "found, gene unknown", "#bbbbbb", "#222222"), ("missed", "missed", "#666666", "white")]
    write_csv("fig8_smn_long_reads.csv", ["round", "reading", "changes_checked"] + [e[0] for e in ends] + ["false_calls"],
              [[tag, k, n] + [res[k][e[0]] for e in ends] + [res[k]["false_calls"]] for _, n, res, tag in rounds for k, _ in ways])

    fig = plt.figure(figsize=(WIDTH, 92 * MM))
    gs = fig.add_gridspec(2, 2, left=0.145, right=0.985, top=0.86, bottom=0.10, wspace=0.12, hspace=0.62, width_ratios=[2.6, 1])
    for row, (title, n, res, _) in enumerate(rounds):
        assert set(res) == {k for k, _ in ways} and all(sum(r[e[0]] for e in ends) == n for r in res.values())
        ax = fig.add_subplot(gs[row, 0])
        for y, (k, _) in enumerate(ways):
            left = 0
            for key, lab, col, ink in ends:
                v = res[k][key]
                ax.barh(y, 100 * v / n, 0.62, left=100 * left / n, color=col, edgecolor="white", linewidth=0.4, label=lab if y == 0 else None)
                if v / n > 0.012:  # a narrower piece has no room for its number, which is in the source data
                    ax.text(100 * (left + v / 2) / n, y, str(v), ha="center", va="center", fontsize=5, color=ink)
                left += v
        ax.set_yticks(range(len(ways)))
        ax.set_yticklabels([lab for _, lab in ways])
        ax.invert_yaxis()
        ax.set_xlim(0, 100)
        ax.set_xlabel(f"Share of the {n} changes that can be checked (%)")
        ax.text(0, 1.03, title, transform=ax.transAxes, va="bottom", fontsize=6)
        if row == 0:
            fig.legend(*ax.get_legend_handles_labels(), ncol=4, loc="upper left", bbox_to_anchor=(0.138, 0.995))
        letter(ax, "ac"[row], -0.2)

        ax = fig.add_subplot(gs[row, 1])
        for y, (k, _) in enumerate(ways):
            v = res[k]["false_calls"]
            ax.barh(y, v, 0.62, color=C["limit"])
            ax.text(v + 1, y, str(v), va="center", fontsize=5.5)
        ax.set_yticks([])
        ax.invert_yaxis()
        ax.set_xlim(0, 75)
        ax.set_xlabel("False calls")
        letter(ax, "bd"[row], -0.06)
    save(fig, "figure-8")
    return check, first


def figure9():
    d = load("region_scores_development.json")["spelling_in_small_groups"]
    names = {"standard": ("standard export", C["mono"]), "standard_keep": ("without its 10 kb limit", C["monox"]),
             "pathwalk": ("path-walk, defaults", C["pathwalk"]), "pathwalk_exact": ("path-walk, --exact", C["pathwalk"]),
             "mc": ("HPRC's route", C["mc"])}
    regions = list(d["regions"])
    chrom = [r.split("_")[0] for r in regions]
    assert all(v["people"] == 10 and set(v["mean_f1"]) == set(names) for v in d["regions"].values())
    write_csv("fig9a_mean_f1.csv", ["region_grch38", "panel", "mean_f1_pct"],
              [[r, p, v["mean_f1"][p]] for r, v in d["regions"].items() for p in names])
    against = [("standard", "standard\nexport"), ("standard_keep", "without its\n10 kb limit"), ("mc", "HPRC's\nroute")]
    gains = {o: d["differences"][f"pathwalk_exact minus {o}"] for o, _ in against}
    write_csv("fig9b_exact_minus_others.csv", ["compared_with"] + regions + ["mean", "sd_between_people", "sd_between_regions"],
              [[o] + g["by_region"] + [g["mean"], g["sd_between_people"], g["sd_between_regions"]] for o, g in gains.items()])
    trial = load("region_scores_development.json")["locityper"]  # ten genes, all methods against the main test's kind of truth
    assert trial["quality_limit"] is None
    methods = {p: (names[p][1], trial["panels"][p]) for p in ("standard", "pathwalk_exact", "mc")}
    methods["locityper"] = (C["sdsplit"], {"0": trial["by_quality_limit"]["0"]})
    genes = {m: {q: (100 * v["wrong findings"] / v["findings"], 100 * v["right copy"] / v["changes"]) for q, v in by.items()}
             for m, (_, by) in methods.items()}
    assert all(set(genes[m]) == {"0", str(int(d["quality_limit"][m]))} for m in methods if m != "locityper")
    changes = {v["changes"] for _, by in methods.values() for v in by.values()}
    assert len(changes) == 1
    write_csv("fig9c_ten_genes.csv", ["method", "quality_limit", "findings_wrong_pct", "changes_found_pct"],
              [[m, q, round(x, 2), round(y, 2)] for m, by in genes.items() for q, (x, y) in by.items()])

    fig = plt.figure(figsize=(WIDTH, 66 * MM))
    gs = fig.add_gridspec(1, 3, left=0.055, right=0.985, top=0.80, bottom=0.17, wspace=0.42, width_ratios=[1.2, 1, 1.1])
    ax = fig.add_subplot(gs[0])
    for j, (p, (lab, col)) in enumerate(names.items()):
        face = "white" if p == "pathwalk" else col
        ax.scatter([i + (j - 2) * 0.15 for i in range(len(regions))], [v["mean_f1"][p] for v in d["regions"].values()], s=20,
                   facecolor=face, edgecolor=col, linewidth=0.9, label=lab, zorder=3)
    ax.set_xticks(range(len(regions)))
    ax.set_xticklabels(chrom)
    ax.set_xlim(-0.5, len(regions) - 0.5)
    for x in (0.5, 1.5):
        ax.axvline(x, color="#dddddd", lw=0.5, zorder=1)
    ax.set_ylim(70, 96)
    ax.set_ylabel("Mean F1 over ten people (%)")
    fig.legend(*ax.get_legend_handles_labels(), ncol=5, loc="upper left", bbox_to_anchor=(0.045, 0.995), columnspacing=1.6)
    letter(ax, "a", -0.15)

    ax = fig.add_subplot(gs[1])
    ax.axhline(0, color="#bbbbbb", lw=0.5, zorder=1)
    for x, (o, lab) in enumerate(against):
        by = gains[o]["by_region"]
        ax.scatter([x] * 3, by, s=16, color=names[o][1], zorder=3)
        ax.hlines(gains[o]["mean"], x - 0.27, x - 0.09, color="#333333", lw=1)
        ax.text(x - 0.29, gains[o]["mean"], f"{gains[o]['mean']:+.1f}".replace("-", "\u2212"), ha="right", va="center", fontsize=5.5)
        for c, v in zip(chrom, by):
            ax.text(x + 0.09, v, c, va="center", fontsize=5, color="#555555")
    ax.set_xticks(range(3))
    ax.set_xticklabels([lab for _, lab in against], fontsize=5)
    ax.set_xlim(-0.65, 2.6)
    ax.set_ylabel("F1 of path-walk --exact minus\nthe other panel (points)")
    letter(ax, "b", -0.22)

    ax = fig.add_subplot(gs[2])
    for m, (col, _) in methods.items():
        pts = [genes[m][q] for q in sorted(genes[m], key=int)]  # without a limit first, then with the method's own
        ax.plot(*zip(*pts), color=col, lw=0.8, zorder=2)
        ax.scatter(*pts[-1], s=22, color=col, edgecolor=col, linewidth=0.9, zorder=3)
        if len(pts) > 1:
            ax.scatter(*pts[0], s=22, facecolor="white", edgecolor=col, linewidth=0.9, zorder=3)
    for m, lab, dx, dy, ha in (("standard", "standard export", 0, -0.75, "center"), ("pathwalk_exact", "path-walk, --exact", 0.4, -0.1, "left"),
                               ("mc", "HPRC's route", 0.1, 0.75, "right"), ("locityper", "Locityper", 0, -0.75, "center")):
        x, y = genes[m][max(genes[m], key=int)]
        ax.text(x + dx, y + dy, lab, ha=ha, va="center", fontsize=5, color="#333333")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=4.2, color="#555555", label="with the limit that the rule sets, if any"),
                       Line2D([], [], marker="o", ls="", ms=4.2, mfc="white", color="#555555", label="without a limit")], loc="upper right")
    ax.set_xlim(0, 12)
    ax.set_ylim(80, 94)
    ax.set_xlabel("Findings that are wrong (%)")
    ax.set_ylabel("Changes found in ten genes (%)")
    letter(ax, "c", -0.18)
    save(fig, "figure-9")
    return {"regions": regions, "f1": d["regions"], "gains": gains, "genes": genes, "changes": changes.pop(), "defaults": d["version_of_path_walk"]["defaults_minus_exact"]}


def figure10():
    d = load("gene_benchmark/gene_pairs_count.json")["assemblies"]
    genes = [g for g in d if g == "SMN"] + [g for g in d if d[g]["read"]] + [g for g in d if g != "SMN" and not d[g]["read"]]
    assert len(genes) == 11 and genes[0] == "SMN" and all(all(d[g]["meets"].values()) == d[g]["read"] for g in genes)
    label = {g: "SMN1" if g == "SMN" else g for g in genes}
    keys = ("named_by_the_next_40_kb_too", "same_name_there", "disease_gene_named_twice", "disease_gene_same_name", "named_by_10_kb",
            "named_copies_with_a_converted_stretch", "their_changes", "different_changes", "different_in_the_disease_gene")
    write_csv("fig10_gene_pairs.csv", ["disease_gene", "read"] + list(keys), [[label[g], d[g]["read"]] + [d[g][k] for k in keys] for g in genes])
    chosen = sum(d[g]["read"] for g in genes)
    ys = {g: i + 0.5 * (i > 0) + 0.5 * (i > chosen) for i, g in enumerate(genes)}  # control, chosen, not chosen

    fig = plt.figure(figsize=(WIDTH, 76 * MM))
    gs = fig.add_gridspec(1, 3, left=0.135, right=0.985, top=0.85, bottom=0.17, wspace=0.14, width_ratios=[1.25, 0.8, 1.1])
    axes = [fig.add_subplot(g) for g in gs]
    for ax in axes:
        ax.set_ylim(max(ys.values()) + 0.7, -0.7)
        ax.set_yticks(list(ys.values()))
        ax.set_yticklabels([label[g] for g in genes] if ax is axes[0] else [], style="italic")
        ax.tick_params(axis="y", length=0)
        ax.hlines(list(ys.values()), 0, 1, transform=ax.get_yaxis_transform(), color="#eeeeee", lw=0.5, zorder=0)
    for text, rows in (("control", genes[:1]), ("read next", genes[1:chosen + 1]), ("not read", genes[chosen + 1:])):
        axes[0].text(-0.27, sum(ys[g] for g in rows) / len(rows), text, transform=axes[0].get_yaxis_transform(), rotation=90 if len(rows) > 1 else 0,
                     ha="center", va="center", fontsize=5.5, color="#555555")

    ax = axes[0]
    ax.axvline(95, color=C["limit"], lw=0.7, ls="--", zorder=1)
    for g in genes:
        a, n, b, m = (d[g][k] for k in ("same_name_there", "named_by_the_next_40_kb_too", "disease_gene_same_name", "disease_gene_named_twice"))
        ax.scatter(100 * a / n, ys[g] - 0.16, s=16, color="#555555", zorder=3)
        ax.scatter(100 * b / m, ys[g] + 0.16, s=16, color=C["nopanel"], zorder=3)
        if a < 0.95 * n:
            ax.text(100 * a / n - 3, ys[g] - 0.16, f"{a} of {n}", ha="right", va="center", fontsize=5)
        if b < 0.95 * m:
            ax.text(100 * b / m + 3, ys[g] + 0.16, f"{b} of {m}", ha="left", va="center", fontsize=5)
    ax.set_xlim(0, 104)
    ax.set_xlabel("Copies given the same name by\nthe next 40 kb (%)")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=3.8, color="#555555", label="all copies"),
                       Line2D([], [], marker="o", ls="", ms=3.8, color=C["nopanel"], label="copies named as the disease gene"),
                       Line2D([], [], color=C["limit"], lw=0.7, ls="--", label="limit")],
              loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncol=1)
    letter(ax, "a", -0.3)

    ax = axes[1]
    for g in genes:
        k, n = d[g]["named_copies_with_a_converted_stretch"], d[g]["named_by_10_kb"]
        ax.barh(ys[g], 100 * k / n, height=0.62, color=C["pathwalk"], zorder=2)
        ax.text(100 * k / n + 2, ys[g], f"{k} of {n}", va="center", fontsize=5)
    ax.set_xlim(0, 100)
    ax.set_xlabel("Copies with a stretch of\nanother copy's bases (%)")
    letter(ax, "b", -0.06)

    ax = axes[2]
    ax.axvline(60, color=C["limit"], lw=0.7, ls="--", zorder=1)
    for key, col, face, lab in (("their_changes", "#555555", "#555555", "all, counted once per person"), ("different_changes", "#555555", "none", "different ones"),
                                ("different_in_the_disease_gene", C["nopanel"], "none", "different ones in the disease gene")):
        ax.scatter([d[g][key] for g in genes], [ys[g] for g in genes], s=16, facecolor=face, edgecolor=col, linewidth=0.8, label=lab, zorder=3)
    ax.set_xscale("log")
    ax.set_xlim(2, 3000)
    ax.set_xlabel("Changes that can be checked\nin twelve people (log scale)")
    ax.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.0))
    letter(ax, "c", -0.06)
    save(fig, "figure-10")
    return {"d": d, "genes": [label[g] for g in genes[1:chosen + 1]], "left": [label[g] for g in genes[chosen + 1:]]}


def figure11():
    """The main result at SMN: 32 new people, compared once."""
    d = load("gene_benchmark/smn_long_reads_main.json")
    ways = [("all molecules", "Molecules named first,\nall reads"), ("thinned to 30x", "The same, thinned to 30x"),
            ("thinned to 15x", "The same, thinned to 15x"), ("ordinary mapping, no names", "Ordinary mapping,\nno names")]
    ends = [("right gene", "right gene", C["nopanel"], "white"), ("wrong gene", "wrong gene", C["limit"], "white"),
            ("cannot tell", "found, gene unknown", "#bbbbbb", "#222222"), ("missed", "missed", "#666666", "white")]
    res = d["readings"]
    n = sum(res["all molecules"]["changes"].values())
    assert set(res) == {k for k, _ in ways} and all(sum(x["changes"].values()) == n for x in res.values())
    false = {k: sum(x["false_calls"].values()) for k, x in res.items()}
    genes, copies = d["gene_copy_numbers_that_agree_with_the_assembly"], d["number_of_copies_with_the_change"]
    counts = [("Copies of the gene", genes["agree"], genes["of"]), ("Copies that carry\na change", copies["right"], sum(copies.values()))]
    mean = {k: x["mean_over_people_percent"]["right gene"] for k, x in res.items()}
    write_csv("fig11_smn_main.csv", ["reading", "changes_checked"] + [e[0].replace(" ", "_") for e in ends] + ["false_calls", "mean_right_gene_pct", "ci95_low", "ci95_high"],
              [[k, n] + [res[k]["changes"][e[0]] for e in ends] + [false[k], *mean[k]] for k, _ in ways])
    write_csv("fig11d_copy_counts.csv", ["count", "agrees_with_the_assembly", "of"], [[lab.replace("\n", " "), a, b] for lab, a, b in counts])

    fig = plt.figure(figsize=(WIDTH, 88 * MM))
    top = fig.add_gridspec(1, 2, left=0.145, right=0.985, top=0.90, bottom=0.60, wspace=0.12, width_ratios=[2.6, 1])
    low = fig.add_gridspec(1, 2, left=0.145, right=0.985, top=0.43, bottom=0.10, wspace=0.62, width_ratios=[1.5, 1])
    ax = fig.add_subplot(top[0])
    for y, (k, _) in enumerate(ways):
        left = 0
        for key, lab, col, ink in ends:
            v = res[k]["changes"][key]
            ax.barh(y, 100 * v / n, 0.62, left=100 * left / n, color=col, edgecolor="white", linewidth=0.4, label=lab if y == 0 else None)
            if v / n > 0.02:  # a narrower piece has no room for its number, which is in the source data
                ax.text(100 * (left + v / 2) / n, y, f"{v:,}", ha="center", va="center", fontsize=5, color=ink)
            left += v
    ax.set_xlim(0, 100)
    ax.set_xlabel(f"Share of the {n:,} changes that can be checked (%)")
    fig.legend(*ax.get_legend_handles_labels(), ncol=4, loc="upper left", bbox_to_anchor=(0.138, 0.995))
    letter(ax, "a", -0.2)
    bx = fig.add_subplot(top[1])
    for y, (k, _) in enumerate(ways):
        bx.barh(y, false[k], 0.62, color=C["limit"])
        bx.text(false[k] + 2, y, str(false[k]), va="center", fontsize=5.5)
    bx.set_xlim(0, 160)
    bx.set_xlabel("False calls")
    letter(bx, "b", -0.06)
    cx = fig.add_subplot(low[0])
    for y, (k, _) in enumerate(ways):
        m, lo, hi = mean[k]
        col = C["mono"] if k.startswith("ordinary") else C["nopanel"]
        cx.plot([lo, hi], [y, y], color=col, lw=1.2)
        cx.plot(m, y, "o", ms=4, color=col)
        cx.text(m, y - 0.22, f"{m:.1f}", ha="center", va="bottom", fontsize=5.5)
    cx.set_xlim(80, 100.6)
    cx.set_xticks(range(80, 101, 5))
    cx.set_xlabel(f"Changes on the right gene, mean over {d['people']} people (%)")
    letter(cx, "c", -0.3)
    for axis in (ax, bx, cx):
        axis.set_yticks([] if axis is bx else range(len(ways)))
        if axis is not bx:
            axis.set_yticklabels([lab for _, lab in ways])
        axis.set_ylim(3.6, -0.6)
    dx = fig.add_subplot(low[1])
    for y, (lab, a, b) in enumerate(counts):
        dx.barh(y, 100, 0.5, color="#dddddd")
        dx.barh(y, 100 * a / b, 0.5, color=C["nopanel"])
        dx.text(50 * a / b, y, f"{a:,} of {b:,}", ha="center", va="center", fontsize=5.5, color="white")
    dx.set_yticks(range(2))
    dx.set_yticklabels([c[0] for c in counts])
    dx.set_ylim(1.6, -0.6)
    dx.set_xlim(0, 100)
    dx.set_xlabel("Same number as in the assembly (%)")
    letter(dx, "d", -0.48)
    save(fig, "figure-11")
    return d, n, false


def main_test_gains():
    """Path-walk minus another panel in each random region of the main test, and the steps with their intervals."""
    d = load("region_scores_main.json")
    steps = {x["against"]: x for x in d["score"]["steps"] if x["claim"] == "no worse" or x["against"] != "mc"}
    gains = {o: {r: v["f1"]["pathwalk_exact"] - v["f1"][o] for r, v in d["score"]["regions"].items() if o in v["f1"]} for o in steps}
    assert set(steps) == {"mc", "standard", "standard_keep"} and all(len(g) == steps[o]["regions"] for o, g in gains.items())
    assert steps["mc"]["tested"] and not any(x["shown"] for x in d["score"]["steps"]) and not any(steps[o]["tested"] for o in steps if o != "mc")
    return d, steps, gains


def figure12():
    """The main test of the duplicated regions: 60 random regions, 25 new people."""
    d, steps, gains = main_test_gains()
    names = {"mc": ("HPRC's route", C["mc"]), "standard": ("the standard export", C["mono"]), "standard_keep": ("the export without\nits 10 kb limit", C["monox"])}
    write_csv("fig12ab_gains.csv", ["region_grch38", "readable_group"] + [f"pathwalk_exact_minus_{o}" for o in names],
              [[r, v["group"]] + [round(gains[o][r], 2) if r in gains[o] else "" for o in names] for r, v in d["score"]["regions"].items()])
    write_csv("fig12c_steps.csv", ["against", "claim", "tested", "shown", "mean_gain", "ci95_low", "ci95_high", "regions_ahead", "regions_behind", "regions"],
              [[o, steps[o]["claim"], steps[o]["tested"], steps[o]["shown"], steps[o]["gain"], *steps[o]["interval"], steps[o]["regions_ahead"],
                steps[o]["regions_behind"], steps[o]["regions"]] for o in names])
    by = d["classes_in_the_random_regions"]
    kinds = [("single bases", "single\nbases", "found_by_vcfeval"), ("insertions and deletions under 50 bases", "indels under\n50 bases", "found_by_vcfeval"),
             ("50 bases to 1 kb", "50 bases\nto 1 kb", "found_by_vcfeval"), ("1 to 10 kb", "1 to\n10 kb", "tolerant"), ("over 10 kb", "over\n10 kb", "tolerant")]
    share = {}
    for panel in ("standard", "pathwalk_exact", "mc"):
        for k, _, how in kinds:
            c = (by[panel]["tolerant_rule"]["truth"] if how == "tolerant" else by[panel][how])[k]
            share[panel, k] = (c["matched"], c["all"])
    write_csv("fig12d_kinds_of_change.csv", ["panel", "kind", "found", "all"], [[p_, k, *v] for (p_, k), v in share.items()])

    fig = plt.figure(figsize=(WIDTH, 104 * MM))
    top = fig.add_gridspec(1, 2, left=0.075, right=0.985, top=0.935, bottom=0.60, wspace=0.22)
    low = fig.add_gridspec(1, 2, left=0.165, right=0.985, top=0.43, bottom=0.115, wspace=0.26, width_ratios=[1, 1.35])
    for i, o in enumerate(("mc", "standard")):
        ax = fig.add_subplot(top[i])
        ys = sorted(gains[o].values())
        ax.axhline(0, color="#999999", lw=0.5, zorder=1)
        ax.bar(range(1, len(ys) + 1), ys, 0.78, color=names[o][1], zorder=2)
        ax.set_xlim(0, len(ys) + 1)
        ax.set_ylim(-36, 24)
        ax.set_xticks([1, 10, 20, 30, 40, 50, 60])
        ax.set_xlabel("The 60 random regions, ordered by the difference")
        ax.set_ylabel(f"F1 of path-walk minus\n{names[o][0]} (points)")
        ax.text(0.03, 0.93, f"path-walk ahead in {steps[o]['regions_ahead']}, behind in {steps[o]['regions_behind']}", transform=ax.transAxes, fontsize=5.5, va="top")
        letter(ax, "ab"[i], -0.13)
    ax = fig.add_subplot(low[0])
    ax.axvline(0, color="#999999", lw=0.5, zorder=1)
    ax.axvline(-1, color=C["limit"], lw=0.8, ls=(0, (3, 2)), zorder=1)
    ax.text(-1.12, -0.62, "limit for\n\"no worse\"", ha="right", va="center", fontsize=5, color=C["limit"])
    for y, (o, (lab, col)) in enumerate(names.items()):
        lo, hi = steps[o]["interval"]
        ax.plot([lo, hi], [y, y], color=col, lw=1.4, zorder=2)
        ax.scatter(steps[o]["gain"], y, s=24, facecolor=col if steps[o]["tested"] else "white", edgecolor=col, linewidth=1.1, zorder=3)
        ax.text(steps[o]["gain"] + (0.25 if o == "mc" else 0), y - 0.2, f"{steps[o]['gain']:+.1f}".replace("-", "\u2212"), ha="center", va="bottom", fontsize=5.5)
    ax.set_yticks(range(3))
    ax.set_yticklabels(["against " + lab for lab, _ in names.values()])
    ax.set_ylim(2.5, -0.95)
    ax.set_xlim(-4.6, 6.4)
    ax.set_xlabel("Mean gain in F1 of path-walk (points)")
    letter(ax, "c", -0.44)
    ax = fig.add_subplot(low[1])
    for j, (panel, lab, col) in enumerate((("standard", "standard export", C["mono"]), ("pathwalk_exact", "path-walk, --exact", C["pathwalk"]), ("mc", "HPRC's route", C["mc"]))):
        vals = [100 * share[panel, k][0] / share[panel, k][1] for k, _, _ in kinds]
        xs = [i + (j - 1) * 0.27 for i in range(len(kinds))]
        ax.bar(xs, vals, 0.25, color=col, label=lab)
        for x, v in zip(xs, vals):
            ax.text(x, v + 1.5, f"{v:.0f}", ha="center", va="bottom", fontsize=5)
    ax.set_xticks(range(len(kinds)))
    ax.set_xticklabels([lab for _, lab, _ in kinds])
    ax.set_ylim(0, 100)
    ax.set_ylabel("Changes found (%)")
    ax.legend(ncol=3, loc="lower right", bbox_to_anchor=(1.0, 1.0), columnspacing=1.2)
    letter(ax, "d", -0.13)
    save(fig, "figure-12")
    return d, steps, gains, share


# ----------------------------------------------------------------- Plain pictures at the top of README.md
PLAIN = 140 * MM  # narrower than the numbered figures, so the same 6 to 7 pt text is larger on the page


def figure13():
    """Long reads at other gene pairs: before and after two repairs, the same development people."""
    runs = {"first": load("gene_benchmark/gene_pairs_reads_first.json")["genes"], "second": load("gene_benchmark/gene_pairs_reads_second.json")["genes"]}
    d = runs["first"]
    assert list(d) == list(runs["second"])
    genes = [g for g in d if g == "SMN"] + sorted((g for g in d if g != "SMN"), key=lambda g: d[g]["all"]["wrong"])
    label = {g: "SMN1" if g == "SMN" else g for g in genes}
    limits = {"wrong": 5, "found": 80}
    parts = (("all", "all copies"), ("disease_gene", "disease gene alone"))
    for run in runs.values():
        for g in genes:
            for part, _ in parts:
                x = run[g][part]
                assert (x["result"] == "pass") == (100 * x["wrong"] <= limits["wrong"] and 100 * x["found"] >= limits["found"])
                assert 100 * x["found"] >= 96  # the legend says so
    write_csv("fig13_gene_pairs_reads.csv", ["comparison", "disease_gene", "counted", "people", "judged_claims", "result", "wrong", "wrong_low", "wrong_high", "found", "found_low", "found_high"],
              [[name, label[g], lab, x["people"], x["judged_claims"], x["result"], x["wrong"], *x["wrong_interval"], x["found"], *x["found_interval"]]
               for name, run in runs.items() for g in genes for part, lab in parts for x in [run[g][part]]])

    ys = {g: i + 0.5 * (i > 0) for i, g in enumerate(genes)}  # the control stands apart
    fig = plt.figure(figsize=(WIDTH, 80 * MM))
    gs = fig.add_gridspec(1, 2, left=0.105, right=0.985, top=0.86, bottom=0.13, wspace=0.08)
    axes = [fig.add_subplot(g) for g in gs]
    for ax, (part, _) in zip(axes, parts):
        for g, y in ys.items():
            for name, dy, face in (("first", -0.17, "white"), ("second", 0.17, None)):
                x = runs[name][g][part]
                col = C["nopanel"] if x["result"] == "pass" else C["limit"]
                ax.plot([100 * v for v in x["wrong_interval"]], [y + dy] * 2, color=col, lw=1.1, zorder=2)
                ax.plot(100 * x["wrong"], y + dy, "o", ms=4, mec=col, mfc=face or col, zorder=3)
        ax.axvline(limits["wrong"], color="#444444", lw=0.7, ls=(0, (4, 2)), zorder=1)
        ax.set_ylim(max(ys.values()) + 0.7, -0.7)
        ax.set_yticks(list(ys.values()))
        ax.set_yticklabels([label[g] for g in genes] if part == "all" else [])
        ax.set_xlim(-0.8, 45)
        ax.text(5.7, -0.45, "limit: at most 5%", fontsize=5.5, color="#444444", va="center")
    axes[0].set_xlabel("Wrong claims, disease gene and its copies (%)")
    axes[1].set_xlabel("Wrong claims, disease gene alone (%)")
    dot = lambda col, face, lab: plt.Line2D([], [], ls="", marker="o", ms=4, mec=col, mfc=face, label=lab)
    fig.legend(handles=[dot("#666666", "white", "open: first comparison"), dot("#666666", "#666666", "filled: after two repairs, same people"),
                        dot(C["nopanel"], C["nopanel"], "within the limit"), dot(C["limit"], C["limit"], "over the limit")], ncol=4, loc="upper left", bbox_to_anchor=(0.098, 0.995))
    letter(axes[0], "a", -0.19)
    letter(axes[1], "b", -0.04)
    save(fig, "figure-13")
    return d, genes


def figure14():
    """The trial of smaller sites: rare long deletions set aside, development people."""
    d = load("region_cut_development.json")
    assert d["taken"] == "cut10000" and len(d["f1"]["mc"]) == d["regions"] and not d["left_out"]
    gain = {k: d["new"][k]["same_run"]["by_region"] for k in d["new"]}
    regions = sorted(gain["cut10000"], key=lambda g: gain["cut10000"][g])
    f1, diff = d["after_the_result"]["mean_f1"], d["after_the_result"]["differences"]
    f1_by = {"pathwalk_exact": d["f1"]["pathwalk_exact"], "mc": d["f1"]["mc"], **{k: x["f1"] for k, x in d["new"].items()}}
    write_csv("fig14a_by_region.csv", ["region", "people"] + [f"f1_{k}" for k in f1_by] + [f"gain_{k}" for k in gain],
              [[g, d["people"][g]] + [f1_by[k][g] for k in f1_by] + [gain[k][g] for k in gain] for g in regions])
    panels = [("pathwalk_exact", "path-walk", C["pathwalk"], "white"), ("cut100000", "path-walk, over 100 kb set aside", C["pathwalk"], "#9fd8c4"),
              ("cut10000", "path-walk, over 10 kb set aside", C["pathwalk"], C["pathwalk"]), ("mc", "HPRC's route", C["mc"], "white"),
              ("mc_cut10000", "HPRC's route, over 10 kb set aside", C["mc"], C["mc"])]
    write_csv("fig14b_mean_f1.csv", ["panel", "mean_f1"], [[k, f1[k]] for k, *_ in panels])
    same = {k: d["new"][k]["same_run"] for k in d["new"]}
    rows = [("Path-walk with the step\nminus without", same["cut10000"]["mean"], same["cut10000"]["interval_over_people"], same["cut10000"]["interval_over_regions"], C["pathwalk"]),
            ("HPRC's route with the step\nminus without", same["mc_cut10000"]["mean"], same["mc_cut10000"]["interval_over_people"], same["mc_cut10000"]["interval_over_regions"], C["mc"])]
    for lab, key in (("Path-walk with the step\nminus HPRC's without", "cut10000 minus mc"), ("Path-walk minus HPRC's,\nboth with the step", "cut10000 minus mc_cut10000")):
        rows.append((lab, diff[key]["mean"], diff[key]["people"], diff[key]["regions"], "#555555"))
    write_csv("fig14c_differences.csv", ["difference", "mean", "people_low", "people_high", "regions_low", "regions_high"], [[a.replace("\n", " "), m, *p, *q] for a, m, p, q, _ in rows])

    fig = plt.figure(figsize=(WIDTH, 108 * MM))
    ax = fig.add_axes([0.085, 0.63, 0.90, 0.315])
    xs = range(1, len(regions) + 1)
    ax.axhline(0, color="#999999", lw=0.5, zorder=1)
    ax.bar(xs, [gain["cut10000"][g] for g in regions], 0.68, color=C["pathwalk"], zorder=2, label="path-walk's panel")
    ax.plot(xs, [gain["mc_cut10000"][g] for g in regions], "o", ms=4, mfc=C["mc"], mec="white", mew=0.5, zorder=3, label="HPRC's panel, same step")
    ax.set_xlim(0.3, len(regions) + 0.7)
    ax.set_xticks([1, 5, 10, 15, 21])
    ax.set_xlabel(f"The {len(regions)} regions picked for the trial, ordered by path-walk's gain")
    ax.set_ylabel("Change in F1 (points)\nwhen calls over 10 kb are set aside")
    ax.legend(loc="upper left")
    letter(ax, "a", -0.075)
    low = fig.add_gridspec(1, 2, left=0.255, right=0.985, top=0.46, bottom=0.09, wspace=0.78)
    bx = fig.add_subplot(low[0])
    for y, (k, lab, col, face) in enumerate(panels):
        bx.plot(f1[k], y, "o", ms=5, mec=col, mfc=face)
        bx.text(f1[k] + 0.9, y, f"{f1[k]:.1f}", va="center", fontsize=5.5)
    bx.set_yticks(range(len(panels)))
    bx.set_yticklabels([x[1].replace(", ", ",\n") for x in panels])
    bx.set_ylim(len(panels) - 0.5, -0.5)
    bx.set_xlim(68, 85)
    bx.set_xticks(range(70, 86, 5))
    bx.set_xlabel("Mean F1 over the regions (%)")
    letter(bx, "b", -0.72)
    cx = fig.add_subplot(low[1])
    cx.axvline(0, color="#999999", lw=0.5, zorder=1)
    for y, (_, m, p, q, col) in enumerate(rows):
        cx.plot(q, [y, y], color=col, lw=0.7, zorder=2)
        cx.plot(p, [y, y], color=col, lw=2.4, zorder=2, solid_capstyle="butt")
        cx.plot(m, y, "o", ms=4, color=col, mec="white", mew=0.5, zorder=3)
        cx.text(m, y - 0.2, f"{m:+.1f}", ha="center", va="bottom", fontsize=5.5)
    cx.set_yticks(range(len(rows)))
    cx.set_yticklabels([x[0] for x in rows])
    cx.set_ylim(len(rows) - 0.5, -0.6)
    cx.set_xlim(-3, 19)
    cx.set_xlabel("Difference in F1 (points)")
    letter(cx, "c", -0.72)
    save(fig, "figure-14")
    return d


def tool_figure(name, color, result, number, right_axis, gap_axis, notes, ticks, which="with a gene that lies whole inside"):
    """Another program against path-walk on the genes of the main test."""
    key = name.lower()
    d = load(result)
    r = d["computed_a_second_time_and_described"]["random regions"]
    free, own = r["path-walk with limit 0"], r["path-walk with limit 10"]
    rows = [(f"{name},\nno limit", color, color, free["right copy"][key], free["wrong share of findings"][key]),
            ("Path-walk,\nno limit", C["pathwalk"], "white", free["right copy"]["path-walk"], free["wrong share of findings"]["path-walk"]),
            ("Path-walk,\nwith its limit", C["pathwalk"], C["pathwalk"], own["right copy"]["path-walk"], own["wrong share of findings"]["path-walk"])]
    write_csv(f"fig{number}a_methods.csv", ["method", "right_copy", "wrong_share_of_findings"], [[a.replace("\n", " "), x, w] for a, _, _, x, w in rows])
    arms = d["comparison"]["sets"]["random regions"]
    diffs = [(lab, arms[k]["arms"][key]["against_path_walk"]) for lab, k in (("Each with\nits own limit", "with each method's own limit"), ("No limit", "without a limit"))]
    assert all(x["level"] == 0.0167 and x["people"] == 25 and x["genes"] == r["genes"] for _, x in diffs)
    write_csv(f"fig{number}b_differences.csv", ["reading", "difference", "low", "high"], [[a.replace("\n", " "), x["difference"], *x["interval"]] for a, x in diffs])
    main = {g for part in load("region_main_regions.json")["random"].values() for g in part}
    by = {}
    for g, genes in d["genes_no_limit"]["each"].items():
        if g in main:
            n = sum(x[key]["changes"] for x in genes.values())
            by[g] = [len(genes), n] + [sum(x[m]["right copy"] for x in genes.values()) / n for m in (key, "pathwalk_exact")]
    gap = {g: 100 * (x[2] - x[3]) for g, x in by.items()}
    said = free["by region, points"]
    assert (len(gap), sum(v > 1 for v in gap.values()), sum(v < -1 for v in gap.values())) == (said["regions"], said["ahead by over 1"], said["behind by over 1"])
    order = sorted(gap, key=gap.get)
    write_csv(f"fig{number}c_by_region.csv", ["region", "genes_with_counts", "changes", f"right_copy_{key}", "right_copy_pathwalk"], [[g, *by[g]] for g in order])

    fig = plt.figure(figsize=(WIDTH, 98 * MM))
    top = fig.add_gridspec(1, 3, left=0.115, right=0.985, top=0.93, bottom=0.62, wspace=0.12, width_ratios=[1, 1, 1.05])
    axes = [fig.add_subplot(top[0]), fig.add_subplot(top[1])]
    for ax, i, lim, lab in ((axes[0], 3, right_axis, "Changes on the right copy (%)"), (axes[1], 4, (0, 21), "Findings that are wrong (%)")):
        for y, row in enumerate(rows):
            ax.plot(100 * row[i], y, "o", ms=5, mec=row[1], mfc=row[2])
            ax.text(100 * row[i] + 0.055 * (lim[1] - lim[0]), y, f"{100 * row[i] + 1e-6:.1f}", va="center", fontsize=5.5)
        ax.set_yticks(range(len(rows)))
        ax.set_yticklabels([x[0] for x in rows] if i == 3 else [])
        ax.set_ylim(len(rows) - 0.5, -0.5)
        ax.set_xlim(*lim)
        ax.set_xlabel(lab)
    letter(axes[0], "a", -0.40)
    p = top[2].get_position(fig)
    bx = fig.add_axes([p.x0 + 0.085, p.y0, p.width - 0.085, p.height])
    bx.axvline(0, color="#999999", lw=0.5, zorder=1)
    for y, (_, x) in enumerate(diffs):
        bx.plot([100 * v for v in x["interval"]], [y, y], color="#555555", lw=1.1, zorder=2)
        bx.plot(100 * x["difference"], y, "o", ms=4, color="#555555", zorder=3)
        bx.text(100 * x["interval"][1] + 0.4, y, f"{100 * x['difference']:+.1f}", va="center", fontsize=5.5)
    bx.set_yticks(range(len(diffs)))
    bx.set_yticklabels([x[0] for x in diffs])
    bx.set_ylim(len(diffs) - 0.5, -0.5)
    bx.set_xlim(*gap_axis)
    bx.set_xlabel(f"On the right copy, {name}\nminus path-walk (points)")
    letter(bx, "b", -0.42)
    cx = fig.add_axes([0.085, 0.10, 0.90, 0.36])
    cx.axhline(0, color="#999999", lw=0.5, zorder=1)
    cx.bar(range(1, len(order) + 1), [gap[g] for g in order], 0.7, color=[color if gap[g] > 0 else C["pathwalk"] for g in order], zorder=2)
    cx.set_xlim(0.3, len(order) + 0.7)
    cx.set_xticks([*ticks, len(order)])
    cx.set_xlabel(f"The {len(order)} random regions {which}, in order of the difference")
    cx.set_ylabel(f"On the right copy,\n{name} minus path-walk\n(points, no limit)")
    cx.text(len(order) * 0.55, notes[0], f"above 0: {name} is ahead", fontsize=5.5, color="#444444", ha="center")
    cx.text(len(order) * 0.55, notes[1], "below 0: path-walk is ahead", fontsize=5.5, color="#444444", ha="center")
    letter(cx, "c", -0.075)
    save(fig, f"figure-{number}")
    return r


def figure15():
    return tool_figure("Locityper", C["sdsplit"], "region_tools_genes_main.json", 15, (74, 88), (-2, 10.5), (22, -22), [1, 10, 20, 30, 40, 50])


def figure16():
    """Two trials on people used before: no limit on missing genotypes, and the two files of the smaller sites joined."""
    free, joined = load("region_missing_development.json"), load("region_joined_development.json")
    run = free["standard_without_the_limit"]["same_run"]
    gain = run["by_region"]
    assert run["answer"] == "open" and len(gain) == free["regions_of_the_sample"] and not joined["taken"]
    order = sorted(gain, key=gain.get)
    write_csv("fig16a_no_limit.csv", ["region", "f1_with_the_limit", "f1_without", "difference"], [[g, free["f1"]["standard"][g], free["f1"]["standard_all"][g], gain[g]] for g in order])
    arms = [(joined["arms"][k], lab, C[c]) for k, lab, c in (("cut10000_joined", "path-walk's panel", "pathwalk"), ("mc_cut10000_joined", "HPRC's panel", "mc"))]
    changed = sorted(arms[0][0]["regions_with_a_changed_genotype"], key=lambda g: arms[0][0]["same_run"]["by_region"][g])
    write_csv("fig16b_joined.csv", ["region", "pathwalk_difference", "hprc_difference"], [[g] + [a["same_run"]["by_region"][g] for a, _, _ in arms] for g in arms[0][0]["same_run"]["by_region"]])
    write_csv("fig16_means.csv", ["trial", "mean", "low", "high", "interval_over"],
              [["standard export without the limit", run["mean"], *run["interval_over_regions"], "regions"]] + [[f"joined file, {lab}", a["same_run"]["mean"], *a["same_run"]["interval_over_people"], "people"] for a, lab, _ in arms])

    fig = plt.figure(figsize=(WIDTH, 68 * MM))
    ax = fig.add_axes([0.075, 0.17, 0.40, 0.74])
    n = len(order)
    ax.axhline(0, color="#999999", lw=0.5, zorder=1)
    ax.bar(range(1, n + 1), [gain[g] for g in order], 0.68, color=C["mono"], zorder=2)
    ax.plot([n + 2.5] * 2, run["interval_over_regions"], color=C["limit"], lw=1.2, zorder=2)
    ax.plot(n + 2.5, run["mean"], "o", ms=4.5, color=C["limit"], zorder=3)
    ax.text(n + 2.5, run["interval_over_regions"][1] + 0.2, f"{run['mean']:+.1f}", ha="center", va="bottom", fontsize=5.5)
    ax.set_xlim(0.3, n + 3.6)
    ax.set_xticks([1, 5, 10, 15, n, n + 2.5])
    ax.set_xticklabels(["1", "5", "10", "15", str(n), "mean"])
    ax.set_xlabel(f"The {n} regions, in order of the change")
    ax.set_ylabel("Standard export without the 20% limit\nminus with it (points of F1)")
    letter(ax, "a", -0.17)
    bx = fig.add_axes([0.70, 0.17, 0.285, 0.74])
    bx.axvline(0, color="#999999", lw=0.5, zorder=1)
    for i, g in enumerate(changed + [None]):
        y = i + 0.6 * (g is None)
        for (a, lab, col), dy in zip(arms, (-0.14, 0.14)):
            r = a["same_run"]
            if g is None:
                bx.plot(r["interval_over_people"], [y + dy] * 2, color=col, lw=1.2, zorder=2)
            bx.plot(r["mean"] if g is None else r["by_region"][g], y + dy, "o", ms=4, color=col, mec="white", mew=0.4, zorder=3, label=lab if g is None else None)
    bx.set_yticks([*range(len(changed)), len(changed) + 0.6])
    bx.set_yticklabels([*changed, f"mean of all {arms[0][0]['regions']}"])
    bx.set_ylim(len(changed) + 1.2, -0.7)
    bx.set_xlim(-8, 8)
    bx.set_xlabel("Joined file minus two files\n(points of F1)")
    bx.legend(loc="upper right", bbox_to_anchor=(1.04, 1.0))
    letter(bx, "b", -0.66)
    save(fig, "figure-16")
    return free, joined


def figure17():
    """How many of a person's changes 40 to 100 panel haplotypes hold, counted from sequence without any read."""
    d = load("region_larger_development.json")
    reg, sizes = d["regions"], ["40", "60", "80", "100"]
    share, extra = {g: x["percent_in_none"] for g, x in reg.items()}, {n: sum(x["offered_and_in_none_of_the_ten"][n] for x in reg.values()) for n in ("40", "100")}
    fall = {g: x["40"] - x["100"] for g, x in share.items()}
    order = sorted(fall, key=fall.get, reverse=True)
    assert d["answer"] == "build" and abs(sum(fall.values()) / len(fall) - d["fall_mean"]) < 0.02 and abs(fall[order[len(order) // 2]] - d["fall_median"]) < 0.02
    write_csv("fig17a_share_in_none.csv", ["region", "true_changes", "haplotypes_of_40", "haplotypes_of_100"] + [f"percent_in_none_{n}" for n in sizes],
              [[g, reg[g]["true"], reg[g]["haplotypes"]["40"], reg[g]["haplotypes"]["100"]] + [share[g][n] for n in sizes] for g in order] + [["mean", "", "", ""] + [d["mean_percent_in_none"][n] for n in sizes]])
    write_csv("fig17b_fall.csv", ["region", "fall_points"], [[g, round(fall[g], 2)] for g in order] + [["mean", d["fall_mean"]], ["median", d["fall_median"]]])
    write_csv("fig17c_extra_changes.csv", ["haplotypes", "changes_that_none_of_the_ten_has"], list(extra.items()))

    fig = plt.figure(figsize=(WIDTH, 68 * MM))
    ax = fig.add_axes([0.065, 0.17, 0.29, 0.74])
    xs = [int(n) for n in sizes]
    for g in order:
        ax.plot(xs, [share[g][n] for n in sizes], color="#c4c4c4", lw=0.7, zorder=1, label="one region" if g == order[0] else None)
    mean = [d["mean_percent_in_none"][n] for n in sizes]
    ax.plot(xs, mean, "o-", color=C["limit"], lw=1.6, ms=4, mec="white", mew=0.5, zorder=3, label=f"mean of {len(reg)}")
    for x, y in ((xs[0], mean[0]), (xs[-1], mean[-1])):
        ax.text(x + (-1.5 if x == xs[0] else 1.5), y, f"{y + 1e-6:.1f}", ha="right" if x == xs[0] else "left", va="center", fontsize=5.5)
    ax.set_xlim(31, 109)
    ax.set_xticks(xs)
    ax.set_ylim(0, 11.5)
    ax.set_xlabel("Panel haplotypes")
    ax.set_ylabel("True changes that no\npanel haplotype has (%)")
    ax.legend(loc="upper right")
    letter(ax, "a", -0.19)
    bx = fig.add_axes([0.445, 0.17, 0.32, 0.74])
    bx.bar(range(1, len(order) + 1), [fall[g] for g in order], 0.68, color="#8f8f8f", zorder=2)
    for x, key, need in ((len(order) + 2.4, "fall_mean", 2.0), (len(order) + 4.8, "fall_median", 1.0)):
        bx.bar(x, d[key], 1.3, color=C["limit"], zorder=2)
        bx.plot([x - 1, x + 1], [need] * 2, color="black", lw=1.1, zorder=3, label="needed by the rule" if need == 2.0 else None)
        bx.text(x, d[key] + 0.08, f"{d[key] + 1e-6:.1f}", ha="center", va="bottom", fontsize=5.5)
    bx.set_xlim(0.3, len(order) + 6)
    bx.set_xticks([1, 5, 10, 15, len(order), len(order) + 2.4, len(order) + 4.8])
    bx.set_xticklabels(["1", "5", "10", "15", str(len(order)), "mean", "median"], rotation=0)
    for lab in bx.get_xticklabels()[-2:]:
        lab.set_rotation(45)
        lab.set_ha("right")
        lab.set_rotation_mode("anchor")
    bx.set_xlabel("The regions, in order of the fall")
    bx.set_ylabel("Fall from 40 to 100 haplotypes (points)")
    bx.legend(loc="upper right")
    letter(bx, "b", -0.17)
    cx = fig.add_axes([0.865, 0.17, 0.125, 0.74])
    for x, (n, v) in enumerate(extra.items()):
        cx.bar(x, v / 1000, 0.62, color="#8f8f8f")
        cx.text(x, v / 1000 + 0.6, f"{v:,}", ha="center", va="bottom", fontsize=5.5)
    cx.set_xticks([0, 1])
    cx.set_xticklabels(list(extra))
    cx.set_xlim(-0.6, 1.6)
    cx.set_ylim(0, 50)
    cx.set_xlabel("Panel haplotypes")
    cx.set_ylabel("Changes offered that none of\nthe ten people has (thousands)")
    letter(cx, "c", -0.62)
    save(fig, "figure-17")
    return d, extra


def figure18():
    return tool_figure("ctyper", C["ctyper"], "region_tools_genes_ctyper.json", 18, (74, 88), (-5.5, 10.5), (26, -36), [1, 10, 20, 30, 40], "with a gene that ctyper covers")


def overview():
    """Illustration without data: building in pieces (a), and why near-identical copies are hard (b)."""
    from matplotlib.patches import FancyBboxPatch
    ink, soft = "#333333", "#bbbbbb"
    piece = [C["windows0"], C["shift"], C["pathwalk"]]
    fig = plt.figure(figsize=(PLAIN, 74 * MM))

    def panel(rect, tag, title, w):
        ax = fig.add_axes(rect)
        ax.set(xlim=(0, w), ylim=(0, 10))
        ax.axis("off")
        ax.text(0, 9.9, tag, fontsize=8, fontweight="bold", va="top")
        ax.text(3.2, 9.8, title, fontsize=7, va="top", color=ink)
        return ax

    def bubble(ax, x0, x1, y, col, gap=0.0):
        """A small graph: one line that splits in two and joins again."""
        a, b = x0 + (x1 - x0) * 0.32, x0 + (x1 - x0) * 0.68
        ax.plot([x0 + gap, a], [y, y], color=col, lw=2.4, solid_capstyle="round")
        ax.plot([b, x1 - gap], [y, y], color=col, lw=2.4, solid_capstyle="round")
        for s in (1, -1):
            ax.plot([a, a + 1, b - 1, b], [y, y + 0.75 * s, y + 0.75 * s, y], color=col, lw=1.6, solid_joinstyle="round")

    def arrow(ax, x0, x1, y):
        ax.annotate("", (x1, y), (x0, y), arrowprops=dict(arrowstyle="-|>", lw=0.8, color=ink, mutation_scale=7))

    ax = panel([0.01, 0.52, 0.98, 0.47], "a", "Build in pieces: cut every genome at the same places, build one graph per piece, join them", 100)
    cuts = [1, 9.5, 18, 26.5]
    for y in (6.6, 5.2, 3.8):
        for i in range(3):
            ax.plot([cuts[i] + 0.35, cuts[i + 1] - 0.35], [y, y], color=piece[i], lw=2.6, solid_capstyle="butt")
    for x in cuts[1:3]:
        ax.plot([x, x], [3.0, 7.4], color=ink, lw=0.7, ls=(0, (3, 2)))
    ax.text(13.7, 1.7, "the same region\nin many genomes", ha="center", va="center", fontsize=6)
    arrow(ax, 28.5, 33.5, 5.2)
    for i, y in enumerate((7.0, 5.2, 3.4)):
        bubble(ax, 36, 53, y, piece[i])
    ax.text(44.5, 1.7, "one small graph per piece,\nbuilt at the same time", ha="center", va="center", fontsize=6)
    arrow(ax, 55.5, 60.5, 5.2)
    for i in range(3):
        bubble(ax, 63 + 12 * i, 75 + 12 * i, 5.2, piece[i])
    ax.text(81, 1.7, "one joined graph, compared with\na graph built in one go", ha="center", va="center", fontsize=6)

    ax = panel([0.01, 0.01, 0.98, 0.49], "b", "Near-identical copies: a short read fits both, a long read also shows what lies beside its copy", 100)
    ax.plot([2, 98], [5.4, 5.4], color=soft, lw=2.2, zorder=1)
    ax.plot([36, 47], [5.4, 5.4], color=piece[0], lw=5, solid_capstyle="butt", zorder=2)
    ax.plot([82, 93], [5.4, 5.4], color=piece[1], lw=5, solid_capstyle="butt", zorder=2)
    for x, name in ((14, "copy 1"), (60, "copy 2")):
        ax.add_patch(FancyBboxPatch((x, 4.65), 22, 1.5, boxstyle="round,pad=0,rounding_size=0.5", facecolor="#e6e6e6", edgecolor=ink, lw=0.7, zorder=3))
        ax.text(x + 11, 5.4, name, ha="center", va="center", fontsize=6.5, zorder=4)
    ax.plot([44.5, 51.5], [8.0, 8.0], color=C["limit"], lw=3, solid_capstyle="butt")
    ax.text(48, 8.4, "short read: which copy?", ha="center", va="bottom", fontsize=6, color=ink)
    for x0, x1 in ((44.2, 27), (51.8, 69)):
        ax.annotate("", (x1, 6.4), (x0, 7.9), arrowprops=dict(arrowstyle="-|>", lw=0.8, ls=(0, (3, 2)), color=C["limit"], mutation_scale=7))
    ax.plot([64, 82], [2.9, 2.9], color="#888888", lw=3, solid_capstyle="butt")
    ax.plot([82, 91], [2.9, 2.9], color=piece[1], lw=3, solid_capstyle="butt")
    ax.annotate("", (86.5, 4.6), (86.5, 3.3), arrowprops=dict(arrowstyle="-|>", lw=0.8, color=ink, mutation_scale=7))
    ax.text(77.5, 1.5, "long read: it reaches the sequence next to copy 2", ha="center", va="center", fontsize=6, color=ink)
    ax.text(16, 2.2, "A change found in the short read may lie\nin the disease gene or in its harmless copy", ha="left", va="center", fontsize=6, color=ink)
    save(fig, "overview")


def part1():
    arm = {n: load(f"tier4_runs/tier4_arm_n{n}_p90_rep1.json")["graphs"] for n in (6, 20, 40)}
    gb = {(n, g): None if arm[n][g]["missing"] else arm[n][g]["cost"]["max_peak_rss_mb"] / 1000 for n in arm for g in ("arm.mono", "arm.hotspots1m")}
    f1 = {g: arm[6][g]["truth_a10k"]["all"]["total"]["f1"] for g in ("arm.mono", "arm.hotspots1m")}
    write_csv("part1_pieces.csv", ["genome_copies", "build", "peak_memory_gb", "f1_against_assemblies"],
              [[n, g, "" if v is None else v, f1[g] if n == 6 else ""] for (n, g), v in gb.items()])
    fig = plt.figure(figsize=(PLAIN, 50 * MM))
    gs = fig.add_gridspec(1, 2, left=0.085, right=0.985, top=0.84, bottom=0.19, wspace=0.28, width_ratios=[1.9, 1])
    ax = fig.add_subplot(gs[0])
    for i, n in enumerate(arm):
        for dx, g, col, lab in ((-0.19, "arm.mono", C["mono"], "built in one go"), (0.19, "arm.hotspots1m", C["windows0"], "largest of 29 pieces")):
            v = gb[n, g]
            if v is None:
                ax.bar(i + dx, RUNNER_GB, 0.34, facecolor="white", edgecolor=col, linewidth=0.7, hatch="////", alpha=0.55)
                ax.text(i + dx, RUNNER_GB / 2, "no result", rotation=90, ha="center", va="center", fontsize=6.5,
                        bbox=dict(facecolor="white", edgecolor="none", pad=1))
            else:
                ax.bar(i + dx, v, 0.34, color=col, label=lab if i == 0 else None)
                ax.text(i + dx, v + 0.3, f"{v:.1f}", ha="center", va="bottom", fontsize=6.5)
    ax.axhline(RUNNER_GB, color=C["limit"], lw=0.7, ls=(0, (3, 2)))
    ax.text(-0.45, RUNNER_GB + 0.3, "memory of the machine", fontsize=6, color=C["limit"], va="bottom")
    ax.set_xticks(range(len(arm)))
    ax.set_xticklabels([f"{n} genome copies" for n in arm], fontsize=6.5)
    ax.set_xlim(-0.5, 2.5)
    ax.set_ylim(0, 19)
    ax.set_yticks(range(0, 17, 4))
    ax.set_ylabel("Peak memory (GB)", fontsize=6.5)
    fig.legend(*ax.get_legend_handles_labels(), ncol=2, loc="upper left", bbox_to_anchor=(0.075, 1.0), fontsize=6.5)
    letter(ax, "a", -0.12)
    ax = fig.add_subplot(gs[1])
    for i, (g, col) in enumerate((("arm.mono", C["mono"]), ("arm.hotspots1m", C["windows0"]))):
        ax.bar(i, f1[g], 0.5, color=col)
        ax.text(i, f1[g] + 0.015, f"{f1[g]:.3f}", ha="center", va="bottom", fontsize=6.5)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["in one go", "in pieces"], fontsize=6.5)
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(0, 1.12)
    ax.set_yticks([0, 0.5, 1])
    ax.set_ylabel("Accuracy (F1), 6 copies", fontsize=6.5)
    letter(ax, "b", -0.22)
    save(fig, "part-1")
    return f1


def part2():
    e1 = load("tier4_runs/tier4_hard_n6_p98_repe1.json")["graphs"]
    ways = [("in one go,\nstandard export", e1["r22.mono"]["truth_a10k"], C["mono"]), ("in pieces,\nstandard export", e1["r22.windows0"]["truth_a10k"], C["windows0"]),
            ("in one go,\npath-walk", e1["r22.mono"]["truth_pathwalk"], C["pathwalk"])]
    ways = [(lab, t["all"]["sd"]["f1"], col) for lab, t, col in ways]
    an = load("frontier_runs/frontier_realistic_rept2.json")["analysis"]
    pairs = sorted((an["in_sd_vcfeval"][p]["deconstruct"]["f1"], an["in_sd_vcfeval"][p]["pathwalk"]["f1"]) for p in an["people"])
    assert all(b > a for a, b in pairs)
    write_csv("part2_reading_the_graph.csv", ["panel", "label", "f1_standard_or_only", "f1_pathwalk"],
              [["a", lab.replace("\n", " "), v, ""] for lab, v, _ in ways] + [["b", f"person {i + 1}", a, b] for i, (a, b) in enumerate(pairs)])
    _, steps, gains = main_test_gains()
    write_csv("part2cd_sixty_regions.csv", ["region_grch38", "f1_points_ahead_of_standard_export", "f1_points_ahead_of_hprc_route"],
              [[x, round(gains["standard"][x], 2), round(gains["mc"][x], 2)] for x in gains["mc"]])
    fig = plt.figure(figsize=(PLAIN, 100 * MM))
    gs = fig.add_gridspec(1, 2, left=0.105, right=0.985, top=0.945, bottom=0.61, wspace=0.30, width_ratios=[1.25, 1])
    low = fig.add_gridspec(1, 2, left=0.105, right=0.985, top=0.42, bottom=0.10, wspace=0.24)
    for k, (o, lab, col) in enumerate((("standard", "the standard export", C["mono"]), ("mc", "HPRC's route", C["mc"]))):
        ax = fig.add_subplot(low[k])
        ys = sorted(gains[o].values())
        ax.axhline(0, color="#999999", lw=0.5, zorder=1)
        ax.bar(range(1, len(ys) + 1), ys, 0.78, color=col, zorder=2)
        ax.set_xlim(0, len(ys) + 1)
        ax.set_ylim(-36, 24)
        ax.set_xticks([1, 20, 40, 60])
        ax.set_xlabel(f"{len(ys)} regions, worst to best", fontsize=6.5)
        ax.set_ylabel(f"Path-walk minus\n{lab} (points)", fontsize=6.5)
        ax.text(0.2, 0.14, f"mean {steps[o]['gain']:.1f} (95% interval\n{steps[o]['interval'][0]:.1f} to +{steps[o]['interval'][1]:.1f})".replace("-", "\u2212"),
                transform=ax.transAxes, fontsize=6.5)
        letter(ax, "cd"[k], (-0.23, -0.2)[k])
    ax = fig.add_subplot(gs[0])
    for i, (_, v, col) in enumerate(ways):
        ax.bar(i, v, 0.58, color=col)
        ax.text(i, v + 0.012, f"{v:.2f}", ha="center", va="bottom", fontsize=6.5)
    ax.set_xticks(range(3))
    ax.set_xticklabels([w[0] for w in ways], fontsize=6.5)
    ax.set_ylim(0, 1.1)
    ax.set_yticks([0, 0.5, 1])
    ax.set_ylabel("Accuracy of variants inside\nduplicated DNA (F1)", fontsize=6.5)
    letter(ax, "a", -0.175)
    ax = fig.add_subplot(gs[1])
    for a, b in pairs:
        ax.plot([0, 1], [a, b], color=C["pathwalk"], lw=0.9, marker="o", ms=3)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["panel from the\nstandard export", "panel from\npath-walk"], fontsize=6.5)
    ax.set_xlim(-0.35, 1.35)
    ax.set_ylabel(f"Genotyping accuracy\n(F1), {len(pairs)} people", fontsize=6.5)
    letter(ax, "b", -0.24)
    save(fig, "part-2")


def part3():
    smn = load("gene_benchmark/smn_long_reads_main.json")["readings"]
    ways = [("usual mapping", smn["ordinary mapping, no names"]), ("name the copy\nfirst", smn["all molecules"])]
    false = [sum(r["false_calls"].values()) for _, r in ways]
    n = sum(ways[0][1]["changes"].values())
    ends = [("right_gene", "right gene", C["nopanel"], "white"), ("wrong_gene", "wrong gene", C["limit"], "white"),
            ("rest", "gene unknown or missed", "#bbbbbb", "#222222")]
    ways = [(lab, {"right_gene": r["changes"]["right gene"], "wrong_gene": r["changes"]["wrong gene"], "rest": r["changes"]["cannot tell"] + r["changes"]["missed"]}) for lab, r in ways]
    assert all(sum(r.values()) == n for _, r in ways)
    write_csv("part3_right_copy.csv", ["label", "right_gene", "wrong_gene", "gene_unknown_or_missed", "false_calls"],
              [[lab.replace("\n", " "), *r.values(), f] for (lab, r), f in zip(ways, false)])
    fig = plt.figure(figsize=(PLAIN, 46 * MM))
    gs = fig.add_gridspec(1, 2, left=0.13, right=0.965, top=0.80, bottom=0.22, wspace=0.12, width_ratios=[2.4, 1])
    ax = fig.add_subplot(gs[0])
    for y, (_, r) in enumerate(ways):
        left = 0
        for key, lab, col, inkc in ends:
            ax.barh(y, r[key], 0.56, left=left, color=col, edgecolor="white", linewidth=0.4, label=lab if y == 0 else None)
            if r[key] > 9:
                ax.text(left + r[key] / 2, y, f"{r[key]:,}", ha="center", va="center", fontsize=6.5, color=inkc)
            left += r[key]
    ax.set_yticks(range(2))
    ax.set_yticklabels([w[0] for w in ways], fontsize=6.5)
    ax.set_ylim(1.45, -0.45)
    ax.set_xlim(0, n)
    ax.set_xlabel(f"The {n:,} changes in SMN1 and SMN2 that can be checked", fontsize=6.5)
    fig.legend(*ax.get_legend_handles_labels(), ncol=3, loc="upper left", bbox_to_anchor=(0.12, 1.0), fontsize=6.5, columnspacing=1.2)
    letter(ax, "a", -0.2)
    ax = fig.add_subplot(gs[1])
    for y, f in enumerate(false):
        ax.barh(y, f, 0.56, color=C["limit"])
        ax.text(f + 3, y, str(f), va="center", fontsize=6.5)
    ax.set_yticks([])
    ax.set_ylim(1.45, -0.45)
    ax.set_xlim(0, 165)
    ax.set_xlabel("Changes reported\nthat are not there", fontsize=6.5)
    letter(ax, "b", -0.08)
    save(fig, "part-3")


def legend_md(f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, f18):
    an = f2["an"]
    lo, hi = an["bootstrap_ci95_mean"]
    mono6, hs = f1["mono6"], f1["hs"]
    lost = "; ".join(f"{g} replicate {r} at {ln} `-{p[0]} {p[1:]}`" for ln, p, g, r in f2["lost"]) or "none"
    return f"""# Figures

Generated by `python3 scripts/make_readme_figures.py`; do not edit by hand. Each panel's numbers are in
[`source-data/`](source-data/), copied from the result files named in the legend. The paper draft has its own
figure set in [`docs/paper/figures/`](../paper/figures/).

## The plain pictures of the top-level README

| Picture | Shows | Source |
|---|---|---|
| [overview.png](overview.png) | The two ideas of the project. An illustration without data | none |
| [part-1.png](part-1.png) | Memory and accuracy of the 31 Mb arm of chromosome 21, built in one go and in 29 pieces (F1 of all variants at 6 haplotypes) | `docs/results/tier4_runs/tier4_arm_n{{6,20,40}}_p90_rep1.json` |
| [part-2.png](part-2.png) | In-SD F1 at 22q11.2 (`-p 98`) by build and caller, in-SD genotype F1 of the 11 people of realistic test 2, and path-walk `--exact` minus two other panels in each of 60 random regions (ordered by the difference) | `docs/results/tier4_runs/tier4_hard_n6_p98_repe1.json`, `docs/results/frontier_runs/frontier_realistic_rept2.json`, `docs/results/region_scores_main.json` |
| [part-3.png](part-3.png) | Where the checkable changes at SMN1 and SMN2 end up, and the false calls | `docs/results/gene_benchmark/smn_long_reads_main.json` |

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

## Figure 3. Follow-up experiments on graph building

![Figure 3](figure-3.png)

**a**, E3, pre-registered. Paired change in path-walk in-SD F1 when the wfmash alignments are filtered before the graph is
built, `-p 95 -k 79`, {f3["e3"][0]["n"]} haplotypes. Points are medians, lines 95% intervals of the median. At 17q21.31, the
target, the positional filter gave {f3["e3"][0]["median"]:+.4f}; the rule asked for +0.05, so the claim was dropped.
**b**, E4, pre-registered. How well each score picks out the quarter of 10 kb windows where graph calls disagree most with
the truth (AUC, both loci, `-p 98 -k 311`; lines are 95% intervals from resampling 500 kb blocks). The excess-copy map reaches
{f3["e4"][0][1]["auc"]:.3f} against a bar of 0.70, and the SD annotation alone {f3["e4"][1][1]["auc"]:.3f}. The first three rows
are about `vg deconstruct` errors, the last about path-walk errors. **c**, E6, descriptive. Cost of 100-haplotype builds at
17q21.31 (`-p 98 -k 311`), divided by the monolithic build of the same replicate. Bars are replicate 1, open circles
replicate 2. Peak memory of the largest chunk is {f3["ratio"]["max_peak_rss_mb", "windows0", "rep1"]:.2f} of the monolithic
build. **d**, Distance between graphs of the same 100 haplotypes, as node splits and merges along the haplotype paths. Two
monolithic builds of one input differ by {f3["ed"]["mono_rep1_vs_rep2"]["D_per_mb"]:,.0f} per Mb. This counts node boundaries
and says nothing about accuracy. Lower rows have one point per replicate.
Data: `docs/results/frontier_runs/frontier_e3_p95k79_rep1.json`, `frontier_e4_rep1.json`, `frontier_e6.json`. Write-ups:
[FRONTIER_E3.md](../frontier/FRONTIER_E3.md), [FRONTIER_E4.md](../frontier/FRONTIER_E4.md),
[FRONTIER_E6.md](../frontier/FRONTIER_E6.md).

## Figure 4. Gene benchmark in development: SMN1/SMN2 and CYP2D6

![Figure 4](figure-4.png)

Nothing here is an accuracy result, and no final case has been opened. **a**, CYP2D6 pilot, {f4["before"]["A+"]["people"]} test
people, small variants in CYP2D6 and CYP2D7. All three panels use the same readout of short reads. By the rules written
beforehand (filled) A+ had {f4["before"]["A+"]["claims"]["correct"]} variants on the correct copy, B+
{f4["before"]["B+"]["claims"]["correct"]} and C+ {f4["before"]["C+"]["claims"]["correct"]}, C+ with
{f4["before"]["C+"]["claims"]["contradicted"]} wrong. The matching rule was changed for all panels after this result had been
seen; scored again (open), B+ and C+ are equal. The filled points stay the pilot's result. Four people cannot show a gain,
and the reference comes from the same kind of assembly as the panels. The y axis starts at 80%. **b**, Can a short piece of
sequence name the gene? For each gene, the largest share of its assembled copies that carry one 51-base sequence found in no
copy of the partner gene. The readout needs 90%. SMN1 and SMN2 miss it (31 and 71 bases give the same shares), so the SMN
question cannot be scored with short reads. The copies come from the 20 development people in the panel. **c**, Usable variants per person in people
the project had already used. Boxes span the quartiles, white lines the median, thin lines the full range.
**d**, Simulated power against the number of families, for a true gain of {100 * f4["sims"][0][1]["true_mean"]:.1f} points and a margin of
{100 * f4["sims"][0][1]["margin"]:.0f} point. The variant counts are those in **c**; the gain and the way the panels disagree come from
22q11.2, so the curves are optimistic. At most 59 candidate people qualify for SMN and 132 for CYP2D6, before relatives are grouped.
Data: `docs/results/gene_benchmark/pilot_gate_cyp2d6.json`, `marker_limits.json`, `smn_variant_count.json`,
`cyp2d6_variant_count.json`, `families_smn_counts_both.json`, `families_cyp2d6_counts_{{both,cyp2d6_only}}.json`. Write-ups:
[FRONTIER_GENE_PILOT_GATE.md](../frontier/FRONTIER_GENE_PILOT_GATE.md), [FRONTIER_GENE_ARMS.md](../frontier/FRONTIER_GENE_ARMS.md),
[FRONTIER_GENE_REFERENCE.md](../frontier/FRONTIER_GENE_REFERENCE.md), [FRONTIER_GENE_SCORING.md](../frontier/FRONTIER_GENE_SCORING.md).

## Figure 5. SMN1 and SMN2 with long reads: a count made before any read was opened

![Figure 5](figure-5.png)

Panels a-c are simulated. The {f5["copies"]} assembled SMN copies of {f5["people"]} development people were cut into invented molecules,
15 per gene copy, and each person's own copies were left out of the panels. They show what a read can place, not how well a
program calls variants in it. A variant counts as placed when at least three molecules name the right gene. **a**, Share placed
when all molecules have one length, with 5% errors and a margin of 3 differences before a panel names a molecule. Lines are the
first graph build, open circles the second. "No panel" uses only the 10 kb after the gene. **b**, The largest share of variants
that the path-walk panel places and the standard panel does not, over both graph builds, two error rates and three margins, for
reads of mixed length. It is one-sided: with short reads the standard panel also places variants that path-walk misses. At N50
100 kb the share is {f5["leads"][100, "A"]:.2f}%, and the reads alone place {f5["alone"]:.2f}%. "Without its 10 kb limit" leaves out the
`vcfbub -a 10000` filter. **c**, Share of variants at which three or more molecules carry the name of the wrong gene, with the settings of
**a**. One variant can have three right and three wrong molecules at once. Without the 10 kb limit the standard panel has
{f5["keep_wrong"][0]:.0f} to {f5["keep_wrong"][1]:.0f}% at N50 100 kb. **d**, People whose public long reads did not help build the reference assembly,
out of the 55 SMN candidates anchored at 20 kb. The new HPRC runs cover {f5["new"]}; adding the other nanopore sets, some of them
short or thin, gives {f5["any"]}. Sets overlap. These are counts from ID lists, and nobody is confirmed as eligible yet.
Data: `docs/results/gene_benchmark/molecule_reach.json`, `long_read_sets.json`. Write-ups:
[FRONTIER_GENE_LONG_READS_ARMS.md](../frontier/FRONTIER_GENE_LONG_READS_ARMS.md),
[FRONTIER_GENE_LONG_READS_DATA.md](../frontier/FRONTIER_GENE_LONG_READS_DATA.md),
[FRONTIER_GENE_LONG_READS_SCORING.md](../frontier/FRONTIER_GENE_LONG_READS_SCORING.md).

## Figure 6. Which duplicated regions short reads can test

![Figure 6](figure-6.png)

The readable shares are counted from the GRCh38 reference alone, without any person's data. The readable share is the part of a region's duplicated
bases that lies under at least one 31-base word found once in the genome. The rule, with its 20% cutoff, was merged before the
run. **a**, All {f6["n"]} regions with at least 100 kb of duplicated sequence, in steps of 5%. {f6["pass"]} pass and hold
{f6["pass_mb"]:.0f} of the {f6["mb"]:.0f} million duplicated bases. **b**, Four places with a known answer, and what the rule had to give
for each. All four came out as expected. *CYP2D6* had no share in the first run, because its copies are shorter than the list's
10 kb, and was then measured on the list of all segmental duplications. **c**, Length and share of every region,
on a logarithmic y axis. Regions could be drawn if they pass, are at most 1.5 Mb long and hold a gene that is at least half
duplicated; 22q11.2 and 17q21.31 were left out. The order is random (seed 42) in each of three groups of share. A
region was kept if both haplotypes of at least {f6["rule"]["people"]} of the {f6["rule"]["of"]} panel people cross it in one piece and short reads can still
read it there. The first kept region of a group is for development, the next {f6["random"]} (15, 20 and 25 by group) are
for the main test, and the other {f6["spare"]} are spare. {f6["failed"]} of the {f6["drawn"]} drawn regions failed (crosses), {f6["hard"][0]} of them among the {sum(f6["hard"])} with a share of 20 to 40%.
One more region (also a cross) failed on the assemblies of the 25 test people, where too little of it can be judged, and was replaced. The list is final since then. The random set therefore does not stand for
the regions with the most rearrangement. The second set of {f6["disease"]} holds regions with a gene that ClinVar names as the cause of a
disease (rings; {f6["both"]} of them are also in the random set). **d**, Smallest true mean gain of path-walk over another panel that would come out as "better" with 90% power,
with {f6["people"]} people and an assumed spread of {f6["sd_people"]:.0f} points between people in one region. When this was drawn nobody knew how much regions differ; the main test then measured {f12[1]["mc"]["sd_between_regions"]:.1f} points between them (Figure 12). If the
spread is 4 points, 9 regions can show a gain of {f6["power"][9, 4]:.1f} points and 30 a gain of {f6["power"][30, 4]:.1f}. **e**, The study's first step since 24
December 2026: is path-walk no worse than HPRC's route, meaning that the whole 95% interval of the mean difference lies above -1 point? The chance of
showing it with 30 regions, {f6["people"]} people and Test 2's spread of {f6["no_worse_sd"]} points between people, for four true differences. If the two are truly equal it is
{f6["chance"][0.0, 1]:.0f}% at a spread of 1 point between regions and {f6["chance"][0.0, 2]:.0f}% at 2. At 1 point behind, the edge of the margin, it is at most 2.5% by design. **d** and **e** show the first plan of 30 regions
and 50 people. The approved study has 60 random regions and 25 people; the write-up gives its numbers. Passing is necessary and not
sufficient: a word that is unique in the reference can be missing or repeated in other people. A failing region is not hopeless
either. The screen also splits 22q11.2, and its two largest blocks would fail alone. The share says nothing about whether
path-walk would do better there.
Data: `docs/results/region_screen.json`, `region_people_all.json`, `region_main_regions.json`, `region_study_size.json`. Write-ups:
[FRONTIER_DUPLICATED_REGIONS.md](../frontier/FRONTIER_DUPLICATED_REGIONS.md),
[FRONTIER_DUPLICATED_REGIONS_PANELS.md](../frontier/FRONTIER_DUPLICATED_REGIONS_PANELS.md),
[FRONTIER_DUPLICATED_REGIONS_SCORING.md](../frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md).

## Figure 7. How faithful the panels of the duplicated regions are

![Figure 7](figure-7.png)

**a** and **b** show the panels of the three development regions ({", ".join(r.replace("_", ":") for r in f7["regions"])}, GRCh38), built from 40 haplotypes of 20 people. No reads
are used here, so nothing says how well PanGenie genotypes with a panel. Each haplotype was cut into pieces of about 25
bases and compared with what the panel says about it. "HPRC's route" is a Minigraph-Cactus graph of the same people with its own VCF. It is not HPRC's
own panel, which holds other people. The other four come from one PGGB graph per region. **a**, Of the pieces in which the assembly
differs from GRCh38 ({", ".join(f"{n:,}" for n in f7["n"])}; slightly different numbers without the 10 kb limit), the share that the panel does not spell exactly as the
assembly does. HPRC's route keeps {f7["span"]["mc"][0]:.1f} to {f7["span"]["mc"][1]:.0f}%, path-walk with its defaults {f7["span"]["pathwalk"][0]:.1f} to {f7["span"]["pathwalk"][1]:.1f}% and the standard export
{f7["span"]["standard"][0]:.1f} to {f7["span"]["standard"][1]:.1f}%. On chr22 HPRC's route misses {f7["mc"][2]["all"] - f7["mc"][2]["recovered"]} pieces. Without the 10 kb limit the standard export changes by at most {f7["gap"]:.1f} points. **b**, All compared
pieces, also those equal to GRCh38. The standard export mostly has no genotype there. Path-walk with its defaults gives
another sequence at some pieces, from two known faults in its records that `--exact` repairs. A rule
written before the reads of the development people were opened picks `--exact` for the main test. **c**, The same share as in **a** for the {f7["main"]} regions of the main test, built with the same 20 people
before any test person had a genotype. The y axis is logarithmic above 0.1%. Over all regions path-walk with `--exact` keeps {f7["total"]["pathwalk_exact"]:.1f}% of the changed pieces, HPRC's route {f7["total"]["mc"]:.1f}%, the standard
export {f7["total"]["standard"]:.1f}% and the export without its 10 kb limit {f7["total"]["standard_keep"]:.1f}% of those in the {f7["built"]} regions where it could be built. Path-walk loses at most 1% in {f7["whole"]["pathwalk_exact"]} regions and HPRC's route in {f7["whole"]["mc"]}. In four regions of the
hardest group the export without the limit keeps only {f7["worst"][0]:.0f} to {f7["worst"][3]:.0f}%, a side effect of how it filters nested sites. A gain over it there should not be put down to the 10 kb limit alone.
Data: `docs/results/region_panels_development.json`, `region_panels_main.json`. Write-up:
[FRONTIER_DUPLICATED_REGIONS_PANELS.md](../frontier/FRONTIER_DUPLICATED_REGIONS_PANELS.md#result-the-62-regions-of-the-main-test).

## Figure 8. SMN1 and SMN2 read with real long reads

![Figure 8](figure-8.png)

Totals over people, read with public nanopore reads (HPRC, R10.4.1) and compared with their assemblies. In the first three rows each molecule is
first named SMN1 or SMN2, and changes are then called gene by gene. "Gene unknown" means that only molecules without a name show the change. The last row
maps the same reads in the ordinary way. **a**, **b**, The check. The steps had been repaired and frozen, and the limits written, before these people's reads were opened. Twelve
people were read, and {f8[0]["left_out"]["people"]} are left out by the rule that nobody else's published genotypes may fit a person's reads better. **a**, What became of the {f8[0]["changes_that_can_be_checked"]} changes from GRCh38 that can be
checked ({f8[0]["different_changes"]} different ones). As a mean over people {100 * f8[0]["check"]["found"]:.0f}% were found on the right gene ({100 * f8[0]["check"]["found_interval"][0]:.0f} to {100 * f8[0]["check"]["found_interval"][1]:.0f}% when people are resampled; the limit was 80%), and
{100 * f8[0]["check"]["wrong"]:.1f}% of the judged claims were wrong (the limit was 5%). With all twelve people the check passes too. **b**, Changes that were called and are not in the assemblies. **c**, **d**, The
same for {f8[1]["people_counted"]} development people before the repair, {f8[1]["changes_that_can_be_checked"]} changes. Their 15 changes without a gene or missed had one cause, which was then repaired.
The people of the check were chosen for an earlier panel and are not a random sample. The mask covers {100 * f8[0]["share_of_the_bases_of_both_genes_inside_the_mask"]:.0f}% of the bases of both genes in them. Of their {f8[0]["small_differences_in_the_assemblies"]} small
differences, {f8[0]["of_these_in_repeats_and_not_counted"]} lie in repeats and are not counted, and only {f8[0]["insertions_and_deletions_among_them"]} of those checked are insertions or deletions.
Data: `docs/results/gene_benchmark/smn_long_reads_check.json`, `smn_long_reads_development.json`. Write-up:
[FRONTIER_SMN_LONG_READS.md](../frontier/FRONTIER_SMN_LONG_READS.md#result-pass).

## Figure 9. First scores of the panels in duplicated regions

![Figure 9](figure-9.png)

**Development results.** Ten people of Test 2 in three regions ({", ".join(r.replace("_", ":") for r in f9["regions"])}, GRCh38), genotyped with PanGenie from ordinary 30x
reads. They set the design of the study and are no evidence for or against a panel. All panels hold the same 20 other people. **a**, Mean F1 over the ten people for changes of
up to 1 kb on duplicated bases, without a quality limit. The axis starts at 70%. The filled green points are path-walk with `--exact`, the open ones its
defaults, which are {-f9["defaults"]:.1f} points lower on average. The rule written beforehand therefore picks `--exact`. **b**, `--exact` minus each of three other panels, by region (points) and as a mean
(line). Against HPRC's route the mean is {f9["gains"]["mc"]["mean"]:.1f}, and people differ by {f9["gains"]["mc"]["sd_between_people"]:.1f} points (SD) inside a region.
**c**, The {f9["changes"]:,} changes in the ten genes of these regions, counted once for each person: how many are found on the right copy, and how many of the reported ones
are wrong. The y axis starts at 80%. Open points are without a quality limit, filled ones with the limit that the rule sets. The standard export needs none, and none on the list brings Locityper to 5% wrong findings, so it runs without one:
it finds {f9["genes"]["locityper"]["0"][1]:.1f}% and {f9["genes"]["locityper"]["0"][0]:.1f}% of its findings are wrong. More than half of that probably comes from the panel, because Locityper picks two whole haplotypes out of about 40.
**c** uses the kind of truth that the main test will have, made from our own alignments, while **a** and **b** use HPRC's alignments. Between the two a region's mean F1 moves by up to 1.9 points, and the panels move together
([comparison](../frontier/FRONTIER_DUPLICATED_REGIONS_GENOTYPES.md#how-much-a-score-depends-on-the-truth)).
Data: `docs/results/region_scores_development.json`. Write-up:
[FRONTIER_DUPLICATED_REGIONS_SCORING.md](../frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md#what-ten-development-people-show).

## Figure 10. Other disease genes with a near-identical copy

![Figure 10](figure-10.png)

**A count on assemblies, without any read.** It decides at which genes the long-read method of SMN is tried next, and says nothing about how well it works
there. Copies were found in the assemblies of 20 people used before (40 haplotypes) and named by the 10 kb beside them, the rule of SMN. Each row is one group of genes, labelled with its disease gene.
**a**, How often the 40 kb beyond those 10 kb give a copy the same name, for copies where they give one. The limit written beforehand is 95%, for all copies and for the disease gene. *NCF1* fails, and it is
not known which of the two stretches is right. SMN misses the limit too, with {f10["d"]["SMN"]["same_name_there"]} of {f10["d"]["SMN"]["named_by_the_next_40_kb_too"]}. It is read in any case, as the control. In copies where the two disagree, the reads and the reference
could name the same wrong gene, and no comparison between them would show it. **b**, Named copies that hold another copy's base at three or more distinguishing places in a row.
**c**, Differences from GRCh38 outside repeats in the twelve of the 20 people whose reads can be used. At least 60 are needed (filled points), and *HBA2* has {f10["d"]["HBA2"]["their_changes"]}. The other limits, on complete assemblies and named copies, are met by all eleven.
Twenty people are few, and none is known to have a disease of these genes.
Data: `docs/results/gene_benchmark/gene_pairs_count.json`. Write-up: [FRONTIER_GENE_PAIRS.md](../frontier/FRONTIER_GENE_PAIRS.md#result-of-the-count).

## Figure 11. SMN1 and SMN2 read with long reads in 32 new people

![Figure 11](figure-11.png)

The main result at SMN. {f11[0]["people"]} people who had not been used in this project were read once with public nanopore reads (HPRC, R10.4.1) and compared once with their
assemblies, with steps and settings fixed before. In the first three rows each molecule is first named SMN1 or SMN2 by the sequence beside the gene, and changes are then called gene by gene. The last row maps the same
reads in the ordinary way. It is described beside the method and not tested against it. **a**, What became of the {f11[1]:,} changes from GRCh38 that can be checked. They are {f11[0]["readings"]["all molecules"]["different_changes"]} different ones, so they are not {f11[1]:,}
independent tests. With all reads {f11[0]["readings"]["all molecules"]["changes"]["missed"]} are missed, all of them insertions or deletions in genes that the person has three or more times. **b**, Changes that were called and are not in the assemblies.
**c**, Share of the changes on the right gene as a mean over people, with 95% intervals. The axis starts at 80%. **d**, Counting copies works less well: how often the number of SMN1 or SMN2 copies, and the number of copies that carry a
change, are the same as in the assembly.
**What this does not show.** The method and the reference name a copy by the same 10 kb, so copies for which this rule gives the wrong name are not in these numbers. An error seen in none of {f11[0]["people"]} people could still occur in up to
{f11[0]["upper_limit_if_an_error_is_seen_in_nobody_percent"]:.0f}% of people. {f11[0]["changes_set_aside_because_the_reference_does_not_settle_them"]["out_of_scope"]} more differences from GRCh38 lie in places that are not judged, such as repeats. The people are not patients.
Data: `docs/results/gene_benchmark/smn_long_reads_main.json`. Write-up: [FRONTIER_SMN_LONG_READS.md](../frontier/FRONTIER_SMN_LONG_READS.md#result-in-32-new-people).

## Figure 12. The main test of the duplicated regions

![Figure 12](figure-12.png)

**Not settled.** {f12[1]["mc"]["regions"]} duplicated regions drawn at random and {f12[1]["mc"]["people"]} new people, genotyped with PanGenie from ordinary 30x short reads and scored once by rules written before. Positive numbers
mean that path-walk (`--exact`) is better. **a**, **b**, The difference in mean F1 in each region, against HPRC's route (Minigraph-Cactus) and against the standard export. **c**, Mean gains with 95% intervals. The first step
asked whether path-walk is no worse than HPRC's route, for which the whole interval had to lie above -1 point (dashed line). It does not, so testing ended there. Open points are descriptions and were not tested. The export without its 10 kb limit
could not be built in three regions, so its row has {f12[1]["standard_keep"]["regions"]}. **d**, Share of the changes found in these regions by kind of change, all people together. The first three kinds are matched by `vcfeval`, the last two
by the tolerant rule of the study. The standard export leaves out sites over 10 kb.
"Not settled" is not "equal": a loss of up to {-f12[1]["mc"]["interval"][0]:.1f} points against HPRC's route fits these data. Regions differ by {f12[1]["mc"]["sd_between_regions"]:.1f} points (SD), more than was planned for. The result
speaks for duplicated regions that assemblies cross in one piece and that short reads can partly read.
Data: `docs/results/region_scores_main.json`. Write-up: [FRONTIER_DUPLICATED_REGIONS_RESULT.md](../frontier/FRONTIER_DUPLICATED_REGIONS_RESULT.md).

## Figure 13. Long reads at eight other disease genes, before and after two repairs

![Figure 13](figure-13.png)

**Development people only.** Public long reads of twelve people used before (11 at *OTOA* and *IKBKG*), compared with their assemblies by limits set before. *SMN1* is the control. Open points are the first comparison, as run. Filled points are the same calls
after the repair of two faults in the programs. **The faults were found in these same people, so the filled points cannot show how well the method does in new people.**
**a**, Wrong claims on the disease gene and its copies together: changes on the wrong gene, on both genes when one has it, and changes that no copy has. The limits were set for these. **b**, The same on the disease gene alone. Calls without a gene name count there, because their molecules are placed there.
Lines are 95% intervals over people. The second limit, at least 80% of the changes found on the right gene, was kept everywhere: at least 96% were found in both comparisons.
A point at 0% without an interval only says that nothing wrong was seen: an error seen in none of 12 people could still occur in up to 26% of people.
Data: `docs/results/gene_benchmark/gene_pairs_reads_first.json` and `gene_pairs_reads_second.json`. Write-up: [FRONTIER_GENE_PAIRS.md](../frontier/FRONTIER_GENE_PAIRS.md#second-comparison-after-the-repair).

## Figure 14. The trial of smaller sites

![Figure 14](figure-14.png)

**Development only.** Ten people used before and {f14["regions"]} regions that were picked because the step changes path-walk's panel there, after their scores in the main test were known. The step sets rare calls over 10 kb aside in a second file, so that they no longer join the small sites under them.
**a**, Change in F1 in each region, for path-walk's panel (bars) and for HPRC's panel with the same step (points). **b**, Mean F1 of the five panels. The axis does not start at 0. **c**, Mean differences. Thick lines are 95% intervals over people, thin lines over regions.
Path-walk's gain with the step was tested by rules written before; the other three rows are descriptions. The regions favour path-walk, so nothing here says that it beats HPRC's route. F1 skips changes over 1,000 bases, and the calls set aside are all longer.
Data: `docs/results/region_cut_development.json`. Write-up: [FRONTIER_DUPLICATED_REGIONS_SITES.md](../frontier/FRONTIER_DUPLICATED_REGIONS_SITES.md#result).

## Figure 15. Locityper and path-walk on the genes of the main test

![Figure 15](figure-15.png)

**The 25 people of the main test, and the {f15["genes"]} genes that lie whole inside a window of {f15["regions"]} random regions.** Path-walk's panel (`--exact`) is read by PanGenie. Both methods got the same reads and were offered the same panel haplotypes.
**a**, Changes put on the right gene copy (the axis does not start at 0), and findings that are wrong. Path-walk gives up answers to its quality limit. Locityper runs without one, because no limit on the list brought its wrong findings down to 5% on the development people.
**b**, Difference on the right copy. The first row is the main reading of the rules. Lines are intervals over people at 5% divided by three tools. **c**, The same difference in each region, without a limit.
**The 6.5 points are no sign that Locityper is better,** because it answers nearly everywhere and more of its answers are wrong. The intervals speak for these regions and not for others. There is no test of which tool is best.
Six genes of these regions with a change in fewer than five people have no counts of their own in the file, so **c** leaves them out.
Data: `docs/results/region_tools_genes_main.json`. Write-up: [FRONTIER_DUPLICATED_REGIONS_TOOLS_RESULT.md](../frontier/FRONTIER_DUPLICATED_REGIONS_TOOLS_RESULT.md).

## Figure 16. Two trials that change nothing

![Figure 16](figure-16.png)

**Development only: ten people used before.** Neither trial changes the main test or supports a claim about other people or regions.
**a**, How much F1 the standard export gains in each of {f16[0]["regions_of_the_sample"]} regions if sites with over 20% missing genotypes are kept. Red: the mean with its 95% interval over regions, which reaches just below zero. By the rules the answer is open.
**b**, The two files of the trial of smaller sites joined into one, against the two files. Shown are the {len(f16[1]["arms"]["cut10000_joined"]["regions_with_a_changed_genotype"])} of {f16[1]["arms"]["cut10000_joined"]["regions"]} regions where joining changes a genotype of path-walk's panel. The mean is over all {f16[1]["arms"]["cut10000_joined"]["regions"]}, with its 95% interval over people.
The rules asked for a gain and for no region that loses more than 1 point, so the joined file is not taken. HPRC's panel is described only.
Data: `docs/results/region_missing_development.json`, `docs/results/region_joined_development.json`. Write-ups: [FRONTIER_DUPLICATED_REGIONS_MISSING.md](../frontier/FRONTIER_DUPLICATED_REGIONS_MISSING.md#result), [FRONTIER_DUPLICATED_REGIONS_JOINED.md](../frontier/FRONTIER_DUPLICATED_REGIONS_JOINED.md#result).

## Figure 17. What a larger panel could offer

![Figure 17](figure-17.png)

**Development only: ten people and {len(f17[0]["regions"])} regions used before.** The count reads assembled sequence. No graph was built, no reads were used and nobody was genotyped.
**a**, Share of the ten people's true single-base changes that no panel haplotype has. Such a change can't be found by genotyping. Grey: one region each. Red: the mean, {f17[0]["mean_percent_in_none"]["40"]:.2f}% at 40 haplotypes and {f17[0]["mean_percent_in_none"]["100"]:.2f}% at 100.
**b**, How far the share falls from 40 to 100 haplotypes in each region, with the mean and the median. Black lines: the falls that the rules, written before anything above 40 was counted, ask for.
**c**, The larger panel also offers more changes that none of the ten people has ({f17[1]["40"]:,} and {f17[1]["100"]:,} over all regions), and PanGenie has to choose among them.
**This says what a panel could offer, and only a trial with reads can show if genotypes get better.** The numbers of haplotypes are the ones drawn. A region of the largest panel held {min(x["haplotypes"]["100"] for x in f17[0]["regions"].values())} to 100.
Data: `docs/results/region_larger_development.json`. Write-up: [FRONTIER_DUPLICATED_REGIONS_LARGER_PANEL.md](../frontier/FRONTIER_DUPLICATED_REGIONS_LARGER_PANEL.md#result).

## Figure 18. ctyper and path-walk on the genes of the main test

![Figure 18](figure-18.png)

**The 25 people of the main test, and the {f18["genes"]} genes of {f18["regions"]} random regions that ctyper covers.** Path-walk's panel (`--exact`) is read by PanGenie. Both methods got the same reads. ctyper chooses from its authors' database, which holds none of these people, and path-walk from a panel of 16 to 20 people.
**a**, Changes put on the right gene copy (the axis does not start at 0), and findings that are wrong. Path-walk gives up answers to its quality limit. ctyper runs without one, because no limit on the list brought its wrong findings down to 5% on the development people.
**b**, Difference on the right copy. The first row is the main reading of the rules. Lines are intervals over people at 5% divided by three tools. **c**, The same difference in each region, without a limit.
**The {100 * f18["path-walk with limit 10"]["right copy"]["difference"]:.1f} points are no sign that ctyper is better,** because without a limit there is no clear difference. About a fifth of ctyper's wrong findings are only written differently, nearly all of them in one gene.
Figure 15 shows other genes, so the two figures can't be set side by side. The intervals speak for these regions and not for others.
Data: `docs/results/region_tools_genes_ctyper.json`. Write-up: [FRONTIER_DUPLICATED_REGIONS_TOOLS_RESULT.md](../frontier/FRONTIER_DUPLICATED_REGIONS_TOOLS_RESULT.md#ctyper).
"""


def main():
    theme()
    SRC.mkdir(parents=True, exist_ok=True)
    overview()
    part1()
    part2()
    part3()
    f1 = figure1()
    f2 = figure2()
    (OUT / "README.md").write_text(legend_md(f1, f2, figure3(), figure4(), figure5(), figure6(), figure7(), figure8(), figure9(), figure10(), figure11(), figure12(), figure13(), figure14(), figure15(), figure16(), figure17(), figure18()))
    print("wrote", ", ".join(sorted(p.name for p in OUT.iterdir())))


if __name__ == "__main__":
    main()
