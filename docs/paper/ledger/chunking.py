#!/usr/bin/env python3
"""Evidence ledger, chunking half. Run from the repo root: python3 docs/paper/ledger/chunking.py
Reads committed result files only (stdlib), computes every number, prints a markdown N-id table,
a write-up-vs-file check list, and the SHA-256 of every file read. Nothing is hard-coded as a result;
the only typed numbers are the *claims* inside chk() calls, which are compared with the files."""
import csv, glob, hashlib, itertools, json, os, statistics as st

RES = "docs/results"
SHA, ROWS, CHECKS, _cache = {}, [], [], {}


def load(f):
    p = f"{RES}/{f}"
    if p not in _cache:
        b = open(p, "rb").read()
        SHA[p] = hashlib.sha256(b).hexdigest()
        _cache[p] = json.loads(b)
    return _cache[p]


class V:  # value + where it came from
    def __init__(s, v, src): s.v, s.s = v, src


def R(f, *keys):
    """Value at keys; a list-valued key (e.g. ["rep1","rep2"]) gives a list of values and a <a|b> source."""
    pools = [k if isinstance(k, list) else [k] for k in keys]
    vals = []
    for combo in itertools.product(*pools):
        o = load(f)
        for k in combo:
            o = o[k]
        vals.append(o)
    src = f"{RES}/{f} " + "".join(f'["{"|".join(map(str, p))}"]' if len(p) > 1 else f'["{p[0]}"]' for p in pools)
    return V(vals if len(vals) > 1 else vals[0], src)


def C(val, calc, *vs):
    return V(val, f"computed: {calc}; from " + "; ".join(v.s for v in vs))


def fm(x, fmt):
    if x is None: return "-"
    if isinstance(x, str): return x
    if isinstance(x, list): return " ; ".join(fm(i, fmt) for i in x)
    if fmt == "s": return str(x)
    return format(x, fmt)


def add(what, unit, fmt, x, src=None):
    v, s = (x.v, x.s) if isinstance(x, V) else (x, src)
    txt = " / ".join(fm(i, fmt) for i in v) if isinstance(v, list) else fm(v, fmt)
    nid = f"N-C{len(ROWS) + 1:03d}"
    ROWS.append((nid, txt, unit, what, s))
    return v


def chk(doc, label, written, computed):
    """written: the number as the write-up prints it (string). computed: value from files (already in the write-up's unit)."""
    d = len(written.split(".")[1]) if "." in written else 0
    ok = abs(computed - float(written.replace(",", ""))) <= 0.5 * 10 ** -d + 1e-9
    CHECKS.append(("OK" if ok else "MISMATCH", doc, label, written, f"{computed:.{max(d,0)+2}f}"))


def pooled(f):
    num, den = {}, {}
    with open(f"{RES}/{f}") as fh:
        SHA[f"{RES}/{f}"] = hashlib.sha256(open(f"{RES}/{f}", "rb").read()).hexdigest()
        for r in csv.DictReader(fh, delimiter="\t"):
            num[r["gfa"]] = num.get(r["gfa"], 0) + int(r["revisit_bp"])
            den[r["gfa"]] = den.get(r["gfa"], 0) + int(r["path_bp"])
    return {g: num[g] / den[g] for g in num}


def refshare(f):
    out = {}
    with open(f"{RES}/{f}") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["path"].startswith("GRCh38"):
                out[r["gfa"]] = float(r["share"])
    return out


# ============================================================ PILOT (RECOMBINATION_CHUNKS.md; Table 5)
P = "recombination_chunks_comparison.json"
mb, wb, hb, h5 = R(P, "monolithic", "total_bp"), R(P, "windows", "total_bp"), R(P, "hotspots300k", "total_bp"), R(P, "hotspots", "total_bp")
mn, wn, hn, h5n = R(P, "monolithic", "nodes"), R(P, "windows", "nodes"), R(P, "hotspots300k", "nodes"), R(P, "hotspots", "nodes")
add("Pilot monolithic graph, nodes, chr21:20-21 Mb, 4 haps + GRCh38 (5 paths), -p 90 -s 5000 -K 19 -k 29, 1 run", "nodes", ",d", mn)
add("Pilot monolithic graph, node sequence", "bp", ",d", mb)
add("Pilot windows (400 kb, 50 kb overlap, 3 chunks), nodes", "nodes", ",d", wn)
add("Pilot windows, node sequence", "bp", ",d", wb)
add("Pilot hotspots300k (3 chunks, no overlap), nodes", "nodes", ",d", hn)
add("Pilot hotspots300k, node sequence", "bp", ",d", hb)
add("Pilot hotspots50 (10 chunks), nodes", "nodes", ",d", h5n)
add("Pilot hotspots50, node sequence", "bp", ",d", h5)
ew = add("Pilot extra nodes, windows minus monolithic (write-up: 14)", "nodes", "d", C(wn.v - mn.v, "windows nodes - mono nodes", wn, mn))
eh = add("Pilot extra nodes, hotspots300k minus monolithic (write-up: 5)", "nodes", "d", C(hn.v - mn.v, "hotspots300k nodes - mono nodes", hn, mn))
ebw = add("Pilot extra node sequence, windows minus monolithic (write-up: 4,723)", "bp", ",d", C(wb.v - mb.v, "windows total_bp - mono total_bp", wb, mb))
ebh = add("Pilot extra node sequence, hotspots300k minus monolithic (write-up: 14)", "bp", ",d", C(hb.v - mb.v, "hotspots300k total_bp - mono total_bp", hb, mb))
add("Pilot extra node sequence, hotspots50 minus monolithic", "bp", ",d", C(h5.v - mb.v, "hotspots50 total_bp - mono total_bp", h5, mb))
for k, lab in [("windows", "windows"), ("hotspots300k", "hotspots300k"), ("hotspots", "hotspots50")]:
    add(f"Pilot exact-match variant F1 vs monolithic (3,754 calls), {lab}", "F1", ".4f", R(P, k, "variants_vs_monolithic", "f1"))
    sv = R(P, k, "variants_by_class", "sv_50bp+")
    add(f"Pilot SVs (50 bp+) matched exactly, {lab}", "matched/total", "s", C(f'{sv.v["tp"]}/{sv.v["truth"]}', "tp/truth", sv))
    add(f"Pilot PGGB wall, all chunks summed, {lab}", "s", ".1f", R(P, k, "sum_wall_s"))
    add(f"Pilot PGGB wall, longest chunk, {lab}", "s", ".1f", R(P, k, "max_chunk_wall_s"))
    add(f"Pilot boundaries PASS / haplotypes identical, {lab}", "count", "s", C(f'{R(P,k,"boundaries_pass").v}/{R(P,k,"boundaries").v}; {R(P,k,"haplotypes_identical_to_monolithic").v}/{R(P,k,"haplotypes").v}', "fields", R(P, k, "boundaries_pass"), R(P, k, "haplotypes_identical_to_monolithic")))
add("Pilot monolithic wall", "s", ".1f", R(P, "monolithic", "wall_s"))
rs5 = R(P, "hotspots", "sum_wall_s").v / R(P, "hotspots300k", "sum_wall_s").v
rs6 = R(P, "hotspots", "sum_wall_s").v / R(P, "monolithic", "wall_s").v
add("Pilot total compute, 10 chunks / 3 hotspot chunks (write-up: 2.6x)", "ratio", ".1f", C(rs5, "hotspots50 sum_wall / hotspots300k sum_wall", R(P, "hotspots", "sum_wall_s"), R(P, "hotspots300k", "sum_wall_s")))
add("Pilot total compute, 10 chunks / monolithic wall (write-up: 5x)", "ratio", ".1f", C(rs6, "hotspots50 sum_wall / mono wall", R(P, "hotspots", "sum_wall_s"), R(P, "monolithic", "wall_s")))
chk("RECOMBINATION_CHUNKS", "extra nodes windows", "14", ew); chk("RECOMBINATION_CHUNKS", "extra nodes hotspots300", "5", eh)
chk("RECOMBINATION_CHUNKS", "extra bp windows", "4723", ebw); chk("RECOMBINATION_CHUNKS", "extra bp hotspots300", "14", ebh)
chk("RECOMBINATION_CHUNKS", "10-chunk / 3-chunk compute", "2.6", rs5); chk("RECOMBINATION_CHUNKS", "10-chunk / mono compute", "5.0", rs6)
chk("RECOMBINATION_CHUNKS", "mono F1 windows", "0.9975", R(P, "windows", "variants_vs_monolithic", "f1").v)

# ============================================================ TIER 1 (TIER1_CONTROLS.md; manuscript Tables 5-6, 3.2)
T = "tier1_controls.json"
REPS = ["rep1", "rep2", "rep3"]
KINDS = ["windows", "windows0", "hotspots300", "hotspots50"]
names = {"windows": "windows (50 kb overlap)", "windows0": "windows0", "hotspots300": "hotspots300", "hotspots50": "hotspots50"}
for k in KINDS:
    add(f"Tier 1 extra node sequence, {names[k]}, vs own-replicate monolithic, reps 1/2/3 (N=4 haps+GRCh38)", "bp", ",d", R(T, "replicates", REPS, k, "excess_bp"))
    add(f"Tier 1 extra node sequence within 10 kb of a cut (seam extra bp), {names[k]}, reps 1/2/3", "bp", ",d", R(T, "replicates", REPS, k, "excess_bp_within_10kb_of_cut"))
    add(f"Tier 1 truvari F1 vs monolithic, {names[k]}, reps 1/2/3", "F1", ".4f", R(T, "replicates", REPS, k, "truvari_f1"))
    add(f"Tier 1 truvari FN within 10 kb of a cut, {names[k]}, reps 1/2/3", "count", "d", R(T, "replicates", REPS, k, "truvari_fn_within_10kb"))
    add(f"Tier 1 CPU, all chunks, {names[k]}, reps 1/2/3", "s", ".0f", R(T, "replicates", REPS, k, "cpu_sum_s"))
    add(f"Tier 1 longest chunk wall, {names[k]}, reps 1/2/3", "s", ".0f", R(T, "replicates", REPS, k, "max_chunk_wall_s"))
    add(f"Tier 1 seams PASS / haplotypes identical, {names[k]}, rep1", "s", "s", C(f'{R(T,"replicates","rep1",k,"boundaries_pass").v}, {R(T,"replicates","rep1",k,"haplotypes_identical").v}', "fields", R(T, "replicates", "rep1", k, "boundaries_pass")))
    add(f"Tier 1 SVs (50 bp+) missed by truvari, {names[k]}, reps 1/2/3", "count", "d", R(T, "replicates", REPS, k, "truvari_sv_fn"))
mono = {r: load(T)["replicates"][r]["monolithic"] for r in REPS}
mref = R(T, "replicates", REPS, "monolithic", "nodes")
add("Tier 1 monolithic nodes, reps 1/2/3", "nodes", ",d", mref)
add("Tier 1 monolithic node sequence, reps 1/2/3", "bp", ",d", R(T, "replicates", REPS, "monolithic", "node_bp"))
add("Tier 1 monolithic wall, reps 1/2/3", "s", ".0f", R(T, "replicates", REPS, "monolithic", "wall_s"))
add("Tier 1 monolithic CPU, reps 1/2/3", "s", ".0f", R(T, "replicates", REPS, "monolithic", "cpu_s"))
dn = max(m["nodes"] for m in mono.values()) - min(m["nodes"] for m in mono.values())
db = max(m["node_bp"] for m in mono.values()) - min(m["node_bp"] for m in mono.values())
add("Replicate noise: spread of node count across 3 monolithic builds of the same input (write-up: 9)", "nodes", "d", C(dn, "max-min nodes over rep1-3", mref))
add("Replicate noise: spread of node sequence across 3 monolithic builds (write-up: 47)", "bp", "d", C(db, "max-min node_bp over rep1-3", R(T, "replicates", REPS, "monolithic", "node_bp")))
add("Tier 1 truvari F1 between monolithic builds: rep1v2 / rep1v3 / rep2v3", "F1", ".4f", R(T, "monolithic_vs_monolithic_truvari_f1", ["rep1_vs_rep2", "rep1_vs_rep3", "rep2_vs_rep3"]))
chk("TIER1", "node spread", "9", dn); chk("TIER1", "bp spread", "47", db)
for k in ["windows0", "hotspots300", "hotspots50"]:
    for r in REPS:
        z = load(T)["replicates"][r][k]["cpu_sum_s"] / mono[r]["cpu_s"]
    ratios = [load(T)["replicates"][r][k]["cpu_sum_s"] / mono[r]["cpu_s"] for r in REPS]
    add(f"Tier 1 CPU ratio chunked/monolithic (same replicate), {names[k]}, reps 1/2/3 (write-up: 3 chunks 1.3-1.4x, 10 chunks 2.4-2.6x)", "ratio", ".2f", C(ratios, "cpu_sum_s / monolithic cpu_s per rep", R(T, "replicates", REPS, k, "cpu_sum_s"), R(T, "replicates", REPS, "monolithic", "cpu_s")))
rp = load(T)["random_cuts"]
add("Random cut sets (n=20, seed 1): range of extra node sequence, recorded", "bp", "s", C(f'{rp["excess_bp_range"][0]} to {rp["excess_bp_range"][1]}', "stored range", R(T, "random_cuts", "excess_bp_range")))
rnd = [load(T)["replicates"]["rep1"][f"random_{i:02d}"] for i in range(1, 21)]
eb = [r["excess_bp"] for r in rnd]; f1r = [r["truvari_f1"] for r in rnd]
add("Random cut sets rep1: min / max extra node sequence (recomputed; write-up -93 to +163)", "bp", "d", C([min(eb), max(eb)], "min,max of random_01..20 excess_bp", R(T, "replicates", "rep1", "random_01", "excess_bp")))
add("Random cut sets rep1: median absolute extra node sequence (recomputed; write-up 26)", "bp", ".0f", C(st.median(abs(x) for x in eb), "median |excess_bp|", R(T, "replicates", "rep1", "random_01", "excess_bp")))
add("Random cut sets rep1: min / max truvari F1 (recomputed; write-up 0.9960 to 0.9999)", "F1", ".4f", C([min(f1r), max(f1r)], "min,max truvari_f1", R(T, "replicates", "rep1", "random_01", "truvari_f1")))
add("Random cut sets rep1: median truvari F1 (recomputed; write-up 0.9984)", "F1", ".4f", C(st.median(f1r), "median truvari_f1", R(T, "replicates", "rep1", "random_01", "truvari_f1")))
add("Random cut sets rep1 with near-cut excess = 0 (write-up: 18 of 20)", "sets", "d", C(sum(1 for r in rnd if r["excess_bp_within_10kb_of_cut"] == 0), "count excess_bp_within_10kb_of_cut == 0", R(T, "replicates", "rep1", "random_01", "excess_bp_within_10kb_of_cut")))
add("Random cut sets rep1: near-cut excess of the nonzero sets", "bp", "d", C([r["excess_bp_within_10kb_of_cut"] for r in rnd if r["excess_bp_within_10kb_of_cut"]], "nonzero near-cut values", R(T, "replicates", "rep1", "random_01", "excess_bp_within_10kb_of_cut")))
h8 = load(T)["replicates"]["rep1"]["hotspots300"]["excess_bp"]
add("Hotspots300 rep1 beats random sets on |extra node sequence| (write-up: 14 of 20; rule: >=19 of 20)", "sets", "d", C(sum(1 for x in eb if abs(x) > abs(h8)), "count |random excess| > |hotspots300 excess|", R(T, "replicates", "rep1", "hotspots300", "excess_bp")))
add("Hotspots300 rep1 truvari F1 (write-up 0.9985) vs random median", "F1", ".4f", R(T, "replicates", "rep1", "hotspots300", "truvari_f1"))
add("windows0 F1 > hotspots300 F1 in how many of 3 replicates (write-up: all 3)", "reps", "d", C(sum(1 for r in REPS if load(T)["replicates"][r]["windows0"]["truvari_f1"] > load(T)["replicates"][r]["hotspots300"]["truvari_f1"]), "count rep: windows0 f1 > hotspots300 f1", R(T, "replicates", REPS, "windows0", "truvari_f1"), R(T, "replicates", REPS, "hotspots300", "truvari_f1")))
for s in ["shift50", "shift100"]:
    add(f"Tier 1 {s} (1 run): extra node sequence / truvari F1", "bp ; F1", "s", C(f'{R(T,"replicates","rep1",s,"excess_bp").v} ; {R(T,"replicates","rep1",s,"truvari_f1").v:.4f}', "fields", R(T, "replicates", "rep1", s, "excess_bp"), R(T, "replicates", "rep1", s, "truvari_f1")))
    add(f"Tier 1 {s} (1 run): near-cut extra bp", "bp", "d", R(T, "replicates", "rep1", s, "excess_bp_within_10kb_of_cut"))
add("Tier 1 peak memory of chunked builds (min / max of reported per-chunking max) across all chunkings and reps", "MB", ".0f", C([min(load(T)["replicates"][r][k]["max_peak_rss_mb"] for r in REPS for k in KINDS), max(load(T)["replicates"][r][k]["max_peak_rss_mb"] for r in REPS for k in KINDS)], "min/max max_peak_rss_mb over reps x 4 chunkings (per-build counts '123 of 126' not in file)", R(T, "replicates", REPS, "windows0", "max_peak_rss_mb")))

# ============================================================ TIER 2 (TIER2.md; manuscript 3.2-3.5)
T2 = "tier2.json"
bug = load(T2)["seqwish_batch_bug"]["graph_length_bp"]
add("seqwish -B 10M (what pggb passes), 22q11.2 graph, rerun seqwish on saved alignments (write-up text: 12.3 Mb)", "bp", ",d", R(T2, "seqwish_batch_bug", "graph_length_bp", "r22", "10M"))
add("seqwish -B 30000000, 22q11.2 graph (write-up text: 4.3 Mb)", "bp", ",d", R(T2, "seqwish_batch_bug", "graph_length_bp", "r22", "30000000"))
add("seqwish -B 10M vs numeric, 22q11.2, in Mb (computed)", "Mb", ".2f", C([bug["r22"]["10M"] / 1e6, bug["r22"]["30000000"] / 1e6], "bp / 1e6", R(T2, "seqwish_batch_bug", "graph_length_bp", "r22", ["10M", "30000000"])))
for b in ["10M", "1000000", "2000000", "10000000", "30000000"]:
    add(f"seqwish -B {b}, 17q21.31 graph length", "bp", ",d", R(T2, "seqwish_batch_bug", "graph_length_bp", "r17", b))
for k in ["N5_fixed", "N40_fixed", "N40_rep1_default"]:
    add(f"chr21 monolithic check {k}: nodes / node sequence", "nodes ; bp", "s", C(f'{R(T2,"seqwish_batch_bug","chr21_mono_check",k,"nodes").v:,} ; {R(T2,"seqwish_batch_bug","chr21_mono_check",k,"bp").v:,}', "fields", R(T2, "seqwish_batch_bug", "chr21_mono_check", k, "nodes")))
chk("TIER2", "22q11.2 -B 10M graph, Mb (text says 12.3)", "12.3", bug["r22"]["10M"] / 1e6)
chk("TIER2", "22q11.2 numeric -B graph, Mb (text says 4.3)", "4.3", bug["r22"]["30000000"] / 1e6)
SC1 = lambda n: R(T2, "scaling_rep1", f"N{n}/rep1")
NS = [10, 20, 40]
CH = ["windows0", "hotspots300", "hotspots50"]
for n in NS:
    add(f"Tier 2 monolithic N={n} (+GRCh38), nodes, rep1 / rep2 (tier2.json scaling_rep1 / scaling_rep2)", "nodes", ",d", C([load(T2)["scaling_rep1"][f"N{n}/rep1"]["mono"]["nodes"], load(T2)["scaling_rep2"][f"N{n}"]["mono"]["nodes"]], "mono.nodes rep1, rep2", R(T2, "scaling_rep1", f"N{n}/rep1", "mono", "nodes"), R(T2, "scaling_rep2", f"N{n}", "mono", "nodes")))
    add(f"Tier 2 monolithic N={n}, node sequence, rep1 / rep2", "bp", ",d", C([load(T2)["scaling_rep1"][f"N{n}/rep1"]["mono"]["bp"], load(T2)["scaling_rep2"][f"N{n}"]["mono"]["bp"]], "mono.bp", R(T2, "scaling_rep1", f"N{n}/rep1", "mono", "bp")))
    for m, lab, unit, f_ in [("wall", "wall", "s", ".0f"), ("cpu", "CPU", "s", ".0f"), ("rss", "peak memory", "MB", ",.0f")]:
        add(f"Tier 2 monolithic N={n}, {lab}, rep1 / rep2", unit, f_, C([load(T2)["scaling_rep1"][f"N{n}/rep1"]["mono"][m], load(T2)["scaling_rep2"][f"N{n}"]["mono"][m]], f"mono.{m}", R(T2, "scaling_rep1", f"N{n}/rep1", "mono", m)))
    d_n = abs(load(T2)["scaling_rep1"][f"N{n}/rep1"]["mono"]["nodes"] - load(T2)["scaling_rep2"][f"N{n}"]["mono"]["nodes"])
    d_b = abs(load(T2)["scaling_rep1"][f"N{n}/rep1"]["mono"]["bp"] - load(T2)["scaling_rep2"][f"N{n}"]["mono"]["bp"])
    add(f"Replicate noise, N={n}: |nodes rep1 - rep2| / |bp rep1 - rep2| between two monolithic builds (Tier 2 pair)", "nodes ; bp", "s", C(f"{d_n} ; {d_b}", "abs differences", R(T2, "scaling_rep1", f"N{n}/rep1", "mono", "nodes"), R(T2, "scaling_rep2", f"N{n}", "mono", "nodes")))
    add(f"Monolithic rep1 vs rep2 truvari F1, N={n} (Tier 2)", "F1", ".4f", R(T2, "scaling_mono_rep1_vs_rep2_f1", f"N{n}"))
    for k in CH:
        a, b = load(T2)["scaling_rep1"][f"N{n}/rep1"][k], load(T2)["scaling_rep2"][f"N{n}"][k]
        for key, lab, unit, f_ in [("excess_bp_near", "extra node sequence within 10 kb of a cut (seam extra bp)", "bp", "d"), ("excess_bp_total", "extra node sequence total", "bp", "d"), ("f1", "truvari F1 vs own-replicate monolithic", "F1", ".4f"), ("fn_near", "truvari FN within 10 kb of a cut", "count", "d"), ("sv_fn", "SVs (50 bp+) missed", "count", "d"), ("cpu_sum", "CPU all chunks", "s", ",.0f"), ("max_wall", "longest chunk wall", "s", ".0f"), ("max_rss", "peak memory per chunk", "MB", ",.0f")]:
            add(f"Tier 2 N={n}, {k}, {lab}, rep1 / rep2", unit, f_, C([a[key], b[key]], f"{k}.{key} rep1, rep2", R(T2, "scaling_rep1", f"N{n}/rep1", k, key), R(T2, "scaling_rep2", f"N{n}", k, key)))
# near-cut spread over three-chunk layouts
nc = [load(T2)[s][key][k]["excess_bp_near"] for s, key in [("scaling_rep1", None)] for k in []] if False else None
n40 = {"rep1": load(T2)["scaling_rep1"]["N40/rep1"], "rep2": load(T2)["scaling_rep2"]["N40"]}
mono40 = {r: n40[r]["mono"] for r in n40}
for k in CH:
    add(f"CPU ratio chunked/monolithic at N=40, {k}, rep1 / rep2 (write-up: 0.98-1.04 for 3 chunks)", "ratio", ".2f", C([n40[r][k]["cpu_sum"] / mono40[r]["cpu"] for r in n40], "chunking cpu_sum / mono cpu", R(T2, "scaling_rep1", "N40/rep1", k, "cpu_sum"), R(T2, "scaling_rep1", "N40/rep1", "mono", "cpu")))
    add(f"Longest-chunk wall / monolithic wall at N=40, {k}, rep1 / rep2 (write-up: 39-42%)", "%", ".0f", C([100 * n40[r][k]["max_wall"] / mono40[r]["wall"] for r in n40], "100*max_wall/mono wall", R(T2, "scaling_rep1", "N40/rep1", k, "max_wall"), R(T2, "scaling_rep1", "N40/rep1", "mono", "wall")))
allc = [n40[r][k]["cpu_sum"] / mono40[r]["cpu"] for r in n40 for k in CH[:2]]
chk("TIER2", "N=40 3-chunk CPU ratio min (write-up 0.98)", "0.98", min(allc)); chk("TIER2", "N=40 3-chunk CPU ratio max (write-up 1.04)", "1.04", max(allc))
add("CPU, monolithic N=40, rep1 / rep2 (headline: 1,775 s at N=40)", "s", ",.0f", C([mono40[r]["cpu"] for r in n40], "mono.cpu", R(T2, "scaling_rep1", "N40/rep1", "mono", "cpu")))
add("Peak memory, monolithic N=40 vs chunked builds (max of three chunkings), rep1 / rep2", "MB", ",.0f", C([[mono40[r]["rss"], max(n40[r][k]["max_rss"] for k in CH)] for r in n40], "[mono.rss, max chunk max_rss]", R(T2, "scaling_rep1", "N40/rep1", "mono", "rss")))
# hard regions
HR = "hard_regions_fixed_batch"
for reg in ["r17", "r22"]:
    nm = {"r17": "17q21.31", "r22": "22q11.2"}[reg]
    add(f"{nm} monolithic node sequence (numeric -B), rep1 / rep2", "bp", ",d", R(T2, HR, [f"{reg}/rep1", f"{reg}/rep2"], "mono", "bp"))
    add(f"{nm} monolithic peak memory, rep1 / rep2", "MB", ",.0f", R(T2, HR, [f"{reg}/rep1", f"{reg}/rep2"], "mono", "rss"))
    add(f"{nm} monolithic CPU, rep1 / rep2", "s", ",.0f", R(T2, HR, [f"{reg}/rep1", f"{reg}/rep2"], "mono", "cpu"))
    add(f"Monolithic rep1 vs rep2 truvari F1, {nm} (Tier 2)", "F1", ".4f", R(T2, "hard_regions_mono_rep1_vs_rep2_f1", reg))
    for k in ["windows0", "hotspots300"]:
        for key, lab, unit, f_ in [("excess_bp_total", "extra node sequence total", "bp", ",d"), ("excess_bp_near", "extra node sequence within 10 kb of a cut", "bp", "d"), ("f1", "truvari F1 vs monolithic", "F1", ".3f"), ("sv_fn", "SVs (50 bp+) missed", "count", "d"), ("cpu_sum", "CPU all chunks", "s", ",.0f"), ("max_rss", "peak memory per chunk", "MB", ",.0f")]:
            add(f"Tier 2 {nm} {k}: {lab}, rep1 / rep2 (-p 90, 4 haps + GRCh38, numeric -B)", unit, f_, R(T2, HR, [f"{reg}/rep1", f"{reg}/rep2"], k, key))
        pct = [100 * load(T2)[HR][f"{reg}/{r}"][k]["excess_bp_total"] / load(T2)[HR][f"{reg}/{r}"]["mono"]["bp"] for r in ["rep1", "rep2"]]
        add(f"SD extra sequence: {nm} {k} extra node sequence as % of own monolithic (write-up: about 6.5%), rep1 / rep2", "%", ".1f", C(pct, "100*excess_bp_total/mono.bp", R(T2, HR, [f"{reg}/rep1", f"{reg}/rep2"], k, "excess_bp_total"), R(T2, HR, [f"{reg}/rep1", f"{reg}/rep2"], "mono", "bp")))
add("impg lace identical to our stitch (Tier 1 data)", "text", "s", R(T2, "impg", "lace_identical_to_stitch"))
add("impg partition first cut identical", "text", "s", R(T2, "impg", "partition_first_cut_identical"))
for m in ["HapMapII", "PyrhoYRI", "PyrhoCEU", "PyrhoCHB", "DeCodeSexAveraged"]:
    r = load(T2)["map_robustness"]["results"][f"{m}_x5"]
    add(f"Recombination map {m}, 5x threshold: hotspots in region ; haploblock cuts within 5 kb ; random mean ; p", "n ; share ; share ; p", "s", C(f'{r["hotspots_in_region"]} ; {r["haploblock_cuts_within_5kb"]:.2f} ; {r["random_cuts_within_5kb_mean"]:.2f} ; {r["p_value"]}', "fields (19 cuts vs 1,000 random sets)", R(T2, "map_robustness", "results", f"{m}_x5", "p_value")))
for n in NS:
    s = load(T2)["block_compression"]["summary"][str(n)]
    add(f"Block compression N={n}: hotspot-block duplicate fraction ; random median (min-max) ; random layouts with more duplication", "fraction", "s", C(f'{s["hotspot_blocks"]:.3f} ; {s["random_median"]:.3f} ({s["random_min"]:.3f}-{s["random_max"]:.3f}) ; {s["random_layouts_more_duplicated"]} of {s["random_layouts"]}', "fields", R(T2, "block_compression", "summary", str(n), "hotspot_blocks")))

# ============================================================ TIER 3 (TIER3.md; manuscript 3.4-3.7)
T3 = "tier3.json"
RUN = lambda k: load(T3)["runs"][k]
RG = {"r21": "chr21 1 Mb", "r17": "17q21.31", "r22": "22q11.2"}
def t(reg, rep, g, cut, scope, part, m, p98=False):
    key = f"p98/{reg}/{rep}" if p98 else f"{reg}/{rep}"
    return R(T3, "runs", key, g, cut, scope, part, m)
for reg in ["r21", "r17", "r22"]:
    for g in (["monolithic", "windows0", "hotspots300"] if reg == "r21" else ["monolithic", "windows0", "sdgroup"]):
        for scope, part, lab in [("all", "total", "F1 all variants"), ("all", "sd", "F1 inside SDs"), ("all", "other", "F1 outside SDs"), ("sv", "total", "SV F1")]:
            if reg == "r21" and part == "sd": continue
            add(f"Tier 3 truth {lab}, {RG[reg]}, {g}, -p 90 -s 5000 -K 19 -k 29, vcfbub -a 100000, 4 haps (HG00673, HG00733) + GRCh38, rep1 / rep2", "F1", ".3f", R(T3, "runs", [f"{reg}/rep1", f"{reg}/rep2"], g, "truth", scope, part, "f1"))
for reg in ["r17", "r22"]:
    for g in ["monolithic", "windows0", "sdgroup"]:
        for scope, part, lab in [("all", "total", "F1 all"), ("all", "sd", "F1 in SDs"), ("sv", "total", "SV F1")]:
            add(f"Tier 3 truth {lab}, {RG[reg]}, {g}, -p 90, vcfbub -a 10000, rep1", "F1", ".3f", t(reg, "rep1", g, "truth_a10k", scope, part, "f1"))
for reg in ["r17", "r22"]:
    for g in ["monolithic", "windows0"]:
        for scope, part, lab in [("all", "total", "F1 all"), ("all", "sd", "F1 in SDs"), ("sv", "total", "SV F1")]:
            add(f"Tier 3 truth {lab}, {RG[reg]}, {g}, -p 98 -s 10000 -k 47, vcfbub -a 100000 / -a 10000, rep1 only", "F1", ".3f", C([t(reg, "rep1", g, c, scope, part, "f1", True).v for c in ["truth", "truth_a10k"]], "truth.f1, truth_a10k.f1", t(reg, "rep1", g, "truth", scope, part, "f1", True)))
for reg in ["r21"]:
    for g in ["monolithic", "windows0"]:
        for scope, part, lab in [("all", "total", "F1 all"), ("sv", "total", "SV F1")]:
            add(f"Tier 3 truth {lab}, {RG[reg]}, {g}, -p 98 (E5), vcfbub -a 100000, rep1 only", "F1", ".3f", t(reg, "rep1", g, "truth", scope, part, "f1", True))
r22 = lambda g, c="truth", rep="rep1", p98=False, scope="all", part="sd", m="recall": t("r22", rep, g, c, scope, part, m, p98)
add("22q11.2 in-SD recall, monolithic vs windows0, -p 90, -a 100000 (write-up: 0.660 vs 0.933)", "recall", ".3f", C([r22("monolithic").v, r22("windows0").v], "sd.recall", r22("monolithic")))
add("22q11.2 in-SD precision, monolithic vs windows0, -p 90, -a 100000 (write-up: 0.790 vs 0.941)", "precision", ".3f", C([r22("monolithic", m="precision").v, r22("windows0", m="precision").v], "sd.precision", r22("monolithic", m="precision")))
add("22q11.2 in-SD recall, monolithic, -a 10000 (write-up: 0.821)", "recall", ".3f", r22("monolithic", "truth_a10k"))
add("22q11.2 in-SD recall, monolithic rep2 (write-up: 0.651), rep1 0.660", "recall", ".3f", R(T3, "runs", ["r22/rep1", "r22/rep2"], "monolithic", "truth", "all", "sd", "recall"))
add("22q11.2 SV recall, monolithic vs windows0 (write-up: 0.68 vs 0.89); SV precision (0.86 vs 0.75)", "recall ; precision", "s", C(f'{t("r22","rep1","monolithic","truth","sv","total","recall").v:.2f} vs {t("r22","rep1","windows0","truth","sv","total","recall").v:.2f} ; {t("r22","rep1","monolithic","truth","sv","total","precision").v:.2f} vs {t("r22","rep1","windows0","truth","sv","total","precision").v:.2f}', "whole-region sv.total recall and precision", t("r22", "rep1", "monolithic", "truth", "sv", "total", "recall")))
add("22q11.2 truth SV count (tp_base+fn, whole region, 4 haps; write-up: 103)", "SVs", "d", C(t("r22", "rep1", "monolithic", "truth", "sv", "total", "tp_base").v + t("r22", "rep1", "monolithic", "truth", "sv", "total", "fn").v, "tp_base+fn", t("r22", "rep1", "monolithic", "truth", "sv", "total", "tp_base")))
add("17q21.31 truth SV count (whole region; write-up: 9) and inside SDs (write-up: 5)", "SVs", "s", C(f'{t("r17","rep1","monolithic","truth","sv","total","tp_base").v + t("r17","rep1","monolithic","truth","sv","total","fn").v} ; {t("r17","rep1","monolithic","truth","sv","sd","tp_base").v + t("r17","rep1","monolithic","truth","sv","sd","fn").v}', "tp_base+fn", t("r17", "rep1", "monolithic", "truth", "sv", "total", "tp_base")))
add("17q21.31 SV false positives inside SDs, monolithic vs windows0 (write-up: 2 vs 7)", "count", "d", C([t("r17", "rep1", "monolithic", "truth", "sv", "sd", "fp").v, t("r17", "rep1", "windows0", "truth", "sv", "sd", "fp").v], "sv.sd.fp", t("r17", "rep1", "monolithic", "truth", "sv", "sd", "fp")))
add("17q21.31 in-SD precision / recall, monolithic vs windows0 (write-up: 0.50/0.63 precision, recall 0.85 both)", "precision ; recall", "s", C(f'{t("r17","rep1","monolithic","truth","all","sd","precision").v:.2f} vs {t("r17","rep1","windows0","truth","all","sd","precision").v:.2f} ; {t("r17","rep1","monolithic","truth","all","sd","recall").v:.2f} vs {t("r17","rep1","windows0","truth","all","sd","recall").v:.2f}', "all.sd precision, recall", t("r17", "rep1", "monolithic", "truth", "all", "sd", "precision")))
add("-p 98 monolithic recall outside SDs, vcfbub -a 100000: 17q21.31 / 22q11.2 (write-up: 0.02 / 0.003; manuscript 0.023 / 0.003)", "recall", ".3f", C([t("r17", "rep1", "monolithic", "truth", "all", "other", "recall", True).v, t("r22", "rep1", "monolithic", "truth", "all", "other", "recall", True).v], "all.other.recall", t("r17", "rep1", "monolithic", "truth", "all", "other", "recall", True)))
# replicate agreement
dif = []
for reg in ["r17", "r22", "r21"]:
    for g in load(T3)["runs"][f"{reg}/rep1"]:
        if g.startswith("lace"): continue
        for scope, part in [("all", "total"), ("all", "sd"), ("sv", "total")]:
            try:
                a = load(T3)["runs"][f"{reg}/rep1"][g]["truth"][scope][part]["f1"]; b = load(T3)["runs"][f"{reg}/rep2"][g]["truth"][scope][part]["f1"]
                dif.append(abs(a - b))
            except (KeyError, TypeError): pass
add("Tier 3 E1/E2 replicate agreement: max |F1 rep1 - rep2| over all graphs, all/in-SD/SV (write-up: 0.015 or less)", "F1", ".3f", C(max(dif), "max over r17,r22,r21 x graphs x {all,sd,sv}", R(T3, "runs", ["r22/rep1", "r22/rep2"], "monolithic", "truth", "all", "total", "f1")))
add("Tier 3 E1/E2 replicate agreement: share of those differences under 0.006 (write-up: 'most')", "share", ".2f", C(sum(1 for d in dif if d < 0.006) / len(dif), "count(diff<0.006)/n", R(T3, "runs", ["r22/rep1", "r22/rep2"], "monolithic", "truth", "all", "total", "f1")))
chk("TIER3", "max replicate F1 diff, 0.015 or less", "0.015", min(max(dif), 0.015) if max(dif) <= 0.015 else max(dif))
add("22q11.2 monolithic rep1 vs rep2: node difference / bp difference (write-up: 183 / 167)", "nodes ; bp", "s", C(f'{abs(RUN("r22/rep1")["monolithic"]["nodes"]-RUN("r22/rep2")["monolithic"]["nodes"])} ; {abs(RUN("r22/rep1")["monolithic"]["bp"]-RUN("r22/rep2")["monolithic"]["bp"])}', "abs diff", R(T3, "runs", ["r22/rep1", "r22/rep2"], "monolithic", "nodes")))
add("22q11.2 monolithic wall rep1 / rep2 (write-up 383 / 291); sdgroup max build wall rep1 / rep2 (398 / 307)", "s", ".0f", C([RUN("r22/rep1")["monolithic"]["wall_s"], RUN("r22/rep2")["monolithic"]["wall_s"], RUN("r22/rep1")["sdgroup"]["max_wall_s"], RUN("r22/rep2")["sdgroup"]["max_wall_s"]], "monolithic.wall_s x2, sdgroup.max_wall_s x2", R(T3, "runs", ["r22/rep1", "r22/rep2"], "monolithic", "wall_s")))
# path revisits
SH = {f: pooled(f"tier3_path_revisits_{f}.tsv") for f in ["rep1", "rep2", "p98"]}
RS_ = {f: refshare(f"tier3_path_revisits_{f}.tsv") for f in ["rep1", "rep2", "p98"]}
pr_src = lambda f: V(None, f"{RES}/tier3_path_revisits_{f}.tsv sum(revisit_bp)/sum(path_bp) grouped by gfa, all paths incl. GRCh38")
gname = {"monolithic": "monolithic/final.gfa", "windows0": "windows0/merged.gfa", "sdgroup": "sdgroup/laced.gfa"}
for reg in ["r21", "r17", "r22"]:
    for g in ["monolithic", "windows0", "sdgroup"]:
        if reg == "r21" and g == "sdgroup": continue
        v = [SH[r][f"runs/{reg}/{r}/{gname[g]}"] for r in ["rep1", "rep2"]]
        add(f"Path revisit share (pooled over all 7... paths incl. GRCh38), {RG[reg]}, {g}, -p 90, rep1 / rep2", "fraction", ".3f", C(v, "sum(revisit_bp)/sum(path_bp) per gfa", pr_src("rep1"), pr_src("rep2")))
for reg in ["r21", "r17", "r22"]:
    for g in ["monolithic", "windows0"]:
        add(f"Path revisit share (pooled), {RG[reg]}, {g}, -p 98, rep1 (write-up p98: mono 0.064/0.077, windows0 0.026/0.023)", "fraction", ".3f", C(SH["p98"][f"runs_p98/{reg}/rep1/{gname[g]}"], "pooled share", pr_src("p98")))
for reg, f in [("r17", "rep1"), ("r22", "rep1"), ("r17", "p98"), ("r22", "p98")]:
    for g in ["monolithic", "windows0"]:
        key = f"runs_p98/{reg}/rep1/{gname[g]}" if f == "p98" else f"runs/{reg}/rep1/{gname[g]}"
        add(f"GRCh38 reference path revisit share, {RG[reg]}, {g}, -p {'98' if f=='p98' else '90'}, rep1 (manuscript 3.7: 11.2% and 9.1% at -p 98 monolithic)", "fraction", ".3f", C(RS_[f][key], "share column of the GRCh38 row", pr_src(f)))
chk("TIER3", "pooled revisit r17 mono", "0.105", SH["rep1"]["runs/r17/rep1/monolithic/final.gfa"] ) if False else None
for reg, w in [("r17", ("0.105", "0.044", "0.138")), ("r22", ("0.090", "0.024", "0.115"))]:
    for g, wv in zip(["monolithic", "windows0", "sdgroup"], w):
        chk("TIER3 Table 15", f"{reg} {g} revisit share", wv, SH["rep1"][f"runs/{reg}/rep1/{gname[g]}"])
for reg, w in [("r17", ("0.064", "0.026")), ("r22", ("0.077", "0.023"))]:
    for g, wv in zip(["monolithic", "windows0"], w):
        chk("TIER3 E5 / manuscript Table 17", f"{reg} p98 {g} revisit share", wv, SH["p98"][f"runs_p98/{reg}/rep1/{gname[g]}"])
# sdgroup
for reg in ["r17", "r22"]:
    for g in ["windows0", "sdgroup"]:
        for m, lab, unit, f_ in [("excess_bp", "node sequence vs monolithic", "bp", "+,d"), ("f1_vs_mono_exact", "exact-match F1 vs monolithic", "F1", ".3f"), ("cpu_s", "CPU all builds", "s", ",.0f"), ("max_wall_s", "longest build", "s", ".0f"), ("peak_rss_mb", "peak memory", "MB", ",.0f"), ("builds", "number of PGGB builds", "n", "d")]:
            add(f"Tier 3 E2 {RG[reg]} {g}: {lab}, rep1", unit, f_, R(T3, "runs", f"{reg}/rep1", g, m))
    add(f"Tier 3 E2 {RG[reg]} monolithic CPU / wall, rep1", "s", ".0f", C([RUN(f"{reg}/rep1")["monolithic"]["cpu_s"], RUN(f"{reg}/rep1")["monolithic"]["wall_s"]], "cpu_s, wall_s", R(T3, "runs", f"{reg}/rep1", "monolithic", "cpu_s")))
    add(f"Tier 3 E2 {RG[reg]} sdgroup groups (chunk-group description)", "text", "s", R(T3, "runs", f"{reg}/rep1", "sdgroup", "groups"))
# lace == windows0
for reg in ["r17", "r21", "r22"]:
    a, b = RUN(f"{reg}/rep1")["windows0"], RUN(f"{reg}/rep1")["lace_windows0"]
    same = a["nodes"] == b["nodes"] and a["bp"] == b["bp"] and a["truth"] == b["truth"]
    add(f"impg lace vs our stitch (windows0), {RG[reg]}, rep1: identical nodes, bp and truth scores", "bool", "s", C(str(same), "windows0.nodes,bp,truth == lace_windows0", R(T3, "runs", f"{reg}/rep1", "lace_windows0", "nodes")))
# 10 Mb
X = lambda g, m: R(T3, "runs", "r21x/rep1", g, m)
for g in ["monolithic", "windows0", "windows1m", "windows2500k"]:
    lab = {"monolithic": "monolithic", "windows0": "25 x 400 kb", "windows1m": "10 x 1 Mb", "windows2500k": "4 x 2.5 Mb"}[g]
    base = "10 Mb chr21:20-30 Mb, 4 haps + GRCh38, numeric -B, 1 replicate, " + lab
    if g == "monolithic":
        add(f"{base}: node sequence (write-up 10,066,965)", "bp", ",d", X(g, "bp")); add(f"{base}: CPU", "s", ",.0f", X(g, "cpu_s")); add(f"{base}: wall", "s", ".0f", X(g, "wall_s")); add(f"{base}: peak memory", "MB", ",.0f", X(g, "peak_rss_mb"))
    else:
        add(f"{base}: node sequence vs monolithic", "bp", "+,d", X(g, "excess_bp")); add(f"{base}: exact-match F1 vs monolithic", "F1", ".3f", X(g, "f1_vs_mono_exact"))
        add(f"{base}: CPU, all builds", "s", ",.0f", X(g, "cpu_s"))
        ratio = RUN("r21x/rep1")[g]["cpu_s"] / RUN("r21x/rep1")["monolithic"]["cpu_s"]
        add(f"{base}: CPU overhead vs monolithic (write-up: 1.51x / 1.22x / 1.06x)", "ratio", ".2f", C(ratio, "cpu_s / monolithic cpu_s", X(g, "cpu_s"), X("monolithic", "cpu_s")))
        chk("TIER3 E4", f"CPU ratio {lab}", {"windows0": "1.51", "windows1m": "1.22", "windows2500k": "1.06"}[g], ratio)
        add(f"{base}: longest build", "s", ".0f", X(g, "max_wall_s")); add(f"{base}: peak memory per build", "MB", ",.0f", X(g, "peak_rss_mb"))
        add(f"{base}: seams-identical haplotypes / number of builds", "text", "s", C(f'{RUN("r21x/rep1")[g]["haplotypes_identical"]} / {RUN("r21x/rep1")[g]["builds"]} builds', "fields", X(g, "haplotypes_identical")))
    for scope, part, lab2 in [("all", "total", "truth F1 all"), ("sv", "total", "truth SV F1")]:
        add(f"{base}: {lab2} (vcfbub -a 100000)", "F1", ".3f", R(T3, "runs", "r21x/rep1", g, "truth", scope, part, "f1"))
r1 = load(T3)["runs"]
add("Monolithic CPU growth 1 Mb -> 10 Mb (write-up: 6.2x; 271 -> 1,681 s)", "ratio", ".1f", C(RUN("r21x/rep1")["monolithic"]["cpu_s"] / RUN("r21/rep1")["monolithic"]["cpu_s"], "10 Mb mono cpu / 1 Mb mono cpu", X("monolithic", "cpu_s"), R(T3, "runs", "r21/rep1", "monolithic", "cpu_s")))
# E3
for n in NS:
    sm = RUN(f"scaling/N{n}/rep2")["seam_metrics"]
    for k in CH:
        add(f"Tier 3 E3 N={n}, {k}: extra node sequence within 10 kb of a cut / truvari F1 vs rep2 monolithic (2nd scaling replicate)", "bp ; F1", "s", C(f'{sm[k]["excess_bp_near_cut"]} ; {sm[k]["truvari"]["f1"]:.4f}', "seam_metrics fields", R(T3, "runs", f"scaling/N{n}/rep2", "seam_metrics", k, "excess_bp_near_cut"), R(T3, "runs", f"scaling/N{n}/rep2", "seam_metrics", k, "truvari", "f1")))
    mm = RUN(f"scaling/N{n}/rep2")["monolithic"]
    add(f"Tier 3 E3 monolithic N={n} rep2: nodes ; node sequence ; wall ; CPU ; peak memory", "mixed", "s", C(f'{mm["nodes"]:,} ; {mm["bp"]:,} ; {mm["wall_s"]:.0f} s ; {mm["cpu_s"]:.0f} s ; {mm["peak_rss_mb"]:,.0f} MB', "fields", R(T3, "runs", f"scaling/N{n}/rep2", "monolithic", "nodes")))
    for k in CH:
        c = RUN(f"scaling/N{n}/rep2")[k]
        add(f"Tier 3 E3 N={n}, {k}: CPU ; CPU ratio vs rep2 monolithic ; longest chunk wall ; wall % of monolithic ; peak memory", "mixed", "s", C(f'{c["cpu_s"]:.0f} s ; {c["cpu_s"]/mm["cpu_s"]:.2f}x ; {c["max_wall_s"]:.0f} s ; {100*c["max_wall_s"]/mm["wall_s"]:.0f}% ; {c["peak_rss_mb"]:,.0f} MB', "fields", R(T3, "runs", f"scaling/N{n}/rep2", k, "cpu_s"), R(T3, "runs", f"scaling/N{n}/rep2", "monolithic", "cpu_s")))
e3 = {n: (RUN(f"scaling/N{n}/rep2")["seam_metrics"]["windows0"]["truvari"]["f1"], RUN(f"scaling/N{n}/rep2")["seam_metrics"]["hotspots300"]["truvari"]["f1"], RUN(f"scaling/N{n}/rep2")["seam_metrics"]["hotspots50"]["truvari"]["f1"]) for n in NS}
t2f = {n: tuple(load(T2)["scaling_rep1"][f"N{n}/rep1"][k]["f1"] for k in CH) for n in NS}
t2r2 = {n: tuple(load(T2)["scaling_rep2"][f"N{n}"][k]["f1"] for k in CH) for n in NS}
for lab, dd in [("Tier 2 rep1", t2f), ("Tier 2 rep2 (tier2.json)", t2r2), ("Tier 3 E3 rep2 (tier3.json)", e3)]:
    add(f"windows0 F1 higher than BOTH hotspot layouts in how many of 3 N values, {lab}", "n of 3", "d", C(sum(1 for n in NS if dd[n][0] > max(dd[n][1:])), "count windows0 > max(hotspots300, hotspots50)", R(T2, "scaling_rep1", "N10/rep1", "windows0", "f1")))
add("windows0 higher than hotspots300 in how many of the 6 (N x Tier 2 rep) runs (TIER2.md: 4 of 6)", "of 6", "d", C(sum(1 for dd in (t2f, t2r2) for n in NS if dd[n][0] > dd[n][1]), "count", R(T2, "scaling_rep1", "N10/rep1", "windows0", "f1")))
add("windows0 higher than both hotspot layouts in how many of the 6 (N x {Tier 2 rep1, Tier 3 E3 rep2}) comparisons (TIER3.md/manuscript: 5 of 6)", "of 6", "d", C(sum(1 for dd in (t2f, e3) for n in NS if dd[n][0] > max(dd[n][1:])), "count", R(T3, "runs", "scaling/N10/rep2", "seam_metrics", "windows0", "truvari", "f1")))
add("Monolithic node drift between Tier 3 E3 rep2 and Tier 2 rep1 at N = 10 / 20 / 40 (write-up: 4 to 222)", "nodes", "d", C([abs(RUN(f"scaling/N{n}/rep2")["monolithic"]["nodes"] - load(T2)["scaling_rep1"][f"N{n}/rep1"]["mono"]["nodes"]) for n in NS], "|E3 rep2 nodes - Tier 2 rep1 nodes|", R(T3, "runs", "scaling/N40/rep2", "monolithic", "nodes"), R(T2, "scaling_rep1", "N40/rep1", "mono", "nodes")))
# p98 cost
add("22q11.2 -p 98 monolithic CPU / wall (write-up: 806 s / 276 s) and windows0 CPU / longest chunk (928 s / 120 s)", "s", ".0f", C([RUN("p98/r22/rep1")["monolithic"]["cpu_s"], RUN("p98/r22/rep1")["monolithic"]["wall_s"], RUN("p98/r22/rep1")["windows0"]["cpu_s"], RUN("p98/r22/rep1")["windows0"]["max_wall_s"]], "fields", R(T3, "runs", "p98/r22/rep1", "monolithic", "cpu_s")))
add("22q11.2 -p 98 CPU overhead windows0 / monolithic (write-up: 1.15x)", "ratio", ".2f", C(RUN("p98/r22/rep1")["windows0"]["cpu_s"] / RUN("p98/r22/rep1")["monolithic"]["cpu_s"], "cpu ratio", R(T3, "runs", "p98/r22/rep1", "windows0", "cpu_s"), R(T3, "runs", "p98/r22/rep1", "monolithic", "cpu_s")))
add("vcfbub -a 100000 vs -a 10000 on the -p 98 monolithic graph: F1 17q21.31 ; 22q11.2", "F1", "s", C(f'{t("r17","rep1","monolithic","truth","all","total","f1",True).v:.3f} -> {t("r17","rep1","monolithic","truth_a10k","all","total","f1",True).v:.3f} ; {t("r22","rep1","monolithic","truth","all","total","f1",True).v:.3f} -> {t("r22","rep1","monolithic","truth_a10k","all","total","f1",True).v:.3f}', "a100k -> a10k", t("r17", "rep1", "monolithic", "truth", "all", "total", "f1", True)))
add("Chunked graphs' dependence on vcfbub cut: max |F1 a100k - F1 a10k| over windows0, all, -p 90 and -p 98 (write-up: at most 0.003)", "F1", ".3f", C(max(abs(t(r, "rep1", "windows0", "truth", "all", "total", "f1", p).v - t(r, "rep1", "windows0", "truth_a10k", "all", "total", "f1", p).v) for r in ["r17", "r22"] for p in [False, True]), "max abs diff", t("r22", "rep1", "windows0", "truth", "all", "total", "f1")))
add("Chunked graphs: max |SV F1 a100k - a10k| windows0 (write-up: up to 0.05 in 22q11.2)", "F1", ".3f", C(max(abs(t(r, "rep1", "windows0", "truth", "sv", "total", "f1", p).v - t(r, "rep1", "windows0", "truth_a10k", "sv", "total", "f1", p).v) for r in ["r17", "r22"] for p in [False, True]), "max abs diff", t("r22", "rep1", "windows0", "truth", "sv", "total", "f1")))

# ============================================================ TIER 4 arm (TIER4.md; manuscript 3.8)
A = {n: f"tier4_runs/tier4_arm_n{n}_p90_rep1.json" for n in [6, 20, 40]}
A_ = {n: load(A[n]) for n in A}
MBP = 31.0
def arm(n, g, *k): return R(A[n], "graphs", g, *k)
for n in [6, 20, 40]:
    for g in ["arm.mono", "arm.hotspots1m", "arm.windows1m"]:
        if g not in A_[n]["graphs"] or (n != 6 and g == "arm.windows1m"): continue
        G = A_[n]["graphs"][g]
        base = f"Tier 4 arm chr21:15-46 Mb (31 Mb), N={n} haps (6 paths... HG00673, HG00733, HG002 + others), -p 90, vcfbub, rep1 (1 run), {g.split('.')[1]}"
        if G["missing"]:
            add(f"{base}: missing chunks field (result not produced; kill reason/time not in file)", "list", "s", C(str(G["missing"]), "missing", arm(n, g, "missing")))
            continue
        cpu = G["cost"]["cpu_s"]
        add(f"{base}: CPU, all builds", "CPU-h", ".2f", C(cpu / 3600, "cost.cpu_s/3600", arm(n, g, "cost", "cpu_s")))
        add(f"{base}: longest build", "min", ".1f", C(G["cost"]["max_wall_s"] / 60, "cost.max_wall_s/60", arm(n, g, "cost", "max_wall_s")))
        add(f"{base}: peak memory of the largest job", "GB", ".2f", C(G["cost"]["max_peak_rss_mb"] / 1000, "cost.max_peak_rss_mb/1000", arm(n, g, "cost", "max_peak_rss_mb")))
        add(f"{base}: CPU-s per Mb per haplotype (31 Mb, N, GRCh38 not counted)", "CPU-s/Mb/hap", ".1f", C(cpu / MBP / n, "cost.cpu_s/31/N", arm(n, g, "cost", "cpu_s")))
        add(f"{base}: stitch time", "s", ".0f", arm(n, g, "stitch_s"))
        if g != "arm.mono":
            add(f"{base}: seams passed / haplotype paths identical to monolithic", "text", "s", C(f'{G["boundaries_pass"]}/{G["boundaries"]} ; {G["haplotypes_identical_to_monolithic"]}/{G["haplotypes"]}', "fields", arm(n, g, "boundaries_pass")))
        if n == 6 and g != "arm.mono":
            ratio = cpu / A_[6]["graphs"]["arm.mono"]["cost"]["cpu_s"]
            add(f"{base}: CPU vs monolithic (write-up: 1.05 hotspots, 1.08 windows)", "ratio", ".2f", C(ratio, "cpu_s / mono cpu_s", arm(n, g, "cost", "cpu_s"), arm(6, "arm.mono", "cost", "cpu_s")))
        for cut in ["truth_a100k", "truth_a10k"]:
            add(f"{base}: truth F1 all / SV F1 / SV F1 in-SD, vcfbub {cut[-4:]}", "F1", ".3f", C([G[cut]["all"]["total"]["f1"], G[cut]["sv"]["total"]["f1"]], "all.total.f1, sv.total.f1", arm(n, g, cut, "all", "total", "f1"), arm(n, g, cut, "sv", "total", "f1")))
        add(f"{base}: HG002 vs GIAB v5.0q F1 hap1 / hap2 (all sizes), vcfbub -a 100000", "F1", ".3f", C([G["truth_a100k"]["per_hap"][h]["all"]["f1"] for h in ["HG002#1", "HG002#2"]], "per_hap.HG002#1/#2.all.f1", arm(n, g, "truth_a100k", "per_hap", "HG002#1", "all", "f1")))
        add(f"{base}: HG002 vs GIAB F1 hap1 / hap2, vcfbub -a 10000", "F1", ".3f", C([G["truth_a10k"]["per_hap"][h]["all"]["f1"] for h in ["HG002#1", "HG002#2"]], "per_hap.HG002#1/#2.all.f1", arm(n, g, "truth_a10k", "per_hap", "HG002#1", "all", "f1")))
        add(f"{base}: max path revisit share over all paths (write-up: 0.1% or less)", "fraction", ".4f", C(max(G["path_revisit_share"].values()), "max path_revisit_share", arm(n, g, "path_revisit_share")))
        if n == 6:
            sv = G["truth_a100k"]["sv"]["total"]
            add(f"{base}: truth SV count (tp_base+fn; write-up 1,700) and SV false negatives", "SVs", "s", C(f'{sv["tp_base"]+sv["fn"]:,} ; fn={sv["fn"]}', "tp_base+fn", arm(n, g, "truth_a100k", "sv", "total", "tp_base")))
        if g == "arm.mono":
            add(f"{base}: nodes ; edges", "count", "s", C(f'{G["stats"]["nodes"]:,} ; {G["stats"]["edges"]:,}', "stats", arm(n, g, "stats", "nodes")))
hc = {n: A_[n]["graphs"]["arm.hotspots1m"]["cost"]["cpu_s"] for n in [6, 20, 40]}
add("Tier 4 arm: total chunked CPU growth 6 -> 20 and 20 -> 40 haplotypes (write-up: 2.9x and 3.0x), hotspots1m", "ratio", ".1f", C([hc[20] / hc[6], hc[40] / hc[20]], "cpu_s ratios", arm(6, "arm.hotspots1m", "cost", "cpu_s"), arm(20, "arm.hotspots1m", "cost", "cpu_s"), arm(40, "arm.hotspots1m", "cost", "cpu_s")))
chk("TIER4", "CPU growth 6->20", "2.9", hc[20] / hc[6]); chk("TIER4", "CPU growth 20->40", "3.0", hc[40] / hc[20])
m6 = A_[6]["graphs"]["arm.mono"]; h6 = A_[6]["graphs"]["arm.hotspots1m"]; w6 = A_[6]["graphs"]["arm.windows1m"]
add("Tier 4 arm N=6: SV calls differing between graphs vs monolithic (tp_base shift; write-up: 25 to 40 of 1,700)", "calls", "d", C([abs(g["truth_a100k"]["sv"]["total"]["tp_base"] - m6["truth_a100k"]["sv"]["total"]["tp_base"]) for g in (h6, w6)] + [abs(h6["truth_a100k"]["sv"]["total"]["tp_base"] - w6["truth_a100k"]["sv"]["total"]["tp_base"])], "|tp_base differences| (hotspots-mono, windows-mono, hotspots-windows)", arm(6, "arm.mono", "truth_a100k", "sv", "total", "tp_base"), arm(6, "arm.hotspots1m", "truth_a100k", "sv", "total", "tp_base"), arm(6, "arm.windows1m", "truth_a100k", "sv", "total", "tp_base")))
add("Tier 4 arm: max |F1 all(-a 100000) - F1 all(-a 10000)| over all graphs and N (write-up: within 0.002)", "F1", ".4f", C(max(abs(G[a]["all"]["total"]["f1"] - G["truth_a10k"]["all"]["total"]["f1"]) for n in A_ for G in A_[n]["graphs"].values() if G.get("truth_a100k") for a in ["truth_a100k"]), "max abs diff", arm(6, "arm.mono", "truth_a100k", "all", "total", "f1"), arm(6, "arm.mono", "truth_a10k", "all", "total", "f1")))
add("Tier 4 arm: per-chunk maximum wall / RSS / CPU at N=6 hotspots1m (per-chunk dict)", "s ; MB ; s", "s", C(f'{max(c["wall_s"] for c in h6["chunk"].values()):.0f} ; {max(c["peak_rss_mb"] for c in h6["chunk"].values()):.0f} ; {max(c["cpu_s"] for c in h6["chunk"].values()):.0f}', "max over chunk_*", arm(6, "arm.hotspots1m", "chunk")))
for n in [20, 40]:
    h = A_[n]["graphs"]["arm.hotspots1m"]
    add(f"Tier 4 arm N={n} hotspots1m: per-chunk max wall ; max RSS ; median chunk RSS ; chunk count", "s ; MB ; MB ; n", "s", C(f'{max(c["wall_s"] for c in h["chunk"].values()):.0f} ; {max(c["peak_rss_mb"] for c in h["chunk"].values()):,.0f} ; {st.median(c["peak_rss_mb"] for c in h["chunk"].values()):,.0f} ; {len(h["chunk"])}', "over chunk_*", arm(n, "arm.hotspots1m", "chunk")))
add("Tier 4 arm chunk sizes N=6 hotspots1m: min / max bp (write-up: 1.01 to 1.27 Mb)", "Mb", ".2f", C([min(c["bp"] for c in h6["chunk"].values()) / 1e6, max(c["bp"] for c in h6["chunk"].values()) / 1e6], "min,max chunk bp", arm(6, "arm.hotspots1m", "chunk")))
add("Tier 4 arm N=6 monolithic: cost fields vs write-up '49 min, 12.1 GB' (peak memory, longest build)", "GB ; min", "s", C(f'{m6["cost"]["max_peak_rss_mb"]/1000:.1f} ; {m6["cost"]["max_wall_s"]/60:.1f}', "fields", arm(6, "arm.mono", "cost", "max_peak_rss_mb")))

# ============================================================ TIER 4 hard (TIER4.md E7; manuscript 3.8 Table 19)
HRD = lambda p, rep: f"tier4_runs/tier4_hard_n6_{p}_rep{rep}.json"
for p in ["p90", "p98"]:
    for reg in ["r22", "r17"]:
        for g in ["mono", "windows0"]:
            gk = f"{reg}.{g}"
            files = [HRD(p, 1), HRD(p, 2)]
            def hv(cut, scope, part, m="f1"):
                return V([load(f)["graphs"][gk][cut][scope][part][m] for f in files], f'{RES}/tier4_runs/tier4_hard_n6_{p}_rep<1|2>.json graphs["{gk}"]["{cut}"]["{scope}"]["{part}"]["{m}"]')
            base = f"Tier 4 hard, {'22q11.2' if reg=='r22' else '17q21.31'}, {'monolithic' if g=='mono' else 'windows0'}, -p {p[1:]}, N=6 (HG00673, HG00733, HG002), rep1 / rep2"
            add(f"{base}: F1 all, vcfbub -a 100000", "F1", ".3f", hv("truth_a100k", "all", "total"))
            add(f"{base}: F1 all, vcfbub -a 10000", "F1", ".3f", hv("truth_a10k", "all", "total"))
            add(f"{base}: F1 inside SDs, vcfbub -a 10000", "F1", ".3f", hv("truth_a10k", "all", "sd"))
            add(f"{base}: SV F1, vcfbub -a 10000", "F1", ".3f", hv("truth_a10k", "sv", "total"))
            sv0 = load(files[0])["graphs"][gk]["truth_a10k"]["sv"]["total"]
            add(f"{base}: truth SV count (tp_base+fn, rep1)", "SVs", "d", C(sv0["tp_base"] + sv0["fn"], "tp_base+fn", hv("truth_a10k", "sv", "total", "tp_base")))
            if reg == "r22":
                for cut in ["truth_a10k", "truth_a100k"]:
                    add(f"{base}: HG002 vs GIAB v5.0q F1 hap1 / hap2, vcfbub {cut[-4:]}, rep1", "F1", ".3f", C([load(files[0])["graphs"][gk][cut]["per_hap"][h]["all"]["f1"] for h in ["HG002#1", "HG002#2"]], "per_hap.HG002#1/#2.all.f1", V(None, f'{RES}/{files[0]} graphs["{gk}"]["{cut}"]["per_hap"]["HG002#1"]["all"]["f1"]')))
            G = load(files[0])["graphs"][gk]
            add(f"{base}: node sequence ; GRCh38 path revisit share ; max revisit share over haplotype paths (rep1)", "bp ; fraction ; fraction", "s", C(f'{G["stats"]["total_bp"]:,} ; {[v for k,v in G["path_revisit_share"].items() if k.startswith("GRCh38")][0]:.3f} ; {max(G["path_revisit_share"].values()):.3f}', "stats.total_bp; path_revisit_share", V(None, f'{RES}/{files[0]} graphs["{gk}"]["stats"]["total_bp"]')))
            add(f"{base}: CPU all builds ; peak memory of largest job", "s ; MB", "s", C(" / ".join(f'{load(f)["graphs"][gk]["cost"]["cpu_s"]:,.0f} s ; {load(f)["graphs"][gk]["cost"]["max_peak_rss_mb"]:,.0f} MB' for f in files), "cost fields rep1, rep2", V(None, f'{RES}/tier4_runs/tier4_hard_n6_{p}_rep<1|2>.json graphs["{gk}"]["cost"]')))
# hard cost ratios
rat = []
for p in ["p90", "p98"]:
    for reg in ["r22", "r17"]:
        for rep in [1, 2]:
            g = load(HRD(p, rep))["graphs"]
            rat.append(g[f"{reg}.windows0"]["cost"]["cpu_s"] / g[f"{reg}.mono"]["cost"]["cpu_s"])
add("Tier 4 hard: chunked/monolithic CPU ratio, min / max over 2 settings x 2 regions x 2 reps (write-up: 0.67 to 1.55)", "ratio", ".2f", C([min(rat), max(rat)], "windows0 cpu_s / mono cpu_s", V(None, f"{RES}/tier4_runs/tier4_hard_n6_p90|p98_rep1|2.json graphs[<reg>.windows0|mono][cost][cpu_s]")))
add("Tier 4 hard: max peak memory of chunked builds ; of monolithic 22q11.2 (write-up: 1.04 GB ; 1.9 GB)", "GB", ".2f", C([max(load(HRD(p, r))["graphs"][f"{g}.windows0"]["cost"]["max_peak_rss_mb"] for p in ["p90", "p98"] for r in [1, 2] for g in ["r17", "r22"]) / 1000, max(load(HRD(p, r))["graphs"]["r22.mono"]["cost"]["max_peak_rss_mb"] for p in ["p90", "p98"] for r in [1, 2]) / 1000], "max cost.max_peak_rss_mb", V(None, f"{RES}/tier4_runs/tier4_hard_n6_*.json graphs[...][cost][max_peak_rss_mb]")))
add("Tier 4 hard: replicate-to-replicate CPU ratio, largest over graphs (write-up: up to 1.7x)", "ratio", ".2f", C(max(max(a, b) / min(a, b) for p in ["p90", "p98"] for k in ["r17.mono", "r17.windows0", "r22.mono", "r22.windows0"] for a, b in [(load(HRD(p, 1))["graphs"][k]["cost"]["cpu_s"], load(HRD(p, 2))["graphs"][k]["cost"]["cpu_s"])]), "max(a,b)/min(a,b)", V(None, f"{RES}/tier4_runs/tier4_hard_n6_*_rep1|2.json graphs[...][cost][cpu_s]")))
chk("TIER4", "hard CPU ratio min", "0.67", min(rat)); chk("TIER4", "hard CPU ratio max", "1.55", max(rat))
for reg, p in [("r22", "p90"), ("r22", "p98"), ("r17", "p90"), ("r17", "p98")]:
    pass

# ============================================================ TIER 5 (TIER5.md; manuscript 3.9)
def cutf(p, rep): return f"tier4_runs/tier4_cuts_n6_{p}_rep{rep}.json"
for reg, nm in [("r22", "22q11.2"), ("r17", "17q21.31")]:
    for p in ["p90", "p98"]:
        for g in ["mono", "windows0", "sdsplit", "ctrl"]:
            gk = f"{reg}.{g}"; vals = []
            for rep in [1, 2]:
                G = load(cutf(p, rep))["graphs"][gk]
                vals.append(G["truth_a10k"]["all"]["sd"]["f1"] if G.get("truth_a10k") else None)
            add(f"Tier 5 in-SD F1 (all sizes, vcfbub -a 10000), {nm}, {g}, -p {p[1:]}, N=6, rep1 / rep2 ('-' = not scored)", "F1", ".3f", V(vals, f'{RES}/tier4_runs/tier4_cuts_n6_{p}_rep<1|2>.json graphs["{gk}"]["truth_a10k"]["all"]["sd"]["f1"]'))
        for g in ["windows0", "sdsplit", "ctrl"]:
            gk = f"{reg}.{g}"; rec, pre, out = [], [], []
            for rep in [1, 2]:
                G = load(cutf(p, rep))["graphs"][gk]
                if G.get("truth_a10k"):
                    rec.append(G["truth_a10k"]["all"]["sd"]["recall"]); pre.append(G["truth_a10k"]["all"]["sd"]["precision"]); out.append(G["truth_a10k"]["all"]["other"]["f1"])
                else: rec.append(None); pre.append(None); out.append(None)
            s = f'{RES}/tier4_runs/tier4_cuts_n6_{p}_rep<1|2>.json graphs["{gk}"]["truth_a10k"]["all"]["sd"|"other"]'
            add(f"Tier 5 in-SD recall, {nm}, {g}, -p {p[1:]}, rep1 / rep2", "recall", ".3f", V(rec, s + '["recall"]'))
            add(f"Tier 5 in-SD precision, {nm}, {g}, -p {p[1:]}, rep1 / rep2", "precision", ".3f", V(pre, s + '["precision"]'))
            add(f"Tier 5 outside-SD F1, {nm}, {g}, -p {p[1:]}, rep1 / rep2", "F1", ".3f", V(out, s.replace('"sd"|"other"', '"other"') + '["f1"]'))
            G = load(cutf(p, 1))["graphs"][gk]
            add(f"Tier 5 {nm} {g} -p {p[1:]} rep1: chunks ; node sequence ; mean per-path revisit share (unweighted)", "n ; bp ; fraction", "s", C(f'{G["chunks"]} ; {G["stats"]["total_bp"]:,} ; {st.mean(G["path_revisit_share"].values()):.4f}', "chunks; stats.total_bp; mean(path_revisit_share)", V(None, f'{RES}/{cutf(p,1)} graphs["{gk}"]["stats"]["total_bp"]')))
        # sdsplit - windows0 and sdsplit - ctrl
        d_ctrl, d_node = [], []
        for rep in [1, 2]:
            gr = load(cutf(p, rep))["graphs"]
            s_ = gr[f"{reg}.sdsplit"]; w_ = gr[f"{reg}.windows0"]; c_ = gr[f"{reg}.ctrl"]
            d_ctrl.append(s_["truth_a10k"]["all"]["sd"]["f1"] - c_["truth_a10k"]["all"]["sd"]["f1"] if c_.get("truth_a10k") else None)
            d_node.append((s_["stats"]["total_bp"] - w_["stats"]["total_bp"]) / 1000)
        add(f"Tier 5 in-SD F1, sdsplit minus ctrl, {nm}, -p {p[1:]}, rep1 / rep2 (write-up: 0.003-0.004 at p90; 0.0005 at p98 rep1)", "F1 diff", ".4f", C(d_ctrl, "sdsplit f1 - ctrl f1", V(None, f'{RES}/tier4_runs/tier4_cuts_n6_{p}_rep<1|2>.json graphs["{reg}.sdsplit"|"{reg}.ctrl"]["truth_a10k"]["all"]["sd"]["f1"]')))
        add(f"Tier 5 node sequence, sdsplit minus windows0, {nm}, -p {p[1:]}, rep1 / rep2 (17q21.31 write-up: 110-114 kb)", "kb", ".1f", C(d_node, "(sdsplit total_bp - windows0 total_bp)/1000", V(None, f'{RES}/tier4_runs/tier4_cuts_n6_{p}_rep<1|2>.json graphs["{reg}.sdsplit"|"{reg}.windows0"]["stats"]["total_bp"]')))
        dc = [abs(load(cutf(p, r))["graphs"][f"{reg}.ctrl"]["stats"]["total_bp"] - load(cutf(p, r))["graphs"][f"{reg}.windows0"]["stats"]["total_bp"]) / 1000 if not load(cutf(p, r))["graphs"][f"{reg}.ctrl"]["missing"] else None for r in [1, 2]]
        add(f"Tier 5 node sequence, |ctrl minus windows0|, {nm}, -p {p[1:]}, rep1 / rep2 (write-up: under 0.3 kb for 17q21.31)", "kb", ".2f", C(dc, "abs(ctrl total_bp - windows0 total_bp)/1000", V(None, f'{RES}/tier4_runs/tier4_cuts_n6_{p}_rep<1|2>.json graphs["{reg}.ctrl"|"{reg}.windows0"]["stats"]["total_bp"]')))
add("Tier 5 seams passed / haplotype paths identical in every chunked graph (all 4 files, all chunked graphs with data)", "bool", "s", C(str(all(G["boundaries_pass"] == G["boundaries"] and G["haplotypes_identical_to_monolithic"] == G["haplotypes"] for p in ["p90", "p98"] for r in [1, 2] for k, G in load(cutf(p, r))["graphs"].items() if not k.endswith("mono") and not G["missing"])), "all(boundaries_pass==boundaries and haplotypes_identical==haplotypes)", V(None, f"{RES}/tier4_runs/tier4_cuts_n6_*.json graphs[*][boundaries_pass]")))
add("Tier 5 graphs with missing chunks (not scored)", "list", "s", C(str({f'{p} rep{r} {k}': G["missing"] for p in ["p90", "p98"] for r in [1, 2] for k, G in load(cutf(p, r))["graphs"].items() if G["missing"]}), "graphs with non-empty missing", V(None, f"{RES}/tier4_runs/tier4_cuts_n6_*.json graphs[*][missing]")))

# ============================================================ write-up vs file checks on headline numbers
chk("TIER3 E1", "22q11.2 windows0 F1", "0.962", RUN("r22/rep1")["windows0"]["truth"]["all"]["total"]["f1"])
chk("TIER3 E1", "22q11.2 monolithic F1", "0.880", RUN("r22/rep1")["monolithic"]["truth"]["all"]["total"]["f1"])
chk("TIER3 E5", "22q11.2 mono a10k F1", "0.903", RUN("r22/rep1")["monolithic"]["truth_a10k"]["all"]["total"]["f1"])
chk("TIER3 E5", "22q11.2 mono in-SD recall a10k", "0.821", RUN("r22/rep1")["monolithic"]["truth_a10k"]["all"]["sd"]["recall"])
chk("TIER3 E5", "p98 17q21.31 monolithic a100k F1", "0.468", RUN("p98/r17/rep1")["monolithic"]["truth"]["all"]["total"]["f1"])
chk("TIER3 E5", "p98 22q11.2 monolithic a100k F1", "0.239", RUN("p98/r22/rep1")["monolithic"]["truth"]["all"]["total"]["f1"])
chk("TIER3 E5", "p98 17q21.31 windows0 F1", "0.941", RUN("p98/r17/rep1")["windows0"]["truth"]["all"]["total"]["f1"])
chk("TIER3 E5", "p98 22q11.2 windows0 a10k F1", "0.965", RUN("p98/r22/rep1")["windows0"]["truth_a10k"]["all"]["total"]["f1"])
chk("TIER3 E4", "10 Mb mono CPU growth", "6.2", RUN("r21x/rep1")["monolithic"]["cpu_s"] / RUN("r21/rep1")["monolithic"]["cpu_s"])
chk("TIER4", "arm N6 mono CPU-h", "2.75", A_[6]["graphs"]["arm.mono"]["cost"]["cpu_s"] / 3600)
chk("TIER4", "arm N6 mono per Mb per hap", "53.2", A_[6]["graphs"]["arm.mono"]["cost"]["cpu_s"] / 31 / 6)
chk("TIER4", "arm N6 hotspots CPU ratio", "1.05", h6["cost"]["cpu_s"] / m6["cost"]["cpu_s"])
chk("TIER4", "arm N6 windows CPU ratio", "1.08", w6["cost"]["cpu_s"] / m6["cost"]["cpu_s"])
chk("TIER4", "arm N40 hotspots per Mb per hap", "72.9", hc[40] / 31 / 40)
chk("TIER4", "arm N6 mono peak GB", "12.1", m6["cost"]["max_peak_rss_mb"] / 1000)
chk("TIER4", "arm N6 mono longest build min", "48.8", m6["cost"]["max_wall_s"] / 60)
chk("TIER4", "arm N6 F1 all (mono)", "0.976", m6["truth_a100k"]["all"]["total"]["f1"])
chk("TIER4", "arm N6 HG002 hap1 (mono)", "0.980", m6["truth_a100k"]["per_hap"]["HG002#1"]["all"]["f1"])
chk("TIER4", "arm N40 F1 all", "0.969", A_[40]["graphs"]["arm.hotspots1m"]["truth_a100k"]["all"]["total"]["f1"])
chk("TIER4", "arm N20 F1 SV", "0.844", A_[20]["graphs"]["arm.hotspots1m"]["truth_a100k"]["sv"]["total"]["f1"])
chk("TIER4", "arm N40 F1 SV", "0.813", A_[40]["graphs"]["arm.hotspots1m"]["truth_a100k"]["sv"]["total"]["f1"])
chk("TIER4", "hard r22 p90 windows0 F1 a10k rep1", "0.964", load(HRD("p90", 1))["graphs"]["r22.windows0"]["truth_a10k"]["all"]["total"]["f1"])
chk("TIER4", "hard r22 p98 mono F1 a100k rep1", "0.189", load(HRD("p98", 1))["graphs"]["r22.mono"]["truth_a100k"]["all"]["total"]["f1"])
chk("TIER4", "hard r17 p98 windows0 in-SD F1 a10k rep1", "0.919", load(HRD("p98", 1))["graphs"]["r17.windows0"]["truth_a10k"]["all"]["sd"]["f1"])
chk("TIER5", "17q21.31 p98 sdsplit in-SD recall rep1 vs windows0 0.876", "0.541", load(cutf("p98", 1))["graphs"]["r17.sdsplit"]["truth_a10k"]["all"]["sd"]["recall"])
chk("TIER5", "17q21.31 p98 windows0 in-SD recall", "0.876", load(cutf("p98", 1))["graphs"]["r17.windows0"]["truth_a10k"]["all"]["sd"]["recall"])
chk("TIER5", "17q21.31 p98 sdsplit in-SD F1 rep1", "0.691", load(cutf("p98", 1))["graphs"]["r17.sdsplit"]["truth_a10k"]["all"]["sd"]["f1"])

# ============================================================ table-cell checks (write-up cell typed as written -> compared with file)
def tr(reg, rep, g, cut, scope, part, m, p98=False):
    return RUN(f"p98/{reg}/{rep}" if p98 else f"{reg}/{rep}")[g][cut][scope][part][m]
T14 = {("r21", "monolithic"): "0.977 0.985 0.981 - 0.981 0.943", ("r17", "monolithic"): "0.632 0.903 0.743 0.627 0.973 0.900",
       ("r17", "windows0"): "0.726 0.902 0.804 0.720 0.973 0.720", ("r22", "monolithic"): "0.909 0.853 0.880 0.719 0.973 0.761",
       ("r22", "windows0"): "0.964 0.960 0.962 0.937 0.978 0.818"}
for (reg, g), row in T14.items():
    w = row.split()
    cells = [("all", "total", "precision"), ("all", "total", "recall"), ("all", "total", "f1"), ("all", "sd", "f1"), ("all", "other", "f1"), ("sv", "total", "f1")]
    for wv, (sc, pt, m) in zip(w, cells):
        if wv != "-": chk("TIER3 Table E1 / manuscript Table 14", f"{reg} {g} {sc}.{pt}.{m} rep1", wv, tr(reg, "rep1", g, "truth", sc, pt, m))
T14b = {("r17", "monolithic"): "0.749 0.637 0.900", ("r17", "windows0"): "0.802 0.717 0.720", ("r17", "sdgroup"): "0.750 0.636 0.706",
        ("r22", "monolithic"): "0.880 0.713 0.755", ("r22", "windows0"): "0.962 0.936 0.814", ("r22", "sdgroup"): "0.889 0.760 0.774"}
for (reg, g), row in T14b.items():
    for wv, (sc, pt) in zip(row.split(), [("all", "total"), ("all", "sd"), ("sv", "total")]):
        chk("TIER3 replicate table / manuscript Table 14b", f"{reg} {g} {sc}.{pt}.f1 rep2", wv, tr(reg, "rep2", g, "truth", sc, pt, "f1"))
T17 = {("r17", "monolithic", 0): ("0.743 0.743", "0.627 0.628", "0.90 0.90"), ("r17", "windows0", 0): ("0.804 0.804", "0.720 0.720", "0.72 0.72"),
       ("r17", "sdgroup", 0): ("0.750 0.750", "0.637 0.637", "0.71 0.71"), ("r17", "monolithic", 1): ("0.468 0.862", "0.664 0.794", "0.36 1.00"),
       ("r17", "windows0", 1): ("0.941 0.941", "0.917 0.917", "1.00 1.00"), ("r22", "monolithic", 0): ("0.880 0.903", "0.719 0.796", "0.76 0.79"),
       ("r22", "windows0", 0): ("0.962 0.960", "0.937 0.932", "0.82 0.85"), ("r22", "sdgroup", 0): ("0.889 0.891", "0.760 0.766", "0.79 0.78"),
       ("r22", "monolithic", 1): ("0.239 0.929", "0.505 0.855", "0.07 0.78"), ("r22", "windows0", 1): ("0.962 0.965", "0.937 0.943", "0.80 0.85")}
for (reg, g, p98), (a, b, c) in T17.items():
    for txt, (sc, pt) in [(a, ("all", "total")), (b, ("all", "sd")), (c, ("sv", "total"))]:
        for wv, cut in zip(txt.split(), ["truth", "truth_a10k"]):
            chk("TIER3 E5 / manuscript Table 17", f"{reg} {g} p{'98' if p98 else '90'} {cut} {sc}.{pt}.f1", wv, tr(reg, "rep1", g, cut, sc, pt, "f1", bool(p98)))
E7 = {("p90", "r22", "mono"): "0.898 0.898|0.914 0.914|0.789 0.787", ("p90", "r22", "windows0"): "0.964 0.965|0.964 0.965|0.935 0.936",
      ("p98", "r22", "mono"): "0.189 0.189|0.944 0.943|0.869 0.868", ("p98", "r22", "windows0"): "0.966 0.966|0.968 0.968|0.947 0.946",
      ("p90", "r17", "mono"): "0.694 0.704|0.694 0.704|0.565 0.579", ("p90", "r17", "windows0"): "0.802 0.802|0.802 0.802|0.726 0.725",
      ("p98", "r17", "mono"): "0.856 0.853|0.857 0.854|0.789 0.785", ("p98", "r17", "windows0"): "0.939 0.938|0.939 0.938|0.919 0.917"}
for (p, reg, g), row in E7.items():
    for txt, (cut, pt) in zip(row.split("|"), [("truth_a100k", "total"), ("truth_a10k", "total"), ("truth_a10k", "sd")]):
        for wv, rep in zip(txt.split(), [1, 2]):
            chk("TIER4 E7 / manuscript Table 19", f"{reg} {g} {p} {cut} all.{pt}.f1 rep{rep}", wv, load(HRD(p, rep))["graphs"][f"{reg}.{g}"][cut]["all"][pt]["f1"])
for wv, (p, g, h) in zip(["0.943", "0.976", "0.982", "0.982", "0.982", "0.982", "0.982", "0.982"], [("p90", "mono", 1), ("p90", "mono", 2), ("p90", "windows0", 1), ("p90", "windows0", 2), ("p98", "mono", 1), ("p98", "mono", 2), ("p98", "windows0", 1), ("p98", "windows0", 2)]):
    chk("TIER4 E7 HG002 (a10k, rep1)", f"22q11.2 {g} {p} HG002#{h}", wv, load(HRD(p, 1))["graphs"][f"r22.{g}"]["truth_a10k"]["per_hap"][f"HG002#{h}"]["all"]["f1"])
T5 = {("r22", "p90"): {"mono": "0.792 0.791", "windows0": "0.936 0.936", "sdsplit": "0.939 0.939", "ctrl": "0.935 0.936"},
      ("r22", "p98"): {"mono": "0.869 0.869", "windows0": "0.945 0.947", "sdsplit": "0.947 0.948", "ctrl": "0.946"},
      ("r17", "p90"): {"mono": "0.577 0.575", "windows0": "0.727 0.727", "sdsplit": "0.644 0.642", "ctrl": "0.725 0.726"},
      ("r17", "p98"): {"mono": "0.790 0.789", "windows0": "0.917 0.918", "sdsplit": "0.691 0.690", "ctrl": "0.919 0.917"}}
for (reg, p), d in T5.items():
    for g, txt in d.items():
        for wv, rep in zip(txt.split(), [1, 2]):
            chk("TIER5 table / manuscript Table 20", f"{reg} {p} {g} in-SD F1 rep{rep}", wv, load(cutf(p, rep))["graphs"][f"{reg}.{g}"]["truth_a10k"]["all"]["sd"]["f1"])
for (reg, p), (a, b) in {("r17", "p90"): ("0.870", "0.756 0.754"), ("r17", "p98"): ("0.876", "0.541 0.540")}.items():
    chk("TIER5 recall table", f"{reg} {p} windows0 in-SD recall rep1", a, load(cutf(p, 1))["graphs"][f"{reg}.windows0"]["truth_a10k"]["all"]["sd"]["recall"])
    for wv, rep in zip(b.split(), [1, 2]):
        chk("TIER5 recall table", f"{reg} {p} sdsplit in-SD recall rep{rep}", wv, load(cutf(p, rep))["graphs"][f"{reg}.sdsplit"]["truth_a10k"]["all"]["sd"]["recall"])
chk("TIER5", "17q21.31 p98 windows0 precision (text 0.963)", "0.963", load(cutf("p98", 1))["graphs"]["r17.windows0"]["truth_a10k"]["all"]["sd"]["precision"])
chk("TIER5", "17q21.31 p98 sdsplit precision (text 0.957)", "0.957", load(cutf("p98", 1))["graphs"]["r17.sdsplit"]["truth_a10k"]["all"]["sd"]["precision"])
for g in ["windows0", "sdsplit", "ctrl"]:
    chk("TIER5", f"17q21.31 p98 {g} outside-SD F1 (text 0.965)", "0.965", load(cutf("p98", 1))["graphs"][f"r17.{g}"]["truth_a10k"]["all"]["other"]["f1"])
chk("TIER5", "17q21.31 p98 sdsplit mean revisit share (0.0015)", "0.0015", st.mean(load(cutf("p98", 1))["graphs"]["r17.sdsplit"]["path_revisit_share"].values()))
chk("TIER5", "17q21.31 p98 windows0 mean revisit share (0.029)", "0.029", st.mean(load(cutf("p98", 1))["graphs"]["r17.windows0"]["path_revisit_share"].values()))
# scaling tables (TIER2.md rep1/rep2 and manuscript Tables 11 / 11b)
S2 = {10: {"windows0": ("0.9982 0.9964", "1 -57", "0 0"), "hotspots300": ("0.9977 0.9966", "20 -163", "0 0"), "hotspots50": ("0.9951 0.9961", "-44 -127", "101 100")},
      20: {"windows0": ("0.9978 0.9933", "7 36", "0 1"), "hotspots300": ("0.9930 0.9936", "-24 39", "-2 5"), "hotspots50": ("0.9929 0.9923", "-12 -181", "50 60")},
      40: {"windows0": ("0.9961 0.9924", "-134 61", "0 0"), "hotspots300": ("0.9930 0.9895", "71 -271", "1 0"), "hotspots50": ("0.9905 0.9921", "-47 172", "30 -36")}}
for n, d in S2.items():
    for k, (f1s, tot, near) in d.items():
        for i, rk in enumerate([load(T2)["scaling_rep1"][f"N{n}/rep1"], load(T2)["scaling_rep2"][f"N{n}"]]):
            chk("TIER2 section 5 table", f"N={n} {k} F1 rep{i+1}", f1s.split()[i], rk[k]["f1"]); chk("TIER2 section 5 table", f"N={n} {k} total extra bp rep{i+1}", tot.split()[i], rk[k]["excess_bp_total"]); chk("TIER2 section 5 table", f"N={n} {k} near-cut bp rep{i+1}", near.split()[i], rk[k]["excess_bp_near"])
M11 = {10: {"windows0": ("0 0", "1 54", "0.9982 0.9956"), "hotspots300": ("0 0", "20 21", "0.9977 0.9962"), "hotspots50": ("101 100", "-44 132", "0.9951 0.9963")},
       20: {"windows0": ("0 4", "7 7", "0.9978 0.9982"), "hotspots300": ("-2 -2", "-24 23", "0.9930 0.9931"), "hotspots50": ("50 7", "-12 -79", "0.9929 0.9923")},
       40: {"windows0": ("0 0", "-134 -15", "0.9961 0.9934"), "hotspots300": ("1 0", "71 -81", "0.9930 0.9861"), "hotspots50": ("30 -35", "-47 144", "0.9905 0.9888")}}
for n, d in M11.items():
    for k, (near, tot, f1s) in d.items():
        r1 = load(T2)["scaling_rep1"][f"N{n}/rep1"][k]; r2 = RUN(f"scaling/N{n}/rep2")["seam_metrics"][k]
        for i, (a, b, c) in enumerate([(r1["excess_bp_near"], r1["excess_bp_total"], r1["f1"]), (r2["excess_bp_near_cut"], r2["excess_bp_total"], r2["truvari"]["f1"])]):
            chk("manuscript Tables 11/11b / TIER3 E3", f"N={n} {k} near-cut bp rep{i+1}", near.split()[i], a); chk("manuscript Tables 11/11b", f"N={n} {k} total extra bp rep{i+1}", tot.split()[i], b); chk("manuscript Tables 11/11b / TIER3 E3", f"N={n} {k} F1 rep{i+1}", f1s.split()[i], c)
for n, (nd, bp, w, c, r) in {10: ("13,442", "1,008,293", "153", "365", "972"), 20: ("18,218", "1,011,246", "249", "712", "1,181"), 40: ("23,120", "1,013,737", "525", "1,745", "2,210")}.items():
    mm = RUN(f"scaling/N{n}/rep2")["monolithic"]
    for lab, wv, fv in [("nodes", nd, mm["nodes"]), ("bp", bp, mm["bp"]), ("wall", w, mm["wall_s"]), ("cpu", c, mm["cpu_s"]), ("rss", r, mm["peak_rss_mb"])]:
        chk("manuscript Table 10 rep2 rows", f"N={n} monolithic rep2 {lab}", wv, fv)
for n, (nd, bp) in {10: ("13,449", "1,008,401"), 20: ("18,196", "1,011,251"), 40: ("22,904", "1,013,633")}.items():
    mm = load(T2)["scaling_rep2"][f"N{n}"]["mono"]
    chk("TIER2 section 5 table (rep2 column)", f"N={n} monolithic rep2 nodes (tier2.json)", nd, mm["nodes"]); chk("TIER2 section 5 table (rep2 column)", f"N={n} monolithic rep2 bp (tier2.json)", bp, mm["bp"])
chk("TIER3 E3 text", "N=40 windows0 CPU rep2 (text 1,779)", "1779", RUN("scaling/N40/rep2")["windows0"]["cpu_s"])
chk("TIER3 E3 text", "N=40 monolithic wall rep2 (text 525)", "525", RUN("scaling/N40/rep2")["monolithic"]["wall_s"])
chk("TIER3 E3 text", "N=40 monolithic CPU rep2 (text 1,745)", "1745", RUN("scaling/N40/rep2")["monolithic"]["cpu_s"])
chk("TIER3 p98 text", "22q11.2 p98 mono recall outside SD (text 0.003)", "0.003", RUN("p98/r22/rep1")["monolithic"]["truth"]["all"]["other"]["recall"])
chk("manuscript 3.7", "p98 22q11.2 monolithic GRCh38 path revisit (text 9.1%)", "9.1", 100 * RS_["p98"]["runs_p98/r22/rep1/monolithic/final.gfa"])
chk("manuscript 3.7", "p98 17q21.31 monolithic GRCh38 path revisit (text 11.2%)", "11.2", 100 * RS_["p98"]["runs_p98/r17/rep1/monolithic/final.gfa"])
chk("TIER4 summary", "17q21.31 mono GRCh38 revisit in Tier 3 with 4 haplotypes, p90 (text 11%)", "11", 100 * RS_["rep1"]["runs/r17/rep1/monolithic/final.gfa"])
chk("TIER4 summary", "17q21.31 mono GRCh38 revisit p90 6 haplotypes (text over 17%)", "17", 100 * [v for k, v in load(HRD("p90", 1))["graphs"]["r17.mono"]["path_revisit_share"].items() if k.startswith("GRCh38")][0])
chk("TIER4 arm", "arm: max path revisit share at N=20/40 chunked (text: every path 0.1% or less), in %", "0.1", 100 * max(max(A_[n]["graphs"]["arm.hotspots1m"]["path_revisit_share"].values()) for n in (20, 40)))
chk("TIER4 arm", "SV call difference between graphs at N=6, max (text: 25 to 40 of 1,700)", "40", max(abs(g1["truth_a100k"]["sv"]["total"]["tp_base"] - g2["truth_a100k"]["sv"]["total"]["tp_base"]) for g1, g2 in [(m6, h6), (m6, w6), (h6, w6)]))
chk("TIER2 section 4", "block compression N=10 random max (text 0.030)", "0.030", load(T2)["block_compression"]["summary"]["10"]["random_max"])
chk("TIER4 E7", "22q11.2 mono SV F1 minimum over p90/p98 reps a10k excl. trapped (text 0.78 to 0.84)", "0.78", min(load(HRD(p, r))["graphs"]["r22.mono"]["truth_a10k"]["sv"]["total"]["f1"] for p in ["p90", "p98"] for r in [1, 2]))
chk("TIER4 E7", "monolithic 22q11.2 peak memory max GB (text 1.9)", "1.9", max(load(HRD(p, r))["graphs"]["r22.mono"]["cost"]["max_peak_rss_mb"] for p in ["p90", "p98"] for r in [1, 2]) / 1000)

# ============================================================ output
print("# chunking.py output\n")
print("| N-id | value | unit | what it is | source file + key path / computation |\n|---|---|---|---|---|")
for r in ROWS:
    print("| " + " | ".join(str(c).replace("|", "/").replace("\n", " ") for c in r) + " |")
print(f"\nTotal N-ids: {len(ROWS)}\n")
print("## Write-up / manuscript number vs file value\n")
print("| status | document | quantity | as written | from file |\n|---|---|---|---|---|")
for c in CHECKS:
    print("| " + " | ".join(c) + " |")
print(f"\nMISMATCH count: {sum(1 for c in CHECKS if c[0]=='MISMATCH')} of {len(CHECKS)}\n")
print("## SHA-256 of every file read\n")
print("| file | SHA-256 |\n|---|---|")
for p in sorted(SHA):
    print(f"| {p} | {SHA[p]} |")
