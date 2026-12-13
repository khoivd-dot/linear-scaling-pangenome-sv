#!/usr/bin/env python3
"""Frontier E6 (docs/frontier/FRONTIER_E6.md): graph edit distance between PGGB graphs and the E6 summary.

    e6.py rename IN.gfa OUT.gfa
        Copy a GFA with every P-line name cut to SAMPLE#HAP#CONTIG: the ':start-end' subrange of a monolithic
        build's input FASTA is dropped, so the same haplotype has the same name in a monolithic and a stitched
        graph (rs-pancat-compare matches paths by name only). Fails on W-lines or on names that collide.
    e6.py parse PANCAT.tsv OUT.json [--min-paths N]
        Read rs-pancat-compare's stdout. Fails (exit 1) when a path pair had different lengths ('# Error'), when
        fewer than N paths were shared, when no breakpoint was shared (E = 0), or when the distance line is missing:
        the tool exits 0 in all of these cases (vetting note, /mnt/project-files/pangenome/e6/VET_PANCAT.md).
    e6.py summary OUT.json --pancat DIR --rep1 T4.json --rep2 T4.json [--e3 T4.json]
        One JSON: cost, in-SD F1 and edit distances per graph pair (section 3 of FRONTIER_E6.md).
"""
import argparse
import glob
import json
import math
import os
import re
import statistics
import sys

SUBRANGE = re.compile(r":\d+-\d+$")
STRATEGIES = ("mono", "monox", "windows0")


def rename(src, dst):
    seen = {}
    n = 0
    with open(src) as fi, open(dst, "w") as fo:
        for line in fi:
            if line.startswith("W\t"):
                sys.exit(f"FATAL: {src} has W-lines; e6.py rename handles P-lines only")
            if line.startswith("P\t"):
                f = line.split("\t", 2)
                new = SUBRANGE.sub("", f[1])
                if new in seen:
                    sys.exit(f"FATAL: {f[1]} and {seen[new]} both become {new}")
                seen[new] = f[1]
                line = f"P\t{new}\t{f[2]}"
                n += 1
            fo.write(line)
    if not n:
        sys.exit(f"FATAL: {src} has no P-lines")
    return n


DIST = re.compile(r"^# Distance: (\d+) \(E=(\d+), S=(\d+), M=(\d+)(?:, SP=(\d+))?\)")


def parse(path, min_paths=1):
    res = {"paths": [], "path_bp": {}, "errors": [], "per_path": {}}
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("# Intersection of paths:"):
                res["paths"] = re.findall(r'"([^"]*)"', line)
            elif line.startswith("## "):
                name, bp = line[3:].rsplit("\t", 1)
                res["path_bp"][name] = int(bp)
            elif line.startswith("# Error"):
                res["errors"].append(line)
            elif line.startswith("# Distance:"):
                m = DIST.match(line)
                if m:
                    res.update(D=int(m[1]), E=int(m[2]), S=int(m[3]), M=int(m[4]), SP=int(m[5] or 0))
            elif line and not line.startswith("#"):
                p = line.split("\t")
                if len(p) >= 3 and p[2] in ("S", "M"):
                    res["per_path"][p[0]] = res["per_path"].get(p[0], 0) + 1
    problems = []
    if "D" not in res:
        problems.append("no distance line")
    if res["errors"]:
        problems.append(f"{len(res['errors'])} path pairs with different lengths")
    if len(res["paths"]) < min_paths:
        problems.append(f"{len(res['paths'])} shared paths (need {min_paths})")
    if res.get("E") == 0:
        problems.append("no shared breakpoint (E = 0)")
    if "D" in res and sum(res["per_path"].values()) != res["D"]:
        problems.append(f"edit rows {sum(res['per_path'].values())} != D {res['D']}")
    res["problems"] = problems
    bp = sum(res["path_bp"].get(p, 0) for p in res["paths"])
    res["compared_bp"] = bp
    if "D" in res and bp:
        res["D_per_mb"] = round(res["D"] / bp * 1e6, 3)
        per = [res["per_path"].get(p, 0) / res["path_bp"][p] * 1e6 for p in res["paths"] if res["path_bp"].get(p)]
        res["median_path_D_per_mb"] = round(statistics.median(per), 3) if per else None
        res["paths_with_no_edit"] = sum(res["per_path"].get(p, 0) == 0 for p in res["paths"])
    res["n_paths"] = len(res["paths"])
    del res["path_bp"]
    return res


def sparse_fraction(n):
    """pggb's -x auto (pggb 4225c6c, lines 421-427): min(1, ln(n) / n * 10), n = the -n value (all input paths)."""
    return min(1.0, math.log(n) / n * 10)


def sd_f1(g, key):
    t = (g or {}).get(key)
    if not t:
        return None
    per = [h["all"]["f1_sd"] for h in t.get("per_hap", {}).values() if h["all"].get("n_sd")]
    sd = t["all"]["sd"]
    if not sd.get("tp_comp") and not sd.get("fp"):   # 0 TP and 0 FP: a pipeline fault, not a score (E3 Deviation 1)
        return {"invalid": "no calls scored (0 TP, 0 FP)"}
    return {"pooled": t["all"]["sd"]["f1"], "median_per_hap": round(statistics.median(per), 4) if per else None,
            "haplotypes": len(per)}


def revisit_summary(rv):
    """Reference path's revisit share and the median over haplotype paths (graph_eval.revisits gives one per path)."""
    if not isinstance(rv, dict) or not rv:
        return rv
    ref = [v for k, v in rv.items() if k.startswith("GRCh38#")]
    haps = [v for k, v in rv.items() if not k.startswith("GRCh38#")]
    return {"reference": ref[0] if ref else None, "median_haplotype": round(statistics.median(haps), 4) if haps else None}


def graph_row(g):
    if not g:
        return None
    c = g["cost"]
    return {"cpu_s": c.get("cpu_s"), "sum_wall_s": c.get("sum_wall_s"), "max_wall_s": c.get("max_wall_s"),
            "max_peak_rss_mb": c.get("max_peak_rss_mb"), "chunks": g.get("chunks"),
            "stitch_s": g.get("stitch_s"), "peak_rss_mb_after_stitch": g.get("peak_rss_mb_after_stitch"),
            "nodes": g.get("stats", {}).get("nodes"), "total_bp": g.get("stats", {}).get("total_bp"),
            "haplotypes_identical_to_monolithic": g.get("haplotypes_identical_to_monolithic"),
            "path_revisit_share": revisit_summary(g.get("path_revisit_share")),
            "in_sd_f1_deconstruct_a10k": sd_f1(g, "truth_a10k"),
            "in_sd_f1_pathwalk_refill": sd_f1(g, "truth_pathwalk_refill")}


def summary(a):
    runs = {"rep1": json.load(open(a.rep1)), "rep2": json.load(open(a.rep2))}
    out = {"n_haplotypes": runs["rep1"]["n_haplotypes"], "pggb": runs["rep1"]["pggb"],
           "x_auto_fraction": round(sparse_fraction(runs["rep1"]["n_haplotypes"] + 1), 4),   # + GRCh38
           "graphs": {r: {s: graph_row(d["graphs"].get(f"r17.{s}")) for s in STRATEGIES} for r, d in runs.items()}}
    if a.e3:
        e3 = json.load(open(a.e3))
        out["e3_40_haplotypes"] = {"pggb": e3["pggb"], "rep": e3["rep"],
                                   "graphs": {s: graph_row(e3["graphs"].get(f"r17.{s}")) for s in ("mono", "windows0")}}
    out["edit_distance"] = {}
    for f in sorted(glob.glob(os.path.join(a.pancat, "*.json"))):
        out["edit_distance"][os.path.basename(f)[:-5]] = json.load(open(f))
    json.dump(out, open(a.out, "w"), indent=1)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("rename"); r.add_argument("src"); r.add_argument("dst")
    p = sub.add_parser("parse"); p.add_argument("tsv"); p.add_argument("out"); p.add_argument("--min-paths", type=int, default=1)
    s = sub.add_parser("summary"); s.add_argument("out"); s.add_argument("--pancat", required=True)
    s.add_argument("--rep1", required=True); s.add_argument("--rep2", required=True); s.add_argument("--e3")
    a = ap.parse_args(argv)
    if a.cmd == "rename":
        print(f"{rename(a.src, a.dst)} P-lines renamed")
    elif a.cmd == "parse":
        res = parse(a.tsv, a.min_paths)
        json.dump(res, open(a.out, "w"), indent=1)
        print({k: res.get(k) for k in ("D", "E", "S", "M", "n_paths", "D_per_mb", "problems")})
        if res["problems"]:
            sys.exit(1)
    else:
        summary(a)


if __name__ == "__main__":
    main()
