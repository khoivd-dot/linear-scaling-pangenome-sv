#!/usr/bin/env python3
"""Tier 4 experiment sets: regions, chunkings and haplotypes, and the GitHub job matrices for one run.

    sets.py plan SET N            JSON for the workflow: samples, build units, graphs, regions
    sets.py prefixes SET N        SAMPLE#HAP list in input order
    sets.py haps SET N SAMPLE     rows of the haplotype table for one sample (region, prefix, assembly, contig, url)
    sets.py region REGION         chrom start end

SET arm   chr21:15-46 Mb, the first N haplotypes of haps_arm.tsv (N = 6, 20 or 40);
          mono + hotspots1m, plus windows1m when N <= 6
SET hard  17q21.31 and 22q11.2 (Tier 3 regions), HG00673, HG00733, HG002 (N = 6); mono + windows0
SET cuts  the same regions and haplotypes; mono + windows0 + sdsplit (extra cuts between paralogous copies
          that share a chunk) + ctrl (the same number of extra cuts where they separate nothing); Tier 5
SET heldout  22q11.2, the first N haplotypes of haps_heldout.tsv (20 release 2 samples, HG00673 first, then
          select_samples.py's seeded draw; HG00733 left out); mono only (frontier-heldout, docs/frontier/FRONTIER_HELDOUT.md).
          Samples named in $HELDOUT_LEAVE_OUT (comma-separated) are also left out.
SET e3    17q21.31 and 22q11.2, the first N rows per region of haps_e3.tsv (the 20 heldout people, N = 40);
          frontier E3 arms (docs/frontier/FRONTIER_E3.md): mono, F, R, windows0, plus per-setting extras ($E3_SETTING);
          $E3_SPOT=1: the spot-check replicate (r17 mono and F only)
SET e6    17q21.31, the first N rows of haps_e6.tsv (E3's 20 people, then 30 more; N = 100); frontier E6
          (docs/frontier/FRONTIER_E6.md): mono, monox (mono with pggb -x auto) and windows0; scores E3's 40 haplotypes
    sets.py scored SET N REGION   haplotypes scored against truth
    sets.py truth-samples SET N   TRUTH_SAMPLES for tier4/truth.sh
    sets.py e3-arm STRATEGY       PAF arm and -k override of an E3 strategy
    sets.py e3-arms REGION        filtered PAF arms frontier/e3_paf.sh makes for a region
"""
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REGIONS = {"arm": ("chr21", 15_000_000, 46_000_000), "r17": ("chr17", 45_400_000, 46_600_000),
           "r22": ("chr22", 18_600_000, 21_500_000),
           # Frontier E2 (docs/frontier/FRONTIER_E2.md): ends in unique sequence outside the GIAB v3.3 segdups
           "r5": ("chr5", 69_400_000, 71_500_000),     # SMN1/SMN2, NAIP
           "r16": ("chr16", 28_200_000, 30_500_000),   # 16p11.2 BP1-BP5
           "r7": ("chr7", 72_300_000, 74_925_000)}     # 7q11.23 Williams-Beuren with both LCR blocks


def haps(set_, n):
    if set_ == "arm":
        rows = list(csv.DictReader(open(os.path.join(HERE, "haps_arm.tsv")), delimiter="\t"))[:n]
        return [dict(r, region="arm") for r in rows]
    if set_ == "heldout":
        out = set(filter(None, os.environ.get("HELDOUT_LEAVE_OUT", "").replace(" ", "").split(",")))
        rows = list(csv.DictReader(open(os.path.join(HERE, "haps_heldout.tsv")), delimiter="\t"))[:n]
        return [r for r in rows if r["sample"] not in out]
    if set_ == "e3":
        rows = list(csv.DictReader(open(os.path.join(HERE, "haps_e3.tsv")), delimiter="\t"))
        regs = os.environ.get("E3_REGIONS", "r17 r22").split()   # the go/no-go job needs r17 only
        return [r for reg in regs for r in [x for x in rows if x["region"] == reg][:n]]
    if set_ == "e6":
        return list(csv.DictReader(open(os.path.join(HERE, "haps_e6.tsv")), delimiter="\t"))[:n]
    return list(csv.DictReader(open(os.path.join(HERE, "haps_hard.tsv")), delimiter="\t"))


def strategies(set_, n):
    if set_ == "arm":
        return [("arm", "mono"), ("arm", "hotspots1m")] + ([("arm", "windows1m")] if n <= 6 else [])
    if set_ == "heldout":
        return [("r22", "mono")]
    if set_ == "e6":
        return [("r17", "mono"), ("r17", "monox"), ("r17", "windows0")]
    if set_ == "e3":
        return e3_strategies(os.environ.get("E3_SETTING", "p95k79"))
    if set_ == "cuts":
        return [(r, s) for r in ("r17", "r22") for s in ("mono", "windows0", "sdsplit", "ctrl")]
    return [(r, s) for r in ("r17", "r22") for s in ("mono", "windows0")]


# Frontier E3 arms (docs/frontier/FRONTIER_E3.md). Single-chunk strategies other than mono are monolithic builds from the
# shared wfmash PAF of their region: F = positional filter (D = 100 kb; F25k, F400k sensitivity), R = reciprocal-best,
# Mk311 / Mk79 = the unfiltered PAF with the other -k (diagnostic). Their manifests are copies of <region>.mono.tsv.
E3_PAF_ARMS = {"mono": "M", "F": "F", "F25k": "F25k", "F400k": "F400k", "R": "R", "Mk311": "M", "Mk79": "M"}
E3_K = {"Mk311": 311, "Mk79": 79}


def e3_strategies(setting):
    if os.environ.get("E3_SPOT") == "1":   # the spot-check replicate: a second wfmash run, arms M and F at 17q21.31
        return [("r17", "mono"), ("r17", "F")]
    out = [(r, s) for r in ("r17", "r22") for s in ("mono", "F", "R", "windows0")]
    if setting == "p95k79":
        out += [("r17", "F25k"), ("r17", "F400k"), ("r17", "Mk311")]
    elif setting == "p98k311":
        out += [("r17", "Mk79")]
    return out


def scored(set_, n, region):
    """Haplotypes scored against truth: HG002 has no GIAB regions in 17q21.31; E3 scores every panel haplotype."""
    if set_ == "e3":
        return [f"{r['sample']}#{r['hap']}" for r in haps(set_, n) if r["region"] == region]
    if set_ == "e6":   # the E3 people, who have assembly truth
        return scored("e3", 40, region)
    h = ["HG00673#1", "HG00673#2", "HG00733#1", "HG00733#2"]
    return h if region == "r17" else h + ["HG002#1", "HG002#2"]


def manifest(region, strategy):
    return os.path.join(HERE, "manifests", f"{region}.{strategy}.tsv")


def chunk_ids(region, strategy):
    return [r["chunk_id"] for r in csv.DictReader(open(manifest(region, strategy)), delimiter="\t")]


def prefixes(set_, n):
    out = []
    for r in haps(set_, n):
        p = f"{r['sample']}#{r['hap']}"
        if p not in out:
            out.append(p)
    return out


def main():
    cmd, *args = sys.argv[1:]
    if cmd == "region":
        print(*REGIONS[args[0]])
        return
    if cmd == "region-bed":   # frontier/e2c.sh fallback: the five SD loci as GRCh38 PanSN BED
        for k in ("r22", "r17", "r16", "r7", "r5"):
            c, s, e = REGIONS[k]
            print(f"GRCh38#0#{c}\t{s}\t{e}\t{k}")
        return
    if cmd == "e3-arm":   # sets.py e3-arm STRATEGY -> PAF arm and -k override ("-" = none)
        print(E3_PAF_ARMS.get(args[0], "-"), E3_K.get(args[0], "-"))
        return
    if cmd == "e3-arms":   # sets.py e3-arms REGION -> the filtered PAFs frontier/e3_paf.sh makes for it
        st = e3_strategies(os.environ.get("E3_SETTING", "p95k79"))
        print(" ".join(sorted({E3_PAF_ARMS[s] for r, s in st if r == args[0] and s in E3_PAF_ARMS} - {"M"})))
        return
    set_, n = args[0], int(args[1])
    if cmd == "prefixes":
        print(" ".join(prefixes(set_, n)))
    elif cmd == "scored":
        print(" ".join(scored(set_, n, args[2])))
    elif cmd == "truth-samples":   # tier4/truth.sh TRUTH_SAMPLES: assembly truth from the HPRC winnowmap BAMs
        src = haps("e3", 40) if set_ == "e6" else haps(set_, n)   # E6: truth for E3's people only
        print(" ".join(f"{s}:HPRC" for s in dict.fromkeys(r["sample"] for r in src)))
    elif cmd == "haps":
        for r in haps(set_, n):
            if r["sample"] == args[2]:
                print("\t".join([r["region"], f"{r['sample']}#{r['hap']}", r["assembly"], r["contig"], r["url"]]))
    elif cmd == "plan":
        st = strategies(set_, n)
        units = [{"region": reg, "strategy": s, "chunk": c, "id": f"{reg}.{s}.{c}"}
                 for reg, s in st for c in chunk_ids(reg, s)]
        # the largest builds first, so they start before the runner queue fills
        units.sort(key=lambda u: len(chunk_ids(u["region"], u["strategy"])) > 1)
        samples = list(dict.fromkeys(p.split("#")[0] for p in prefixes(set_, n)))
        print(json.dumps({"samples": samples,
                          "units": units, "graphs": [{"region": reg, "strategy": s, "id": f"{reg}.{s}"} for reg, s in st],
                          "regions": sorted({reg for reg, _ in st})}))


if __name__ == "__main__":
    main()
