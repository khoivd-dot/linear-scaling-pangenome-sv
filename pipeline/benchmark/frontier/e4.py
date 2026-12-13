"""Frontier E4: excess-copy map from HPRC release 2's GRCh38 PAF, per-window error labels, and the frozen tests.

docs/frontier/FRONTIER_E4.md is the pre-registration; section numbers below refer to it.

    e4.py map PAF|- OUT_PREFIX [--exclude-tsv tier4/haps_e3.tsv] [--small-panel S1,S2,...|auto]   (section 2.1)
    e4.py dryrun TRUTH_DIR REGION OUT_JSON --haps H#1 H#2 ... --segdups segdups.bed            (section 2.4 check 1)
    e4.py labels WORK_DIR TRUTH_DIR REGION OUT_TSV --haps H#1 ...                               (section 2.2)

`map` reads the PAF as text (pipe `curl ... | bgzip -dc` into it). TRUTH_DIR holds the Tier 4 truth files
REGION_SAMPLE_HAP.vcf / .bed; WORK_DIR is score_vs_truth.py's `<out>_work` with its `truvari_all_SAMPLE_HAP/` dirs.
"""
import argparse
import bisect
import collections
import csv
import gzip
import json
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "tier4"))
from sets import REGIONS  # noqa: E402

WIN = 10_000
CHROMS = ("chr17", "chr22")
MERGE = 10_000        # query gap and target gap for merging records into one copy
TOL = 1_000           # target overlap allowed between collinear records
MIN_COVER_BP = 1_000  # a haplotype covers a window if >= 1 kb of it has target depth >= 1
MIN_HAPS = 50         # windows covered by fewer panel haplotypes get no score
SIZES = (5_000, 10_000, 20_000)


# ---------------------------------------------------------------- map (section 2.1)

def parse_paf(lines, chroms=CHROMS):
    """{query haplotype 'S#H': [(contig, strand, qs, qe, chrom, ts, te, mapq)]} for records on GRCh38 chroms."""
    want = {f"GRCh38#0#{c}": c for c in chroms}
    out = collections.defaultdict(list)
    for line in lines:
        f = line.split("\t", 12)
        if len(f) < 12 or f[5] not in want:
            continue
        q = f[0].split("#")
        if len(q) < 3:
            continue
        out[f"{q[0]}#{q[1]}"].append((f[0], f[4], int(f[2]), int(f[3]), want[f[5]], int(f[7]), int(f[8]), int(f[11])))
    return out


def merge_copies(recs, gap=MERGE, overlap=TOL):
    """Merge records of one haplotype into copies. Two records consecutive along the same query contig, strand and
    target chromosome merge when the query gap is < gap and they are collinear on the target: for '+' the next
    record starts at most `overlap` bp before the previous one ends and at most `gap` bp after it (for '-' the same,
    target running backwards). A tandem duplication (the next record steps back on the target) stays two copies.
    Returns [(chrom, ts, te)] target spans, one per copy."""
    out, cur = [], None
    for r in sorted(recs, key=lambda r: (r[0], r[1], r[4], r[2])):
        contig, strand, qs, qe, chrom, ts, te, _ = r
        ok = False
        if cur and (contig, strand, chrom) == cur["key"] and qs - cur["qe"] < gap:
            lts, lte = cur["last"]
            ok = (lte - overlap <= ts <= lte + gap) if strand == "+" else (lts - gap <= te <= lts + overlap)
        if ok:
            cur["qe"], cur["last"] = max(cur["qe"], qe), (ts, te)
            cur["ts"], cur["te"] = min(cur["ts"], ts), max(cur["te"], te)
        else:
            if cur:
                out.append((chrom_of(cur), cur["ts"], cur["te"]))
            cur = {"key": (contig, strand, chrom), "qe": qe, "last": (ts, te), "ts": ts, "te": te}
    if cur:
        out.append((chrom_of(cur), cur["ts"], cur["te"]))
    return out


def chrom_of(c):
    return c["key"][2]


def window_copies(spans, win):
    """{(chrom, window index): c} for one haplotype: c = median target depth over the covered bases of the
    window; only windows with >= MIN_COVER_BP covered bases appear."""
    ev = collections.defaultdict(list)
    for chrom, ts, te in spans:
        for w in range(ts // win, (te - 1) // win + 1):
            lo, hi = max(ts, w * win), min(te, (w + 1) * win)
            ev[(chrom, w)] += [(lo, 1), (hi, -1)]
    out = {}
    for k, e in ev.items():
        e.sort()
        segs, depth, prev = collections.Counter(), 0, None
        for pos, d in e:
            if prev is not None and pos > prev and depth > 0:
                segs[depth] += pos - prev
            depth += d
            prev = pos
        covered = sum(segs.values())
        if covered < MIN_COVER_BP:
            continue
        half, acc = covered / 2, 0
        for d in sorted(segs):
            acc += segs[d]
            if acc >= half:
                out[k] = d
                break
    return out


def excess_map(by_hap, haps, win=WIN):
    """{(chrom, w): [n_cover, n_excess]} over the given haplotypes."""
    acc = collections.defaultdict(lambda: [0, 0])
    for h in haps:
        for k, c in window_copies(merge_copies(by_hap[h]), win).items():
            acc[k][0] += 1
            acc[k][1] += c >= 2
    return acc


def mapq_map(by_hap, haps, win=WIN):
    acc = collections.defaultdict(lambda: [0, 0])
    for h in haps:
        for _, _, _, _, chrom, ts, te, mq in by_hap[h]:
            for w in range(ts // win, (te - 1) // win + 1):
                acc[(chrom, w)][0] += mq
                acc[(chrom, w)][1] += 1
    return acc


def panel(by_hap, exclude):
    """Map panel: every haplotype except GRCh38, CHM13 and the excluded people."""
    drop = set(exclude) | {"GRCh38", "CHM13"}
    return sorted(h for h in by_hap if h.split("#")[0] not in drop)


def write_map(path, acc, mq, win, min_haps=MIN_HAPS):
    with open(path, "w") as fh:
        fh.write("chrom\tstart\tend\tn_cover\tn_excess\tA\tmapq_mean\n")
        for (chrom, w) in sorted(acc, key=lambda k: (k[0], k[1])):
            n, x = acc[(chrom, w)]
            m = mq.get((chrom, w))
            a = f"{x / n:.4f}" if n >= min_haps else "NA"
            fh.write(f"{chrom}\t{w * win}\t{(w + 1) * win}\t{n}\t{x}\t{a}\t{m[0] / m[1]:.2f}\n" if m else
                     f"{chrom}\t{w * win}\t{(w + 1) * win}\t{n}\t{x}\t{a}\tNA\n")


def read_people(tsv):
    return {r["sample"] for r in csv.DictReader((l for l in open(tsv) if not l.startswith("#")), delimiter="\t")}


def pick_small(full, pop, per=2, seed=1):
    """Small panel (section 2.3): people with both haplotypes in the panel, 2 per 1000 Genomes superpopulation,
    each superpopulation's people sorted by name then shuffled with random.Random(seed)."""
    from select_realistic2 import ORDER, POP2SUPER
    have = collections.Counter(h.split("#")[0] for h in full)
    both = sorted(s for s, n in have.items() if n >= 2)
    rng, out = random.Random(seed), []
    for sp in ORDER:
        c = [s for s in both if POP2SUPER.get(pop.get(s, "")) == sp]
        rng.shuffle(c)
        out += c[:per]
    return out


def cmd_map(a):
    src = sys.stdin if a.paf == "-" else (gzip.open(a.paf, "rt") if a.paf.endswith(".gz") else open(a.paf))
    by_hap = parse_paf(src)
    exclude = read_people(a.exclude_tsv) if a.exclude_tsv else set()
    full = panel(by_hap, exclude)
    people = set(filter(None, a.small_panel.split(",")))
    if a.small_panel == "auto":
        from select_realistic2 import pedigree
        people = set(pick_small(full, pedigree()[0]))
    small = [h for h in full if h.split("#")[0] in people]
    info = {"records": sum(len(v) for v in by_hap.values()), "haplotypes_in_paf": len(by_hap),
            "panel_full": len(full), "panel_small": small, "excluded_people": sorted(exclude)}
    for win in SIZES:
        mq = mapq_map(by_hap, full, win)
        write_map(f"{a.out_prefix}.full.w{win}.tsv", excess_map(by_hap, full, win), mq, win)
        if small:
            write_map(f"{a.out_prefix}.small.w{win}.tsv", excess_map(by_hap, small, win), mq, win, len(small) // 2)
    json.dump(info, open(f"{a.out_prefix}.info.json", "w"), indent=1)
    if len(by_hap) < a.min_paf_haps or len(full) < a.min_panel:   # a cut-off download must not pass silently
        raise SystemExit(f"FATAL: {len(by_hap)} haplotypes in the PAF (need {a.min_paf_haps}), panel {len(full)} "
                         f"(need {a.min_panel})")
    print(json.dumps({k: v for k, v in info.items() if k != "excluded_people"}))


# ---------------------------------------------------------------- labels (section 2.2) and dry run (2.4)

def region_windows(region, win=WIN):
    chrom, start, end = REGIONS[region]
    return chrom, list(range(start // win, (end - 1) // win + 1))


def bed_cover(path, chrom, win=WIN):
    """{window index: callable bp} from a BED (overlapping intervals merged first)."""
    cov = collections.Counter()
    for st, en in zip(*load_intervals(path, chrom)):
        for w in range(st // win, (en - 1) // win + 1):
            cov[w] += min(en, (w + 1) * win) - max(st, w * win)
    return cov


def vcf_positions(path):
    """1-based POS of every record (plain or gzipped VCF); [] if the file is missing."""
    if not os.path.exists(path):
        return []
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        return [int(l.split("\t", 2)[1]) for l in fh if l.strip() and not l.startswith("#")]


def segdup_fraction(path, chrom, windows, win=WIN):
    cov = bed_cover(path, chrom, win)
    return {w: cov.get(w, 0) / win for w in windows}


def counted(cover, w, win=WIN):
    return cover.get(w, 0) * 2 >= win


def cmd_dryrun(a):
    chrom, ws = region_windows(a.region)
    sd = segdup_fraction(a.segdups, chrom, ws)
    n_haps, truth = collections.Counter(), collections.Counter()
    for h in a.haps:
        s, hp = h.split("#")
        pre = os.path.join(a.truth_dir, f"{a.region}_{s}_{hp}")
        cov = bed_cover(pre + ".bed", chrom)
        bed = load_intervals(pre + ".bed", chrom)
        for w in ws:
            if counted(cov, w):
                n_haps[w] += 1
        for p in vcf_positions(pre + ".vcf"):
            w = (p - 1) // WIN
            if counted(cov, w) and inside(bed, p - 1):
                truth[w] += 1
    rows = [{"start": w * WIN, "n_haps": n_haps[w], "truth_records": truth[w], "segdup_fraction": round(sd[w], 4),
             "scorable": n_haps[w] >= 20 and truth[w] >= 50} for w in ws]
    strata = {"sd0": lambda f: f == 0, "sd_partial": lambda f: 0 < f < 0.5, "sd_ge_half": lambda f: f >= 0.5}
    summary = {k: {"windows": sum(1 for r in rows if t(r["segdup_fraction"])),
                   "scorable": sum(1 for r in rows if t(r["segdup_fraction"]) and r["scorable"])}
               for k, t in strata.items()}
    summary["all"] = {"windows": len(rows), "scorable": sum(r["scorable"] for r in rows)}
    json.dump({"region": a.region, "haps": a.haps, "summary": summary, "windows": rows}, open(a.out_json, "w"), indent=1)
    print(a.region, json.dumps(summary))


def load_intervals(path, chrom):
    """Merged BED intervals of one chromosome as two sorted lists (starts, ends)."""
    iv = sorted((int(f[1]), int(f[2])) for f in (l.split() for l in open(path)) if f and f[0] == chrom)
    merged = []
    for st, en in iv:
        if merged and st <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], en)
        else:
            merged.append([st, en])
    return [x for x, _ in merged], [y for _, y in merged]


def inside(bed, pos0):
    i = bisect.bisect_right(bed[0], pos0) - 1
    return i >= 0 and pos0 < bed[1][i]


def cmd_labels(a):
    WIN = a.win
    chrom, ws = region_windows(a.region, WIN)
    wset = set(ws)
    tot = {w: collections.Counter() for w in ws}
    for h in a.haps:
        s, hp = h.split("#")
        cov = bed_cover(os.path.join(a.truth_dir, f"{a.region}_{s}_{hp}.bed"), chrom, WIN)
        d = os.path.join(a.work_dir, f"truvari_all_{s}_{hp}")
        if not os.path.isdir(d):
            raise SystemExit(f"missing {d}: score_vs_truth.py work dir must be kept")
        keep = {w for w in ws if counted(cov, w, WIN)}
        for w in keep:
            tot[w]["n_haps"] += 1
        for kind in ("tp-base", "fn", "tp-comp", "fp"):
            for p in vcf_positions(os.path.join(d, f"{kind}.vcf.gz")):
                w = (p - 1) // WIN
                if w in wset and w in keep:
                    tot[w][kind] += 1
    with open(a.out_tsv, "w") as fh:
        fh.write("chrom\tstart\tn_haps\ttp_base\tfn\ttp_comp\tfp\n")
        for w in ws:
            c = tot[w]
            fh.write(f"{chrom}\t{w * WIN}\t{c['n_haps']}\t{c['tp-base']}\t{c['fn']}\t{c['tp-comp']}\t{c['fp']}\n")
    print(a.out_tsv, len(ws), "windows")


def cmd_revisits(a):
    """Baseline (section 2.3): per window, the share of GRCh38-path bp on nodes the GRCh38 path visits more than
    once, in a Tier 4 graph whose reference path is GRCh38#0#CHROM[:START-END] (no subrange = offset REGION start)."""
    chrom, start, _ = REGIONS[a.region]
    seglen, ref = {}, None
    for line in open(a.gfa):
        if line.startswith("S\t"):
            f = line.split("\t", 3)
            seglen[int(f[1])] = len(f[2].rstrip("\n"))
        elif line.startswith("P\t") and line.split("\t", 2)[1].startswith(f"GRCh38#0#{chrom}"):
            f = line.split("\t")
            name = f[1]
            off = int(name.rsplit(":", 1)[1].split("-")[0]) if ":" in name else start
            ref = (off, [int(x[:-1]) for x in f[2].split(",")])
    if ref is None:
        raise SystemExit(f"FATAL: no GRCh38#0#{chrom} path in {a.gfa}")
    off, steps = ref
    visits = collections.Counter(steps)
    acc = collections.defaultdict(lambda: [0, 0])
    pos = off
    for n in steps:
        L = seglen[n]
        for w in range(pos // WIN, (pos + L - 1) // WIN + 1):
            bp = min(pos + L, (w + 1) * WIN) - max(pos, w * WIN)
            acc[w][0] += bp
            acc[w][1] += bp if visits[n] > 1 else 0
        pos += L
    with open(a.out_tsv, "w") as fh:
        fh.write("chrom\tstart\tbp\trevisit_share\n")
        for w in sorted(acc):
            fh.write(f"{chrom}\t{w * WIN}\t{acc[w][0]}\t{acc[w][1] / acc[w][0]:.4f}\n")
    print(a.out_tsv, len(acc), "windows")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("map"); m.add_argument("paf"); m.add_argument("out_prefix")
    m.add_argument("--exclude-tsv"); m.add_argument("--small-panel", default="")
    m.add_argument("--min-paf-haps", type=int, default=0); m.add_argument("--min-panel", type=int, default=0)
    d = sub.add_parser("dryrun"); d.add_argument("truth_dir"); d.add_argument("region"); d.add_argument("out_json")
    d.add_argument("--haps", nargs="+", required=True); d.add_argument("--segdups", required=True)
    lb = sub.add_parser("labels"); lb.add_argument("work_dir"); lb.add_argument("truth_dir"); lb.add_argument("region")
    lb.add_argument("out_tsv"); lb.add_argument("--haps", nargs="+", required=True)
    lb.add_argument("--win", type=int, default=WIN)
    rv = sub.add_parser("revisits"); rv.add_argument("gfa"); rv.add_argument("region"); rv.add_argument("out_tsv")
    a = ap.parse_args(argv)
    {"map": cmd_map, "dryrun": cmd_dryrun, "labels": cmd_labels, "revisits": cmd_revisits}[a.cmd](a)


if __name__ == "__main__":
    main()
