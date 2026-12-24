#!/usr/bin/env python3
"""Helpers of arms_22q.sh: the first real run of the matched arms, on the 22q11.2 development graph (B07 job 7).

    fasta LOG HAPS REF OUT        the graph's input again: GRCh38 plus the 40 assembly intervals. The intervals come from
                                  the saved path-walk log, so no assembly has to be aligned to find them.
    paths SOURCE GRAPH OUT        does every graph path spell its input sequence?
    compare SOURCE OLD NEW OUT    calls that a saved VCF and a new one share, one count per carrier haplotype
    rebuild SOURCE SAVED NEW SEGDUPS OUT    what a second graph build changes in arms A and B, by segmental duplication.
                                  SAVED: the unzipped ho-panels artifact; NEW: the folder arms.py export wrote, with the
                                  reconstruct_rows.tsv of arms_22q.sh

fasta reads HPRC assemblies over HTTPS by index. The JSON files hold totals only, no sample names.
"""
import argparse
import collections
import concurrent.futures
import csv
import json
import os
import re
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, ".."), os.path.join(HERE, "..", "..", "tier4")]
from gene_benchmark import arms  # noqa: E402
from gene_benchmark.score import merged  # noqa: E402
from heldout import sd_zone, trim  # noqa: E402

LOG_LINE = re.compile(r"(([^#\s]+)#([12])#([^:\s]+)):(\d+)-(\d+): \d+ calls, anchored \d+/(\d+) bp")


def intervals(log, table):
    """[(name, url, contig, start, end)] in the graph's input order, from the path-walk log and the haplotype table."""
    with open(table) as fh:
        rows = {(r["sample"], r["hap"]): r for r in csv.DictReader(fh, delimiter="\t")}
    out = []
    with open(log) as fh:
        for m in filter(None, map(LOG_LINE.match, fh)):
            contig, sample, hap, short, a, b, size = m.groups()
            r = rows.pop((sample, hap), None)
            if r is None or r["contig"] != short or int(b) - int(a) != int(size):
                raise SystemExit("FATAL: the log and the haplotype table do not describe the same graph")
            out.append((f"{contig}:{a}-{b}", r["url"], short, int(a), int(b)))
    if rows or not out:
        raise SystemExit(f"FATAL: {len(rows)} haplotypes of the table are not in the log")
    return out


def fasta(log, table, ref, out, chrom, start, end, jobs=8):
    import pysam
    from chunk_fasta import fetch, write_record

    def one(row):
        name, url, short, a, b = row
        with pysam.FastaFile(url) as f:
            contig = [n for n in f.references if n == short or n.endswith("#" + short)]
        if len(contig) != 1:
            raise SystemExit("FATAL: a contig of the table is not in its assembly")
        return name, fetch(url, contig[0], a, b, False, None)

    rows = intervals(log, table)
    with concurrent.futures.ThreadPoolExecutor(jobs) as pool, open(out, "w") as fh:
        f = pysam.FastaFile(ref)
        write_record(fh, f"GRCh38#0#{chrom}:{start}-{end}", f.fetch(f.references[0], start, end).upper())
        for name, seq in pool.map(one, rows):
            write_record(fh, name, seq)
    print(f"{len(rows) + 1} sequences -> {out}")


def paths(source, gfa):
    seqs, got = arms.read_fasta(source), arms.graph_paths(gfa)
    same = sum(got.get(n) == s for n, s in seqs.items())
    return {"input_sequences": len(seqs), "graph_paths": len(got), "paths_that_spell_their_input": same,
            "passed": same == len(seqs) == len(got)}


def compare(source, old, new):
    chrom, start, R, _ = arms.split_source(arms.read_fasta(source))
    a, b = ({(h, c) for h, x in arms.read_export(p, chrom, start, len(R)).items() for c in x["calls"]} for p in (old, new))
    if {h for h, _ in a} != {h for h, _ in b}:
        raise SystemExit("FATAL: the two files do not carry calls for the same haplotypes")
    return {"unit": "one call on one carrier haplotype", "saved": len(a), "new": len(b), "shared": len(a & b),
            "identical_files": arms.sha256(old) == arms.sha256(new)}


def left_aligned(R, call):
    """The change alone, an insertion or deletion at the leftmost place that spells the same sequence."""
    s, e, ins = trim(call[0], call[2], call[3])
    if s == e or not ins:
        seq = ins or R[s:e]
        while s > 0 and R[s - 1] == seq[-1]:
            seq = seq[-1] + seq[:-1]; s -= 1; e -= 1
        ins = seq if ins else ""
    return s, e, ins


def shares(old, new, zone):
    """old, new: {(haplotype, call)}. Counts and shares by zone; share = shared calls over calls in either build."""
    out = {}
    for name, keep in [("all", None)] + [(z, z) for z in sorted({zone(c) for _, c in old | new})]:
        a, b = ({x for x in y if keep is None or zone(x[1]) == keep} for y in (old, new))
        out[name] = {"saved": len(a), "new": len(b), "shared": len(a & b), "share": round(len(a & b) / len(a | b), 4)}
    per = []
    for h in {h for h, _ in old | new}:
        a, b = ({c for g, c in y if g == h} for y in (old, new))
        per.append(len(a & b) / len(a | b))
    out["share_per_haplotype"] = {k: round(f(per), 4) for k, f in (("lowest", min), ("median", statistics.median), ("highest", max))}
    return out


def rebuild(source, saved, new, segdups):
    from score_vs_truth import load_bed
    chrom, start, R, haps = arms.split_source(arms.read_fasta(source))
    sd = merged((chrom, a, b) for a, b in zip(*load_bed(segdups, chrom)) if a < start + len(R) and start < b)
    sd = tuple(zip(*[x[1:] for x in sd])) or ((), ())
    seen = {}

    def zone(s, e):
        if (s, e) not in seen:   # sd_zone() reads only where the changed bases are
            seen[(s, e)] = sd_zone(start + s, "A" * (e - s), "" if e > s else "A", sd)
        return seen[(s, e)]

    files = {"A saved": f"{saved}/deconstruct.vcf", "A new": f"{new}/A.vcf", "B saved": f"{saved}/pathwalk.vcf", "B new": f"{new}/B.vcf"}
    ex = {k: arms.read_export(p, chrom, start, len(R)) for k, p in files.items()}
    out = {"unit": "one call on one carrier haplotype", "calls_as_written": {}, "calls_left_aligned": {}}
    for arm in "AB":
        a, b = ({(h, c) for h, x in ex[f"{arm} {v}"].items() for c in x["calls"]} for v in ("saved", "new"))
        out["calls_as_written"][arm] = shares(a, b, lambda c: zone(*trim(c[0], c[2], c[3])[:2]))
        a, b = ({(h, left_aligned(R, c)) for h, c in x} for x in (a, b))
        out["calls_left_aligned"][arm] = shares(a, b, lambda c: zone(*c[:2]))

    def place(a, b):   # segments end at unique anchors, so one that touches a duplication usually spans its edge
        return "non_sd" if zone(a, b) == "non_sd" else "overlaps_sd"

    rows, status = [], lambda why: arms.DISPOSITIONS[why][0]   # noqa: E731
    total = arms.reconstruct(R, haps, ex, rows=rows)["totals"]
    seg = collections.defaultdict(dict)
    for name, s, h, a, b, why in rows:
        seg[(s, h, a, b)][name] = status(why)
    pairs = collections.defaultdict(collections.Counter)
    for (_, _, a, b), got in seg.items():   # segments where the assembly or any of the four exports differs from GRCh38
        for arm in "AB":   # no row: the assembly and this export both equal GRCh38
            pairs[f"{arm} {place(a, b)}"]["|".join(got.get(f"{arm} {v}", "verified") for v in ("saved", "new"))] += 1
    out["segments"] = {"total": total["segments"], "source_differs": total["segments_source_differs"],
                       "status_saved_then_new": {k: dict(sorted(v.items())) for k, v in sorted(pairs.items())}}

    t = collections.defaultdict(lambda: collections.defaultdict(collections.Counter))
    with open(f"{new}/reconstruct_rows.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            a, b = int(r["start0"]) - start, int(r["end0"]) - start
            if status(r["reason"]) != "verified":
                t[r["arm"]][place(a, b)][f"{status(r['reason'])} segments"] += 1
                t[r["arm"]][place(a, b)][f"{status(r['reason'])} reference_bp"] += b - a
    out["new_build_not_verified_by_zone"] = {arm: {z: dict(sorted(c.items())) for z, c in sorted(v.items())} for arm, v in sorted(t.items())}
    inside, at = 0, start
    for a, b in zip(*sd):
        inside += max(0, min(b, start + len(R)) - max(a, at)); at = max(at, b)
    out["region_bp"], out["region_bp_in_segdups"] = len(R), inside
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for cmd, names in (("fasta", "log haps ref out"), ("paths", "source graph out"), ("compare", "source old new out"),
                       ("rebuild", "source saved new segdups out")):
        p = sub.add_parser(cmd)
        for n in names.split():
            p.add_argument(n)
    f = sub.choices["fasta"]
    f.add_argument("--chrom", default="chr22"); f.add_argument("--start", type=int, default=18_600_000)
    f.add_argument("--end", type=int, default=21_500_000)
    a = ap.parse_args(argv)
    if a.cmd == "fasta":
        fasta(a.log, a.haps, a.ref, a.out, a.chrom, a.start, a.end)
        return
    out = (paths(a.source, a.graph) if a.cmd == "paths" else compare(a.source, a.old, a.new) if a.cmd == "compare"
           else rebuild(a.source, a.saved, a.new, a.segdups))
    with open(a.out, "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
