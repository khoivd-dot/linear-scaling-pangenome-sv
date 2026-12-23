#!/usr/bin/env python3
"""Helpers of arms_22q.sh: the first real run of the matched arms, on the 22q11.2 development graph (B07 job 7).

    fasta LOG HAPS REF OUT        the graph's input again: GRCh38 plus the 40 assembly intervals. The intervals come from
                                  the saved path-walk log, so no assembly has to be aligned to find them.
    paths SOURCE GRAPH OUT        does every graph path spell its input sequence?
    compare SOURCE OLD NEW OUT    calls that a saved VCF and a new one share, one count per carrier haplotype

fasta reads HPRC assemblies over HTTPS by index. The JSON files hold totals only, no sample names.
"""
import argparse
import concurrent.futures
import csv
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, ".."), os.path.join(HERE, "..", "..", "tier4")]
from gene_benchmark import arms  # noqa: E402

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


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for cmd, names in (("fasta", "log haps ref out"), ("paths", "source graph out"), ("compare", "source old new out")):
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
    out = paths(a.source, a.graph) if a.cmd == "paths" else compare(a.source, a.old, a.new)
    with open(a.out, "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
