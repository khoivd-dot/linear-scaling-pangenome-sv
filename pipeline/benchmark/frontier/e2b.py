#!/usr/bin/env python3
"""Frontier E2b (docs/frontier/FRONTIER_E4.md section 3): locus consistency of released graph nodes.

    e2b.py nodes LOCUS GFA_CMD OUT_PREFIX       two passes over a released whole-chromosome GFA (GFA_CMD is a shell
                                               command that prints the GFA, run twice, e.g. "zstd -dc chr22.gfa.zst")
    e2b.py contigs OUT_PREFIX.trav.tsv.gz       print the query contigs that have a step on a locus node
    e2b.py paf CONTIGS.txt < PAF > OUT.paf      keep every PAF record (with its CIGAR) of those contigs
    e2b.py consistency LOCUS OUT_PREFIX PAF OUT.tsv   project traversals to GRCh38 and report L(n) per window

Pass 1 reads segment lengths and the GRCh38 path, and cuts the GRCh38 subpath over the locus (sets.py REGIONS)
at node boundaries. Pass 2 walks every other path and keeps, for each step on a node of that subpath, the
haplotype, contig and the contig offset of the step's first base. Unlike extract_locus.py, no haplotype and no
paralogous copy is dropped. A traversal is projected to GRCh38 through the PAF record of its contig whose query
interval holds the offset, by walking that record's CIGAR. L(n) = number of clusters of a node's projected
positions (a new cluster after a gap over 10 kb) that hold traversals from at least 2 haplotypes.
"""
import array
import bisect
import collections
import gzip
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "tier4"))
from extract_locus import parse_path  # noqa: E402
from sets import REGIONS  # noqa: E402

WIN = 10_000
GAP = 10_000
CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def lines_of(cmd):
    p = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    yield from p.stdout
    if p.wait():
        raise SystemExit(f"FATAL: {cmd} exited {p.returncode}")


def pass1(lines, chrom, start, end):
    """Segment lengths and {node: GRCh38 offset of its first visit on the locus subpath}."""
    ref = f"GRCh38#0#{chrom}"
    seglen, refs = array.array("I"), []
    for line in lines:
        t = line[:1]
        if t == "S":
            _, sid, seq = line.split("\t", 3)[:3]
            i = int(sid)
            if i >= len(seglen):
                seglen.extend([0] * (i + 1 - len(seglen)))
            seglen[i] = len(seq.rstrip("\n"))
        elif t in "PW":
            name = line[2:line.index("\t", 2)] if t == "P" else "#".join(line.split("\t", 4)[1:4])
            if name == ref or name.startswith(ref + ":"):
                refs.append(parse_path(line))
    locus = {}
    for (_, off), g in refs:
        pos = off
        for n in g:
            L = seglen[abs(n)]
            if pos + L > start and pos < end:
                locus.setdefault(abs(n), pos)
            pos += L
            if pos >= end:
                break
    if not locus:
        raise SystemExit(f"FATAL: no {ref} path covers {start}-{end}")
    return seglen, locus


def pass2(lines, chrom, seglen, locus):
    """Yield (path name, contig offset, node) for every step of a non-GRCh38 path on a locus node."""
    ref = f"GRCh38#0#{chrom}"
    for line in lines:
        if line[:1] not in "PW":
            continue
        (name, off), steps = parse_path(line)
        if name.startswith(ref) or name.startswith("GRCh38#") or name.startswith("CHM13#"):
            continue
        o = off
        for n in steps:
            a = abs(n)
            if a in locus:
                yield name, o, a
            o += seglen[a]


def cmd_nodes(a):
    chrom, start, end = REGIONS[a.locus]
    seglen, locus = pass1(lines_of(a.gfa_cmd), chrom, start, end)
    with gzip.open(a.out_prefix + ".nodes.tsv.gz", "wt") as fh:
        fh.write("node\tlen\tgrch38\n")
        for n, p in sorted(locus.items(), key=lambda kv: kv[1]):
            fh.write(f"{n}\t{seglen[n]}\t{p}\n")
    k = 0
    with gzip.open(a.out_prefix + ".trav.tsv.gz", "wt") as fh:
        fh.write("contig\toffset\tnode\n")
        for name, o, n in pass2(lines_of(a.gfa_cmd), chrom, seglen, locus):
            fh.write(f"{name}\t{o}\t{n}\n")
            k += 1
    print(json.dumps({"locus": a.locus, "nodes": len(locus), "traversals": k}))


def read_trav(path):
    with gzip.open(path, "rt") as fh:
        next(fh)
        for line in fh:
            c, o, n = line.rstrip("\n").split("\t")
            yield c, int(o), int(n)


def cmd_contigs(a):
    seen = set()
    for c, _, _ in read_trav(a.trav):
        seen.add(c)
    print("\n".join(sorted(seen)))


def cmd_paf(a):
    want = set(open(a.contigs).read().split())
    for line in sys.stdin:
        if line[:line.find("\t")] in want:
            sys.stdout.write(line)


def project(rec, offsets):
    """GRCh38 positions of sorted query offsets inside one PAF record (CIGAR walk); None where the offset falls in
    an insertion. rec = (qs, qe, strand, tname, ts, te, cigar)."""
    qs, qe, strand, _, ts, _, cigar = rec
    ks = sorted(((qe - 1 - o) if strand == "-" else (o - qs), i) for i, o in enumerate(offsets))
    out = [None] * len(offsets)
    q = t = 0
    j = 0
    for m in CIG.finditer(cigar):
        L, op = int(m.group(1)), m.group(2)
        cq = L if op in "MI=X" else 0
        ct = L if op in "MDN=X" else 0
        while j < len(ks) and ks[j][0] < q + cq:
            out[ks[j][1]] = ts + t + (ks[j][0] - q) if ct else None
            j += 1
        q += cq
        t += ct
        if j == len(ks):
            break
    return out


HAPBITS, POSBITS = 10, 32


def encode(ci, pos, hap):
    return (ci << (POSBITS + HAPBITS)) | (pos << HAPBITS) | hap


def decode(x):
    return x >> (POSBITS + HAPBITS), (x >> HAPBITS) & ((1 << POSBITS) - 1), x & ((1 << HAPBITS) - 1)


def contig_groups(trav_gz):
    """(contig, [(offset, node)]) one contig at a time: the traversal file sorted by contig on disk first, so memory
    holds one contig's traversals, not the locus's tens of millions."""
    p = subprocess.Popen(f"zcat {trav_gz} | tail -n +2 | LC_ALL=C sort -t$'\\t' -k1,1 -S 1G", shell=True,
                         stdout=subprocess.PIPE, text=True, executable="/bin/bash")
    cur, items = None, []
    for line in p.stdout:
        c, o, n = line.rstrip("\n").split("\t")
        if c != cur:
            if cur is not None:
                yield cur, items
            cur, items = c, []
        items.append((int(o), int(n)))
    if cur is not None:
        yield cur, items
    if p.wait():
        raise SystemExit("FATAL: sorting the traversal file failed")


def read_paf(path):
    """{contig: sorted [(qs, qe, strand, tname, ts, te, cigar)]}."""
    out = collections.defaultdict(list)
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            cg = next((x[5:] for x in f[12:] if x.startswith("cg:Z:")), None)
            if cg is None:
                continue
            out[f[0]].append((int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8]), cg))
    for v in out.values():
        v.sort()
    return out


def clusters(placed, gap=GAP):
    """Number of clusters of (chrom, pos, haplotype) placements holding >= 2 haplotypes; a new cluster starts at
    a chromosome change or a gap over `gap` bp."""
    n, cur, last = 0, set(), None
    for c, p, h in sorted(placed):
        if last is not None and (c != last[0] or p - last[1] > gap):
            n += len(cur) >= 2
            cur = set()
        cur.add(h)
        last = (c, p)
    return n + (len(cur) >= 2)


def holder(recs, starts, o, look=50):
    """Index of a record whose query interval holds offset o (records may overlap a little), or None."""
    i = bisect.bisect_right(starts, o) - 1
    for j in range(i, max(-1, i - look), -1):
        if recs[j][0] <= o < recs[j][1]:
            return j
    return None


def cmd_consistency(a):
    chrom, start, end = REGIONS[a.locus]
    nodes = {}
    with gzip.open(a.prefix + ".nodes.tsv.gz", "rt") as fh:
        next(fh)
        for line in fh:
            n, L, p = map(int, line.split("\t"))
            nodes[n] = (L, p)
    paf = read_paf(a.paf)
    pos = collections.defaultdict(lambda: array.array("q"))   # node -> encoded (chrom, GRCh38 pos, haplotype)
    chroms, haps = {}, {}
    stats = collections.Counter()
    for c, tr in contig_groups(a.prefix + ".trav.tsv.gz"):
        hap = haps.setdefault("#".join(c.split("#")[:2]), len(haps))
        recs = paf.get(c, [])
        starts = [r[0] for r in recs]
        per_rec = collections.defaultdict(list)
        stats["contigs"] += 1
        for o, n in tr:
            i = holder(recs, starts, o)
            if i is None:
                stats["unprojected_no_record"] += 1
                continue
            per_rec[i].append((o, n))
        for i, items in per_rec.items():
            r = recs[i]
            got = project(r, [o for o, _ in items])
            ci = chroms.setdefault(r[3], len(chroms))
            for (o, n), g in zip(items, got):
                if g is None:
                    stats["unprojected_insertion"] += 1
                else:
                    stats["projected" if r[3] == f"GRCh38#0#{chrom}" else "projected_other_chrom"] += 1
                    pos[n].append(encode(ci, g, hap))
    win = collections.defaultdict(lambda: collections.Counter())
    for n, (L, p) in nodes.items():
        w = p // WIN
        Ln = clusters([decode(x) for x in pos.get(n, ())])
        win[w]["nodes"] += 1
        win[w]["bp"] += L
        win[w]["bp_L2"] += L if Ln >= 2 else 0
        win[w]["nodes_L2"] += Ln >= 2
        win[w]["traversals"] += len(pos.get(n, []))
    with open(a.out_tsv, "w") as fh:
        fh.write("chrom\tstart\tnodes\tbp\tbp_L2\tshare_bp_L2\tnodes_L2\tprojected_traversals\n")
        for w in sorted(win):
            c = win[w]
            fh.write(f"{chrom}\t{w * WIN}\t{c['nodes']}\t{c['bp']}\t{c['bp_L2']}\t"
                     f"{c['bp_L2'] / c['bp']:.4f}\t{c['nodes_L2']}\t{c['traversals']}\n")
    json.dump({"locus": a.locus, "nodes": len(nodes), "haplotypes": len(haps), **stats},
              open(os.path.splitext(a.out_tsv)[0] + ".json", "w"), indent=1)
    print(a.locus, dict(stats))


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("nodes"); s.add_argument("locus"); s.add_argument("gfa_cmd"); s.add_argument("out_prefix")
    s = sub.add_parser("contigs"); s.add_argument("trav")
    s = sub.add_parser("paf"); s.add_argument("contigs")
    s = sub.add_parser("consistency"); s.add_argument("locus"); s.add_argument("prefix"); s.add_argument("paf")
    s.add_argument("out_tsv")
    a = ap.parse_args(argv)
    {"nodes": cmd_nodes, "contigs": cmd_contigs, "paf": cmd_paf, "consistency": cmd_consistency}[a.cmd](a)


if __name__ == "__main__":
    main()
