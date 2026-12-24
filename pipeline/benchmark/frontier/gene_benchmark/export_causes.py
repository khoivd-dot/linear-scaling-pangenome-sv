#!/usr/bin/env python3
"""Why an arm's export fails the check against its assemblies, and what its panel copies of the genes are worth (B07).

    export_causes.py IN.fa EXPORTS_DIR ROWS.tsv OUT.json [--old ROWS.tsv] [--genes GENES.tsv [--gfa GRAPH.gfa]]

IN.fa is the graph's input, EXPORTS_DIR what `arms.py export` wrote, ROWS.tsv from `arms.py reconstruct --rows`. No reads and
no calls of the readout are used. OUT.json has totals over the panel and names nobody.

local     each segment the check disputes, with 500 bases on both sides as the arm spells them: is that an exact piece of the
          haplotype, on either strand? Then the arm wrote sequence the haplotype has, and the check compared another copy.
          (It does not show that the piece stands in the right place: two copies may be equal over that length.)
          "pieces_joined": two to five exact pieces, each at least 100 bases, with nothing between them, that are not neighbours
          in the haplotype. "across_strands" when no single strand has them all, as at the end of an inversion that no record
          states. "on_one_strand" may also be a wrong mixture of two similar copies.
          --old splits the segments by whether an earlier check (one strand) disputed them too.
naming    which gene each assembled copy belongs to, by 31-mers that only one gene has in the 10 kb past its 3' end. GRCh38's
          own genes are the control.
windows   per gene window: bases that differ from the nearest gene copy of the same haplotype (unknown bases left out), the same
          for plain GRCh38, which copy the window holds, what became of windows that a record reaches across, and gene copies
          that the arm wrote into inserted sequence, where a readout of the gene windows does not see them
graph     how much of each gene window GRCh38 itself walks more than once in the graph: both genes on the same nodes
"""
import argparse
import collections
import json
import os
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, ".."), os.path.join(HERE, "..", "..", "..", "..")]
from gene_benchmark import arms, copy_evidence  # noqa: E402
from heldout import compose  # noqa: E402
from pathwalk_call import revcomp  # noqa: E402

WRONG = {r for r, (status, _) in arms.DISPOSITIONS.items() if status == "misrepresented"}
BESIDE, TAIL, K, PIECE, PIECES = 500, 10_000, 31, 100, 5
count = collections.Counter


def read_rows(path, start):
    with open(path) as fh:
        for f in (x.rstrip("\n").split("\t") for x in fh):
            if f[3] != "start0":
                yield f[0], (f[1], f[2]), int(f[3]) - start, int(f[4]) - start, f[5]


def joined(s, texts):
    """Is s two to PIECES exact pieces of the texts, each at least PIECE long, with nothing between them?"""
    at = n = 0
    while at < len(s) and n < PIECES:
        lo, hi = 0, len(s) - at   # the longest piece from here on
        while lo < hi:
            mid = (lo + hi + 1) // 2
            lo, hi = (mid, hi) if any(s[at:at + mid] in q for q in texts) else (lo, mid - 1)
        if 0 < len(s) - at - lo < PIECE:   # it ran on into the last piece, which needs its own length
            lo = len(s) - at - PIECE
        if lo < PIECE:
            return False
        at += lo; n += 1
    return at == len(s) and n > 1


def local(R, H, exports, covered, rows, old=None):
    out = collections.defaultdict(lambda: collections.defaultdict(count))
    calls = {(a, h): sorted(x["calls"]) for a in exports for h, x in exports[a].items()}
    for a, h, s, e, why in rows:
        if why not in WRONG:
            continue
        lo, hi = max(0, s - BESIDE), min(len(R), e + BESIDE)
        mine = [c for c in calls[a, h] if c[0] < hi and lo < c[1]]
        for _ in range(3):   # a call across the edge moves the edge
            lo, hi = min([lo] + [c[0] for c in mine]), max([hi] + [c[1] for c in mine])
            mine = [c for c in calls[a, h] if c[0] < hi and lo < c[1]]
        spans = None if covered[a] is None else covered[a].get(h, [])
        if any(m[0] < hi and lo < m[1] for m in exports[a][h]["missing"]):
            k = "a_missing_genotype_beside_it"
        elif spans is not None and not any(x <= lo and hi <= y for x, y in spans):
            k = "reaches_outside_what_the_arm_compared"
        else:
            here = compose(R, lo, hi, mine)[0]
            k = ("exact_piece_of_the_haplotype" if any(here in q for q in H[h]) else
                 "pieces_joined_on_one_strand" if joined(here, H[h][::2]) or joined(here, H[h][1::2]) else
                 "pieces_joined_across_strands" if joined(here, H[h]) else "not_in_the_haplotype")
        t = out[a]["" if old is None else "in_the_older_check" if (a, h, s, e) in old else "new"]
        t[why + " " + k] += 1
        t["bp " + why + " " + k] += e - s
    return {a: {k: dict(sorted(v.items())) for k, v in x.items()} for a, x in out.items()}


def gene_copies(q, seqs):
    """[(start, end, strand)] of every near full-length copy of a gene on q."""
    import mappy
    al, got, one = mappy.Aligner(seq=q, preset="asm20", best_n=50), [], []
    for s in seqs:
        got += [(m.r_st, m.r_en, m.strand) for m in al.map(s) if m.q_en - m.q_st >= 0.9 * len(s) and m.mlen >= 0.95 * m.blen]
    for y in sorted(got):   # both genes match at every copy
        if one and y[0] < one[-1][1] - 0.1 * (one[-1][1] - one[-1][0]):
            one[-1] = (min(one[-1][0], y[0]), max(one[-1][1], y[1]), y[2])
        else:
            one.append(y)
    return one


class Namer:
    def __init__(self, R, genes):
        self.plus = genes[0].strand == "+"
        own = {g.name: self.kmers(R, (g.start, g.end, 1 if g.strand == genes[0].strand else -1)) for g in genes}
        self.only = {n: s - set().union(*(t for m, t in own.items() if m != n)) for n, s in own.items()}

    def tail(self, q, copy):
        s, e, strand = copy
        return q[e:e + TAIL] if (strand == 1) == self.plus else revcomp(q[max(0, s - TAIL):s])

    def kmers(self, q, copy):
        t = self.tail(q, copy)
        return {t[i:i + K] for i in range(len(t) - K + 1)}

    def __call__(self, q, copy):
        s = self.kmers(q, copy)
        f = {n: len(s & v) / max(1, len(v)) for n, v in self.only.items()}
        a, b = sorted(f.values(), reverse=True)[:2]
        return max(f, key=f.get) if a >= 0.5 and b <= 0.2 else "unclear"


def nearest(s, q, copies):
    """(differing bases, index) of the copy closest to s, unknown bases of s not counted; (None, None) when none aligns."""
    import mappy
    best = (None, None)
    for i, (a, b, _) in enumerate(copies):
        m = max(mappy.Aligner(seq=q[max(0, a - 2000):b + 2000], preset="asm5", best_n=1).map(s), key=lambda y: y.mlen, default=None)
        if m and m.q_en - m.q_st >= 0.95 * len(s):
            d = max(0, m.NM - s[m.q_st:m.q_en].count("N")) + len(s) - (m.q_en - m.q_st)
            if best[0] is None or d < best[0]:
                best = (d, i)
    return best


def spell(R, g, x, gaps):
    """The gene window as a haplotype's calls spell it, with N for the gaps."""
    calls = [c for c in x["calls"] if g.start <= c[0] and c[1] <= g.end and not any(c[0] < q and p < c[1] for p, q in gaps)]
    return compose(R, g.start, g.end, sorted(calls + [(p, q, R[p:q], "N" * (q - p)) for p, q in gaps], key=lambda c: c[:2]))[0]


def spread(v):
    known = sorted(x for x in v if x is not None)
    out = {"windows": len(v), "exact": known.count(0), "no_copy_aligns": len(v) - len(known)}
    return dict(out, median=statistics.median(known), lowest=known[0], highest=known[-1], sum=sum(known)) if known else out


def windows(R, H, exports, covered, genes):
    seqs, name = [R[g.start:g.end] for g in genes], Namer(R, genes)
    have = {h: gene_copies(H[h][0], seqs) for h in H}
    names = {h: [name(H[h][0], c) for c in have[h]] for h in H}
    res = {"naming": {"kmers_only_one_gene_has": {n: len(v) for n, v in name.only.items()},
                      "control_GRCh38": {f"copy at {g.name}": name(R, c) for g in genes for c in gene_copies(R, seqs)
                                         if c[0] < g.end and g.start < c[1]},
                      "assembled_copies": dict(count(n for v in names.values() for n in v)),
                      "haplotypes_by_names": dict(count(" + ".join(sorted(v)) or "none" for v in names.values()))},
           "assemblies": {"copies": sum(map(len, have.values())), "haplotypes_by_copies": dict(count(map(len, have.values()))),
                          "haplotypes_with_copies_on_both_strands": sum(len({y[2] for y in v}) == 2 for v in have.values())},
           "windows": {"GRCh38 as it is": {g.name: spread([nearest(s, H[h][0], have[h])[0] for h in H]) for g, s in zip(genes, seqs)}}}
    size, memo = min(g.end - g.start for g in genes), {}
    flank = copy_evidence.NAMED_BY_FLANK.get(copy_evidence.locus_of(genes), 0)
    tails = {h: [name.tail(H[h][0], c) for c in have[h]] for h in H}
    ruled = {h: [copy_evidence.name_by_flank(R, genes, t, flank) if len(t) == flank else None for t in v]
             for h, v in tails.items()} if flank else {}

    def inserted(alt):   # strands of the gene copies in a call's inserted sequence, "+" as on GRCh38
        if alt not in memo:
            memo[alt] = [] if len(alt) < 0.9 * size else ["+" if y[2] == 1 else "-" for y in gene_copies(alt, seqs)]
        return memo[alt]
    for a in exports:
        wrong, holds, dropped, per = collections.defaultdict(list), collections.defaultdict(count), count(), count()
        mostly, strands, lost, pairs = count(), count(), 0, count()
        for h, x in exports[a].items():
            spans, given = None if covered[a] is None else covered[a].get(h, []), 0
            extra = [y for c in x["calls"] for y in inserted(c[3])]
            strands.update(extra)
            also = f"assembly has {len(have[h])}, inserted sequence holds {len(extra)}"
            for g in genes:
                gaps = [tuple(y) for y in copy_evidence.unknown_spans(g, x, spans)]
                if gaps == [(g.start, g.end)]:
                    over = [c for c in x["calls"] if c[0] < g.start < c[1] or c[0] < g.end < c[1]]
                    why = ("not_compared" if spans is not None and not any(s < g.end and g.start < e for s, e in spans) else
                           "missing_genotypes" if not over else
                           "a_record_replaces_it_by_a_gene_copy" if any(inserted(c[3]) for c in over) else
                           "a_record_deletes_it")
                    dropped[f"{why}, {also}"] += 1
                    continue
                d, i = nearest(spell(R, g, x, gaps), H[h][0], have[h])
                if flank:   # the readout's name for this panel copy, beside the assembly's by the same rule
                    said = copy_evidence.name_copy(R, genes, x, spans, g, flank)
                    pairs[f"{g.name} window: export says {said or 'no name'}, assembly says "
                          f"{'no copy' if i is None else ruled[h][i] or 'no name'}"] += 1
                if sum(q - p for p, q in gaps) > (g.end - g.start) / 2:   # not counted as given (B06's rule for A-keep)
                    mostly[also] += 1
                    continue
                given += 1
                wrong[g.name].append(d)
                holds[g.name]["no copy" if i is None else names[h][i]] += 1
            lost += max(0, len(have[h]) - given)
            per[f"assembly has {len(have[h])}, windows give {given}, inserted sequence holds {len(extra)}"] += 1
        res["windows"][a] = {**{n: spread(v) for n, v in wrong.items()}, "window_holds_copy_named": {n: dict(v) for n, v in holds.items()},
                             **({"names_by_the_readouts_rule": dict(sorted(pairs.items()))} if flank else {}),
                             "dropped_windows": dict(dropped), "kept_windows_more_than_half_unknown": dict(mostly),
                             "copies_in_inserted_sequence_by_strand": dict(strands), "copies_per_haplotype": dict(per),
                             "assembled_copies_lost": lost}
    return res


def graph(gfa, genes):
    size, walk = {}, []
    with open(gfa) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] == "S":
                size[f[1]] = len(f[2])
            elif f[0] == "P" and f[1].startswith("GRCh38#"):
                walk = [y[:-1] for y in f[2].split(",")]
    times, at, out = count(walk), 0, {g.name: count() for g in genes}
    for n in walk:
        for g in genes:
            here = max(0, min(at + size[n], g.end) - max(at, g.start))
            out[g.name]["bp_walked_once" if times[n] == 1 else "bp_walked_more_than_once"] += here
        at += size[n]
    return {n: {k: x for k, x in v.items() if x} for n, v in out.items()}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for x in ("source", "exports", "rows", "out", "--old", "--genes", "--gfa"):
        ap.add_argument(x)
    a = ap.parse_args(argv)
    chrom, start, R, haps = arms.split_source(arms.read_fasta(a.source))
    H = {h: [s for q in c.values() for s in (q, revcomp(q))] for h, c in haps.items()}
    with open(os.path.join(a.exports, "exports.json")) as fh:
        meta = json.load(fh)["arms"]
    exports = {k: arms.read_export(os.path.join(a.exports, x["vcf"]), chrom, start, len(R)) for k, x in meta.items()}
    covered = {k: arms.read_covered(os.path.join(a.exports, x["covered"]), start) if x["covered"] else None for k, x in meta.items()}
    old = {x[:4] for x in read_rows(a.old, start)} if a.old else None
    res = {"schema_version": arms.schema.SCHEMA_VERSION, "haplotypes": len(H),
           "local": local(R, H, exports, covered, read_rows(a.rows, start), old)}
    if a.genes:
        genes = arms.read_genes(a.genes, chrom, start, len(R))
        res.update(windows(R, H, exports, covered, genes))
        if a.gfa:
            res["graph"] = graph(a.gfa, genes)
    with open(a.out, "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
