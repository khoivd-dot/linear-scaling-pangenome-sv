#!/usr/bin/env python3
"""How near any k-mer inside two genes comes to telling them apart in a panel (B07). No reads, no calls of the readout.

    marker_limits.py IN.fa EXPORTS.json GENES.tsv OUT.json [--base NAME:POS0:B1:B2] [--k 31 51 71] [--fragment 500]

The readout lets a k-mer mark a gene when at least 90% of that gene's panel copies have it and no copy of the other gene
does. This script makes the same count from the panel's assemblies (IN.fa, the graph's input) and from each arm's export,
and shows how far the k-mers are from the rule. It describes; no rule is set from it.

Differences from the readout: every haplotype's copy counts, also when two are the same; GRCh38's own copies do not count;
and copies with an unknown stretch are left out. K-mers that GRCh38 has elsewhere in the region are dropped, as there.

Names. Assembled copies are named by the reference's rule where the locus has one (SMN: 10 kb past the 3' end), otherwise by
the 31-mers past the 3' end that one gene has (export_causes.Namer). An export's copies have the readout's name, and at a
locus named by flank also the name of their GRCh38 window. --base adds a naming by one base: a label, the base's place on
the first gene (GRCh38, 0-based, + strand) and the bases of the two genes in the order of GENES.tsv.

For each source, naming, k and gene (own = share of its copies that have a k-mer, other = share of the other gene's):
  marks                     k-mers that meet both conditions
  best                      [own, other, k-mers]: no k-mer has a higher own without a higher other
  most_copies_have          k-mers with own >= 0.9
  if_other_may_reach        for limits on other: k-mers with own >= 0.9, and the share of the gene within one fragment length of
                            one, on the copy that has the most of them
  tenths                    where the ones with other <= 0.1 lie on that copy, in tenths from the gene's 5' end
OUT.json has totals over the panel and names nobody.
"""
import argparse
import collections
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from gene_benchmark import arms, copy_evidence as ce, export_causes, schema, variant_count  # noqa: E402
from pathwalk_call import revcomp  # noqa: E402

HAVE, STEPS, NEAR = 0.9, (0, 0.02, 0.05, 0.1, 0.2, 0.5), 0.1


def assembled(R, H, genes, flank):
    """[(name or None, sequence along GRCh38's + strand)] of the gene copies on the panel's assemblies."""
    seqs, name, out = [R[g.start:g.end] for g in genes], export_causes.Namer(R, genes), []
    for contigs in H.values():
        for q in contigs.values():
            for c in export_causes.gene_copies(q, seqs):
                tail = name.tail(q, c)
                said = ((ce.name_by_flank(R, genes, tail, flank) if len(tail) == flank else None) if flank
                        else name(q, c))
                s = q[c[0]:c[1]]
                out.append((said if said in name.only else None, s if c[2] == 1 else revcomp(s)))
    return out


def exported(R, genes, export, covered, flank):
    """([(window, name by the readout's rule, sequence)], copies left out for an unknown stretch) of one arm."""
    out, partly = [], 0
    for h, x in sorted(export.items()):
        spans = None if covered is None else covered.get(h, [])
        for g in genes:
            calls, gaps = ce.known_calls(g.start, g.end, x, spans)
            if gaps:
                partly += gaps != [[g.start, g.end]]
                continue
            out.append((g.name, ce.name_copy(R, genes, x, spans, g, flank) if flank else g.name,
                        ce.spell(R, g.start, g.end, calls, [])[0]))
    return out, partly


def base_of(gene_seq, at, s):
    """The base that a copy has at place `at` of a gene, or None when a longer change or no alignment covers it."""
    diffs, unread = variant_count.differences(gene_seq, s)
    if any(a <= at < b for a, b, _ in unread):
        return None
    for p, a, b in diffs:
        if p <= at < p + len(a):
            return b[at - p] if len(a) == len(b) else None
    return gene_seq[at]


def near_places(x, copies, k, reach, minus):
    """(share of the gene within reach of a k-mer of x, their tenths), on the copy that has the most of x."""
    at, s = max((([i for i, y in enumerate(ce.kmer_list(s, k)) if y in x], s) for s in copies), key=lambda v: len(v[0]))
    near, done = 0, 0
    for i in at:
        lo, hi = max(done, i - reach), min(len(s), i + k + reach)
        near, done = near + max(0, hi - lo), max(done, hi)
    tenths = collections.Counter((9 - 10 * i // len(s)) if minus else 10 * i // len(s) for i in at)
    return round(near / len(s), 4), {str(t): tenths[t] for t in sorted(tenths)}


def limits(copies, genes, k, background, reach):
    """copies: [(name or None, sequence)]"""
    seqs = {g.name: [s for n, s in copies if n == g.name] for g in genes}
    out = {"copies": {**{n: len(v) for n, v in seqs.items()}, "no name": sum(n is None for n, _ in copies)}}
    if not all(seqs.values()):
        return out
    have = {n: collections.Counter() for n in seqs}
    for n, v in seqs.items():
        for s in v:
            have[n].update(ce.kmers(s, k) - background)
    for g, o in (genes, genes[::-1]):
        own, other = len(seqs[g.name]), len(seqs[o.name])
        pairs = collections.Counter((m, have[o.name][x]) for x, m in have[g.name].items())
        best, low = [], other + 1
        for m, y in sorted(pairs, key=lambda p: (-p[0], p[1])):
            if y < low:
                low = y
                best.append([round(m / own, 4), round(y / other, 4), pairs[m, y]])
        most = {x: have[o.name][x] / other for x, m in have[g.name].items() if m >= HAVE * own}
        r = out[g.name] = {"marks": sum(y == 0 for y in most.values()), "best": best, "most_copies_have": len(most), "if_other_may_reach": {}}
        for s in STEPS:
            x = {x for x, y in most.items() if y <= s}
            share, tenths = near_places(x, seqs[g.name], k, reach, g.strand == "-") if x else (0, {})
            r["if_other_may_reach"][str(s)] = [len(x), share]
            if s == NEAR:
                r["tenths"] = tenths
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for x in ("source", "exports", "genes", "out", "--base"):
        ap.add_argument(x)
    ap.add_argument("--k", type=int, nargs="+", default=[31, 51, 71]); ap.add_argument("--fragment", type=int, default=500)
    a = ap.parse_args(argv)
    chrom, start, R, H = arms.split_source(arms.read_fasta(a.source))
    genes = arms.read_genes(a.genes, chrom, start, len(R))
    if len(genes) != 2 or genes[0].strand != genes[1].strand:
        raise SystemExit("FATAL: two genes on one strand are needed")
    bad, _, ex, cov = arms.matched(a.source, a.exports)
    if bad:
        raise SystemExit(f"FATAL: the arms are not matched: {bad}")
    flank = ce.NAMED_BY_FLANK.get(ce.locus_of(genes), 0)
    sources = {"assemblies": ({"named_by_the_rule": assembled(R, H, genes, flank)}, 0)}
    for arm in ex:
        copies, partly = exported(R, genes, ex[arm], cov[arm], flank)
        sources[arm] = ({"named_by_the_rule": [c[1:] for c in copies],
                         **({"named_by_window": [(c[0], c[2]) for c in copies]} if flank else {})}, partly)
    if a.base:
        label, pos, *letters = a.base.split(":")
        g = genes[0]
        at, seq = int(pos) - start - g.start, R[g.start:g.end]
        if seq[at] != letters[0]:
            raise SystemExit("FATAL: GRCh38 does not have the first base there")
        says = dict(zip(letters, (x.name for x in genes)))
    ends = sorted((g.start, g.end) for g in genes)
    rest = [R[:ends[0][0]], R[ends[0][1]:ends[1][0]], R[ends[1][1]:]]
    back = {k: ce.union(ce.kmers(s, k) for s in rest) for k in a.k}
    res = {"schema_version": schema.SCHEMA_VERSION, "most_copies": HAVE, "fragment": a.fragment, "sources": {}}
    for title, (named, partly) in sources.items():
        r = res["sources"][title] = {"copies": len(named["named_by_the_rule"]), "left_out_for_an_unknown_stretch": partly}
        if a.base:
            by_base = [(says.get(base_of(seq, at, s)), s) for _, s in named["named_by_the_rule"]]
            r["name_and_" + label] = dict(sorted(collections.Counter(
                f"name {n or 'none'}, base of {b or 'neither'}" for (n, _), (b, _) in zip(named["named_by_the_rule"], by_base)).items()))
            named["named_by_" + label] = by_base
        for how, copies in named.items():
            r[how] = {f"k{k}": limits(copies, genes, k, back[k], a.fragment) for k in a.k}
    with open(a.out, "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
