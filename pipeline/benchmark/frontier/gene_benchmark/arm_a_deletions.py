#!/usr/bin/env python3
"""Whether arm A's size limit hides whole-gene deletions, and a side version of A that keeps them (B07).

    arm_a_deletions.py deconstruct GRAPH.gfa RAW.vcf            vg deconstruct as arm A runs it, before vcfbub (needs docker)
    arm_a_deletions.py IN.fa RAW.vcf EXPORTS_DIR GENES.tsv OUT_DIR

Arm A filters with vcfbub -a 10000, which removes every site that has an allele over 10,000 bases. OUT_DIR gets
  A.vcf           arm A plus the removed sites at which a haplotype loses a whole gene. A site can span both genes, and one
                  record over both windows would hide the copy that is left, so the allele is split into records first
                  (split()): from the raw site and GRCh38 only, and only if they give back the allele exactly. Only the
                  haplotypes that lose a gene carry these records. Over the site they replace what arm A says of them;
                  everywhere else, and for the other haplotypes, arm A stays as it is.
  exports.json    for export_causes.py and the readout, with this version as its only arm, under the name A
  deletions.json  totals: what the raw sites that span a gene say, and A's wrong bases next to that; it names nobody
"""
import collections
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, ".."), os.path.join(HERE, "..", "..", "tier3"), os.path.join(HERE, "..", "..", "..", "..")]
from gene_benchmark import arms, copy_evidence, export_causes, variant_count  # noqa: E402
from heldout import compose  # noqa: E402
from pathwalk_call import revcomp  # noqa: E402

LIMIT = 10_000   # arm A's vcfbub -a


def deconstruct(gfa, out):
    from score_vs_truth import docker
    gfa, out = os.path.abspath(gfa), os.path.abspath(out)
    docker(f"vg deconstruct -P GRCh38 -a {gfa} 2>/dev/null > {out}", sorted({os.path.dirname(gfa), os.path.dirname(out)}))


def spanning(raw, genes, start):
    """Raw sites that reach over a whole gene: (span, ref, alts, level, conflict samples, [((sample, hap), allele)])."""
    names = []
    with open(raw) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                names = f[9:]
                continue
            p, ref, alts = int(f[1]) - 1, f[3].upper(), f[4].upper().split(",")
            if not any(p <= g.start and g.end <= p + len(ref) for g in genes):
                continue
            info = dict(x.partition("=")[::2] for x in f[7].split(";"))
            gts = [((s, str(h)), a) for s, x in zip(names, f[9:]) if s not in arms.REFERENCES
                   for h, a in enumerate((x.split(":")[0].replace("/", "|") + "|.").split("|")[:2], 1)]
            yield (p, p + len(ref)), ref, alts, info.get("LV", "0"), set(info.get("CONFLICT", "").split(",")), gts


def split(ref, alt):
    """[(start, end, ref bases, alt bases)] that turn ref into alt: the best chain of minimap2 alignments on one strand, with
    everything between their equal stretches as a change. An inverted part becomes inserted sequence."""
    import mappy
    hits = sorted((h.r_st, h.q_st, h.r_en, h.q_en, h.mlen, h.cigar)
                  for h in mappy.Aligner(seq=ref, preset="asm5", extra_flags=0x4000000).map(alt) if h.is_primary and h.strand == 1)
    best = []   # (score, index of the hit before)
    for i, x in enumerate(hits):
        gains = [(x[4], -1)]
        for j, y in enumerate(hits[:i]):
            both = max(y[2] - x[0], y[3] - x[1], 0)   # bases that two neighbours both claim count once
            if y[2] < x[2] and y[3] < x[3] and both < x[4]:
                gains.append((best[j][0] + x[4] - both, j))
        best.append(max(gains))
    chain, i = [], max(range(len(hits)), key=lambda i: best[i][0]) if hits else -1
    while i >= 0:
        chain.append(hits[i]); i = best[i][1]
    out, r, q = [], 0, 0

    def change(r2, q2):
        if ref[r:r2] != alt[q:q2]:
            diffs, unread = variant_count.differences(ref[r:r2], alt[q:q2]) if min(r2 - r, q2 - q) else ((), True)
            out.extend([(r + p, r + p + len(a), a, b) for p, a, b in diffs] if not unread else [(r, r2, ref[r:r2], alt[q:q2])])
    for rs, qs, _, _, _, cigar in reversed(chain):
        for n, op in cigar:
            if op == 7:
                cut = max(r - rs, q - qs, 0)   # what the hit before has already
                if cut < n:
                    change(rs + cut, qs + cut)
                    r, q = rs + n, qs + n
            rs += n * (op in (2, 7, 8)); qs += n * (op in (1, 7, 8))
    change(len(ref), len(alt))
    if compose(ref, 0, len(ref), out)[::2] != (alt, []):
        raise SystemExit("FATAL: the split records do not give back the allele")
    return out


def main(argv=None):
    v = sys.argv[1:] if argv is None else argv
    if v[0] == "deconstruct":
        return deconstruct(*v[1:])
    source, raw, exdir, genes, out = v
    chrom, start, R, haps = arms.split_source(arms.read_fasta(source))
    genes = arms.read_genes(genes, chrom, start, len(R))
    seqs, H = [R[g.start:g.end] for g in genes], {h: "N".join(c.values()) for h, c in haps.items()}
    have = {h: len(export_causes.gene_copies(q, seqs)) for h, q in H.items()}
    with open(os.path.join(exdir, "exports.json")) as fh:
        meta = json.load(fh)
    avcf = os.path.join(exdir, meta["arms"]["A"]["vcf"])
    A = arms.read_export(avcf, chrom, start, len(R))
    says, sites, kept, memo = collections.defaultdict(set), collections.Counter(), [], {}

    def holds(s):
        if s not in memo:
            memo[s] = len(export_causes.gene_copies(s, seqs)) if len(s) > 0.9 * min(map(len, seqs)) else 0
        return memo[s]
    for (p, e), ref, alts, level, conflict, gts in spanning(raw, genes, start):
        removed = max(map(len, [ref] + alts)) > LIMIT
        inside = [g for g in genes if p <= g.start and g.end <= e]
        sites[f"level {level}, {len(inside)} genes inside, {'removed' if removed else 'kept'} by the limit"] += 1
        loses = {}
        for h, a in gts:
            if h not in H:
                continue
            if a == ".":
                word = "conflict" if h[0] in conflict else "missing"
            elif a == "0":
                word = "as_GRCh38"
            else:
                s = alts[int(a) - 1]
                exact = s in H[h] or revcomp(s) in H[h]
                word = ("deletes_a_gene" if holds(s) < len(inside) else "other_sequence_with_the_genes") + ("" if exact else "_but_not_as_the_haplotype")
                if holds(s) < len(inside) and removed:
                    loses[h] = a
            for g in inside:
                says[h, g.name].add(word)
        if loses:
            kept.append((p, ref, alts, loses))
    table, wrong = collections.Counter(), collections.defaultdict(collections.Counter)
    for h, q in H.items():
        copies = export_causes.gene_copies(q, seqs)
        for g in genes:
            word = " and ".join(sorted(says[h, g.name])) or "no_site_spans_it"
            table[f"assembly has {have[h]}, raw sites say: {word}"] += 1
            gaps = [tuple(y) for y in copy_evidence.unknown_spans(g, A[h], None)]
            if gaps != [(g.start, g.end)]:
                d = export_causes.nearest(export_causes.spell(R, g, A[h], gaps), q, copies)[0]
                if d is not None:
                    wrong[word].update(windows=1, wrong_bases=d, windows_without_one=d == 0)
    if os.path.realpath(out) == os.path.realpath(exdir):
        raise SystemExit("FATAL: OUT_DIR must not be EXPORTS_DIR")
    os.makedirs(out, exist_ok=True)
    own, over = collections.defaultdict(dict), collections.defaultdict(list)   # record: {haplotype}; haplotype: site spans
    for p, ref, alts, loses in kept:
        parts = {a: split(ref, alts[int(a) - 1]) for a in set(loses.values())}
        for h, a in loses.items():
            if any(x < p + len(ref) and p < y for x, y in over[h]):
                raise SystemExit("FATAL: two sites over one place")
            over[h].append((p, p + len(ref)))
            for s, e, x, y in parts[a]:
                s, e = p + s, p + e
                if not x or not y:   # VCF needs a base on both sides
                    s -= 1; x, y = R[s] + x, R[s] + y
                own[s, x, y][h] = True
    with open(avcf) as fh, open(os.path.join(out, "A.vcf"), "w") as to:
        recs, names = [], []
        for line in fh:
            if line.startswith("#"):
                names = line.rstrip("\n").split("\t")[9:]
                to.write(line)
                continue
            f = line.rstrip("\n").split("\t")
            p = int(f[1]) - 1 - start
            for i, s in enumerate(names, 9):
                gt = (f[i].split(":")[0].replace("/", "|") + "|.").split("|")[:2]
                for h, a in enumerate(gt, 1):
                    for x, y in over.get((s, str(h)), ()):
                        if p < y and x < p + len(f[3]):
                            if a not in "0." and not (x <= p and p + len(f[3]) <= y):
                                raise SystemExit("FATAL: a record of arm A reaches across the end of an added site")
                            gt[h - 1] = "0"
                            f[i] = "|".join(gt)
            recs.append((p, "\t".join(f) + "\n"))
        for (p, x, y), who in sorted(own.items()):
            gt = ["|".join("1" if (s, h) in who else "0" for h in "12") for s in names]
            recs.append((p, "\t".join([chrom, str(start + p + 1), ".", x, y, "60", ".", ".", "GT"] + gt) + "\n"))
        to.writelines(x for _, x in sorted(recs, key=lambda x: x[0]))
    meta["arms"] = {"A": {**meta["arms"]["A"], "vcf": "A.vcf", "vcf_sha256": arms.sha256(os.path.join(out, "A.vcf")),
                          "also": "the sites over the limit where a haplotype loses a whole gene, split into records"}}
    with open(os.path.join(out, "exports.json"), "w") as fh:
        json.dump(meta, fh, indent=1)
    with open(os.path.join(out, "deletions.json"), "w") as fh:
        json.dump({"schema_version": arms.schema.SCHEMA_VERSION, "limit": LIMIT, "raw_sites_that_span_a_gene": dict(sites),
                   "windows": dict(table), "wrong_bases_of_A_by_what_the_raw_sites_say": {k: dict(v) for k, v in wrong.items()},
                   "sites_added": len(kept), "records_they_were_split_into": len(own),
                   "haplotypes_that_lose_a_gene_at_them": len({h for k in kept for h in k[3]})}, fh, indent=1)


if __name__ == "__main__":
    main()
