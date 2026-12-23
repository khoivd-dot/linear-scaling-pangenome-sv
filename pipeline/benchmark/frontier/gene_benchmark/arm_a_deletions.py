#!/usr/bin/env python3
"""Whether arm A's size limit hides whole-gene deletions, and a side version of A that keeps them (B07).

    arm_a_deletions.py deconstruct GRAPH.gfa RAW.vcf            vg deconstruct as arm A runs it, before vcfbub (needs docker)
    arm_a_deletions.py IN.fa RAW.vcf EXPORTS_DIR GENES.tsv OUT_DIR

Arm A filters with vcfbub -a 10000, which removes every site that has an allele over 10,000 bases. OUT_DIR gets
  A.vcf           arm A plus the removed sites at which a haplotype loses a whole gene. Only those haplotypes carry the
                  allele; the others are written as 0, because arm A keeps what it says about them.
                  A site can span both genes; then both windows are unknown to the readout, as for any record across a gene.
  exports.json    for export_causes.py and the readout, with this version as its only arm, under the name A
  deletions.json  totals: what the raw sites that span a gene say, and A's wrong bases next to that; it names nobody
"""
import collections
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, ".."), os.path.join(HERE, "..", "..", "tier3"), os.path.join(HERE, "..", "..", "..", "..")]
from gene_benchmark import arms, copy_evidence, export_causes  # noqa: E402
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
    with open(avcf) as fh, open(os.path.join(out, "A.vcf"), "w") as to:
        recs, names = [], []
        for line in fh:
            if line.startswith("#"):
                names = line.rstrip("\n").split("\t")[9:]
                to.write(line)
            else:
                recs.append((int(line.split("\t", 2)[1]), line))
        for p, ref, alts, loses in kept:   # only the alleles in use, numbered anew
            use = sorted(set(loses.values()), key=int)
            gt = ["|".join(str(use.index(loses[s, h]) + 1) if (s, h) in loses else "0" for h in "12") for s in names]
            recs.append((start + p + 1, "\t".join([chrom, str(start + p + 1), ".", ref, ",".join(alts[int(a) - 1] for a in use),
                                                   "60", ".", ".", "GT"] + gt) + "\n"))
        to.writelines(x for _, x in sorted(recs, key=lambda x: x[0]))
    meta["arms"] = {"A": {**meta["arms"]["A"], "vcf": "A.vcf", "vcf_sha256": arms.sha256(os.path.join(out, "A.vcf")),
                          "also": "the sites over the limit where a haplotype loses a whole gene"}}
    with open(os.path.join(out, "exports.json"), "w") as fh:
        json.dump(meta, fh, indent=1)
    with open(os.path.join(out, "deletions.json"), "w") as fh:
        json.dump({"schema_version": arms.schema.SCHEMA_VERSION, "limit": LIMIT, "raw_sites_that_span_a_gene": dict(sites),
                   "windows": dict(table), "wrong_bases_of_A_by_what_the_raw_sites_say": {k: dict(v) for k, v in wrong.items()},
                   "sites_added": len(kept), "haplotypes_that_lose_a_gene_at_them": len({h for k in kept for h in k[3]})}, fh, indent=1)


if __name__ == "__main__":
    main()
