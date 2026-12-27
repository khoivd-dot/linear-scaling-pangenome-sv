#!/usr/bin/env python3
"""Locityper on the genes of the duplicated-regions study, with this project's own panel (docs/frontier/FRONTIER_DUPLICATED_REGIONS.md).

    region_locityper.py loci PANELS GENES.gtf.gz REGION_SCREEN.json OUT REGION...
        PANELS/REGION.fa (region_people.py input) -> OUT/loci.bed and OUT/seqs/LOCUS.fa for `locityper target`, OUT/ref.fa and
        OUT/loci.json. A locus is one gene, or genes that touch, with up to 10 kb on each side. Loci do not overlap. A locus that loses
        more than a tenth of the panel's haplotypes is joined with its neighbour, but never across unknown bases (N) of GRCh38, because
        Locityper drops a haplotype with such bases, GRCh38 included. OUT/left_out.json: genes without a locus, and why.
    region_locityper.py copies OUT HITS.paf
        OUT/copies.bed: the loci and every place of GRCh38 that looks like one of them (minimap2 -c), to fetch reads from.
    region_locityper.py calls PANELS OUT DB GENO WORK
        Locityper's chosen haplotypes (GENO/PERSON) -> WORK/regions/REGION/{region.fa,panels/locityper.vcf,geno/PERSON_locityper.vcf},
        the layout that region_genes.py reads. DB/loci/LOCUS/haplotypes.vcf.gz comes from `locityper paf-vcf`. Private.
    region_locityper.py summary OUT WORK GENO STEPS.tsv SUMMARY.json [--other GENO2]
        Totals that name nobody. --other: the same people with other settings, to count how often the choice is the same.
"""
import argparse
import functools
import glob
import gzip
import json
import os
import re
import statistics
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..")]
import region_calls as rc  # noqa: E402
from gene_benchmark.arms import read_fasta  # noqa: E402
from heldout import read_vcf  # noqa: E402
from region_genotypes import costs  # noqa: E402

ARM, REF = "locityper", "GRCh38"
K, FLANK, NEAR = 31, 10_000, 1_000      # genes less than NEAR apart are one locus
KEEP, LONGEST = 0.9, 300_000             # a locus with fewer of the haplotypes is joined with the next one, up to this length
UNKNOWN = "GRCh38 has unknown bases in it"
COPY_LEAST, COPY_ALIKE = 1_000, 0.9     # an alignment that counts as a copy
HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"


def panel(path):
    """(chromosome, start, GRCh38's window, {SAMPLE.HAP: sequence})."""
    seqs = read_fasta(path)
    name = next(iter(seqs))
    ref, _, place = name.split("#")
    if ref != REF:
        raise SystemExit(f"FATAL: the first record of {path} is not {REF}")
    chrom, span = place.split(":")
    haps = {".".join(n.split("#")[:2]): s for n, s in seqs.items() if n != name}
    if len(haps) != len(seqs) - 1:
        raise SystemExit(f"FATAL: {path} has a haplotype twice")
    return chrom, int(span.split("-")[0]), seqs[name], haps


def zones(genes, size, unknown=()):
    """[(names, left zone, right zone)] of a window; a zone is (first base, last base, wished cut). Two loci meet in the middle of their gap.
    A zone ends at a stretch of unknown bases."""
    groups = []
    for name, (a, b) in sorted(genes.items(), key=lambda x: x[1]):
        if groups and a - groups[-1][2] < NEAR:
            groups[-1][0].append(name)
            groups[-1][2] = max(b, groups[-1][2])
        else:
            groups.append([[name], a, b])
    out = []
    for i, (names, a, b) in enumerate(groups):
        lo = (groups[i - 1][2] + a + 1) // 2 if i else max(0, a - 3 * FLANK)
        hi = (b + groups[i + 1][1]) // 2 if i + 1 < len(groups) else min(size, b + 3 * FLANK)
        lo, hi = max([lo, *(e for _, e in unknown if e <= a)]), min([hi, *(s for s, _ in unknown if s >= b)])
        out.append((names, (lo, a, max(lo, a - FLANK)), (b, hi, min(hi, b + FLANK))))
    return out


def cut(R, haps, spots):
    """[(names, start, end, {haplotype: sequence}, why others are left out)] for the zones. Both ends are words that GRCh38 and the
    haplotype have exactly once. Of all words in a zone it takes one that most haplotypes have, and then the one closest to the wished cut.
    Between similar genes such words can be rare. A locus that loses too many haplotypes there is joined with the nearer neighbour.
    If a joined locus keeps no haplotype at all, its parts are taken as they were before."""
    words = defaultdict(list)
    for _, left, right in spots:
        for a, b, _ in (left, right):
            for p in range(a, b - K + 1):
                words[R[p:p + K]].append(p)
    def once(seq):  # noqa: E306
        seen = {}
        for i in range(len(seq) - K + 1):
            w = seq[i:i + K]
            if w in words:
                seen[w] = -1 if w in seen else i
        return {w: i for w, i in seen.items() if i >= 0}
    own = once(R)
    at = {n: once(s) for n, s in haps.items()}

    def one(names, left, right):
        ends, have = [], at
        for (a, b, wish), side in ((left, 0), (right, K)):
            fit = [(-sum(R[p:p + K] in x for x in have.values()), abs(p + side - wish), p) for p in range(a, b - K + 1) if R[p:p + K] in own]
            if not fit:
                return names, left[2], right[2], {}, {"no word beside it is unique": len(haps)}
            ends.append(min(fit)[2])
            have = {n: x for n, x in have.items() if R[ends[-1]:ends[-1] + K] in x}   # the other end is chosen for those that have this one
        s, e = ends[0], ends[1] + K
        if "N" in R[s:e]:
            return names, s, e, {}, {UNKNOWN: len(haps)}
        got, lost = {}, Counter()
        for n, seq in haps.items():
            p, q = (at[n].get(R[x:x + K]) for x in ends)
            if p is None or q is None:
                lost["an end is missing or there twice"] += 1
            elif not (e - s) / 2 <= q + K - p <= 2 * (e - s):
                lost["under half or over twice as long as GRCh38"] += 1
            elif "N" in seq[p:q + K]:
                lost["unknown bases"] += 1
            else:
                got[n] = seq[p:q + K]
        return names, s, e, got, dict(lost)

    spots, out = list(spots), [one(*x) for x in spots]
    alone = out[:]
    while True:
        # (haplotypes, gap, index of the left one) of every pair that would help a poor locus
        pairs = [(len(out[i][3]), spots[j + 1][1][1] - spots[j][2][0], j) for i in range(len(out)) if len(out[i][3]) < KEEP * len(haps)
                 for j in (i - 1, i) if 0 <= j < len(out) - 1 and spots[j + 1][2][2] - spots[j][1][2] <= LONGEST
                 and "N" not in R[spots[j][2][0]:spots[j + 1][1][1]]]
        if not pairs:
            return [y for x in out for y in ([x] if x[3] else [a for a in alone if set(a[0]) <= set(x[0])])]
        j = min(pairs)[2]
        spots[j:j + 2] = [(spots[j][0] + spots[j + 1][0], spots[j][1], spots[j + 1][2])]
        out[j:j + 2] = [one(*spots[j])]


def loci(panels, gtf, screen, out, regions):
    from region_screen import read_genes
    os.makedirs(os.path.join(out, "seqs"), exist_ok=True)
    with open(screen) as fh:
        wanted = {r["region"]: {g for g, _ in r["genes"]} for r in json.load(fh)["regions"]}
    everything, table, without = read_genes(gtf), {}, {}
    with open(os.path.join(out, "loci.bed"), "w") as bed, open(os.path.join(out, "ref.fa"), "w") as ref:
        for region in regions:
            chrom, start, R, haps = panel(os.path.join(panels, region.replace(":", "_") + ".fa"))
            unknown = [m.span() for m in re.finditer("N+", R)]
            genes = {g: (s - start, e - start) for c, s, e, g in everything if c == chrom and g in wanted[region] and start <= s and e <= start + len(R)}
            why = {g: "reaches beyond the window" for g in sorted(wanted[region] - set(genes))}   # region_genes.py leaves them out too
            for names, s, e, got, lost in cut(R, haps, zones(genes, len(R), unknown)):
                if not got:   # with GRCh38 alone Locityper would always answer "no change"
                    why.update({g: UNKNOWN if UNKNOWN in lost else "no panel haplotype could be cut out" for g in names})
                    continue
                name = "-".join(names) if len(names) < 6 else f"{names[0]}-to-{names[-1]}"   # it becomes a folder's name
                if name in table:
                    raise SystemExit(f"FATAL: two loci are called {name}")
                with open(os.path.join(out, "seqs", name + ".fa"), "w") as fh:
                    fh.write(f">{REF}\n{R[s:e]}\n" + "".join(f">{n}\n{x}\n" for n, x in got.items()))
                bed.write(f"{chrom}\t{start + s}\t{start + e}\t{name}\tseqs/{name}.fa\n")
                ref.write(f">{name}\n{R[s:e]}\n")
                sizes = [len(x) for x in got.values()]
                table[name] = {"region": region, "genes": names, "bases": e - s, "haplotypes": len(got), "of": len(haps), "left_out": lost,
                               "shortest": min(sizes), "longest": max(sizes),
                               "beside_the_genes": [min(genes[g][0] for g in names) - s, e - max(genes[g][1] for g in names)]}
            if why:
                without[region] = why
    with open(os.path.join(out, "loci.json"), "w") as fh:
        json.dump(table, fh, indent=1)
    with open(os.path.join(out, "left_out.json"), "w") as fh:
        json.dump(without, fh, indent=1)


def copies(out, paf):
    places = defaultdict(list)
    with open(os.path.join(out, "loci.bed")) as fh:
        for c, s, e, *_ in map(str.split, fh):
            places[c].append((int(s), int(e)))
    with open(paf) as fh:
        for f in (line.split("\t") for line in fh):
            if int(f[10]) >= COPY_LEAST and int(f[9]) >= COPY_ALIKE * int(f[10]):
                places[f[5]].append((int(f[7]), int(f[8])))
    with open(os.path.join(out, "copies.bed"), "w") as fh:
        for c in sorted(places):
            at = None
            for s, e in sorted(places[c]):
                if at and s <= at[1]:
                    at[1] = max(at[1], e)
                    continue
                if at:
                    fh.write(f"{c}\t{at[0]}\t{at[1]}\n")
                at = [s, e]
            fh.write(f"{c}\t{at[0]}\t{at[1]}\n")


def result(geno, person, locus):
    """Locityper's answer, or {} where it failed (region_locityper.sh lets that pass only with SOME=1)."""
    path = os.path.join(geno, person, "loci", locus, "res.json.gz")
    if not os.path.exists(path):
        return {}
    with gzip.open(path, "rt") as fh:
        return json.load(fh)


def answered(x):
    """The two haplotypes that Locityper chose, or None."""
    pair = x.get("genotype", "").split(",")
    return sorted(pair) if len(pair) == 2 else None


def calls(panels, out, db, geno, work):
    with open(os.path.join(out, "loci.json")) as fh:
        table = json.load(fh)
    people = sorted(os.listdir(geno))
    for region in sorted({x["region"] for x in table.values()}):
        name = region.replace(":", "_")
        here = os.path.join(work, "regions", name)
        for x in ("panels", "geno"):
            os.makedirs(os.path.join(here, x), exist_ok=True)
        fa = os.path.join(panels, name + ".fa")
        haps = panel(fa)[3]
        donors = sorted({h.rsplit(".", 1)[0] for h in haps})
        if set(donors) & set(people):
            raise SystemExit("FATAL: a person is in the panel")
        if not os.path.exists(os.path.join(here, "region.fa")):
            os.symlink(os.path.abspath(fa), os.path.join(here, "region.fa"))
        rows, said, end = [], defaultdict(list), 0
        with open(os.path.join(out, "loci.bed")) as fh:
            order = [f[3] for f in sorted(map(str.split, fh), key=lambda f: int(f[1])) if table[f[3]]["region"] == region]
        for locus in order:
            chosen = {p: result(geno, p, locus) for p in people}
            for chrom, pos, ref, alts, gts in read_vcf(os.path.join(db, "loci", locus, "haplotypes.vcf.gz")):
                if pos < end:
                    raise SystemExit(f"FATAL: records of {locus} overlap")
                end = pos + len(ref)
                allele = {f"{s}.{i}": k for s, g in gts.items() for i, k in enumerate(g, 1)} | {REF: 0}
                row = f"{chrom}\t{pos + 1}\t.\t{ref}\t{','.join(alts)}\t.\t.\t.\t"
                show = lambda k: "." if k is None else str(k)  # noqa: E731
                rows.append(row + "GT\t" + "\t".join("|".join(show(allele.get(f"{d}.{h}")) for h in "12") for d in donors) + "\n")
                for p, x in chosen.items():
                    pair = answered(x) or [None, None]
                    said[p].append(row + "GT:GQ\t" + "/".join(show(allele.get(h)) for h in pair) + f":{x.get('quality') or 0:.1f}\n")
        with open(os.path.join(here, "panels", ARM + ".vcf"), "w") as fh:
            fh.write(HEAD + "\t".join(donors) + "\n" + "".join(rows))
        for p in people:
            with open(os.path.join(here, "geno", f"{p}_{ARM}.vcf"), "w") as fh:
                fh.write(HEAD + p + "\n" + "".join(said[p]))


def spread(v):
    return {"lowest": min(v), "median": statistics.median(v), "highest": max(v)} if v else None


@functools.lru_cache(2)
def window(here):
    return panel(os.path.join(here, "region.fa"))[1:3]


def spelled(vcf):
    """(region, counts) for one person's changes in one region."""
    here, n = os.path.dirname(os.path.dirname(vcf)), Counter()
    start, R = window(here)
    for edits in rc.chosen(vcf, start, n):
        rc.spell(R, edits, n)
    return os.path.basename(here), n


def summary(out, work, geno, steps, path, other=None):
    with open(os.path.join(out, "loci.json")) as fh:
        table = json.load(fh)
    with open(os.path.join(out, "left_out.json")) as fh:
        without = json.load(fh)
    people = sorted(os.listdir(geno))
    for locus, x in table.items():
        got = [result(geno, p, locus) for p in people]
        x["people"], x["failed"] = len(got), got.count({})
        x["answered"] = sum(answered(g) is not None for g in got)
        x["read_pairs"] = spread([g["total_reads"] for g in got if g.get("total_reads") is not None])
        x["quality"] = spread([g["quality"] for g in got if g.get("quality") is not None])
        x["warnings"] = dict(Counter(str(w).split("(")[0] for g in got for w in g.get("warnings", ())))
        if other:
            both = [(result(other, p, locus), result(geno, p, locus)) for p in sorted(os.listdir(other))]
            x["other_settings"] = {"people": len(both), "same_choice": sum(answered(a) == answered(b) for a, b in both),
                                   "read_pairs": spread([a["total_reads"] for a, _ in both if a.get("total_reads") is not None])}
    route = defaultdict(Counter)
    with ProcessPoolExecutor() as pool:   # a stop in one of them stops the program, which multiprocessing.Pool would wait for
        for name, n in pool.map(spelled, sorted(glob.glob(os.path.join(work, "regions", "*", "geno", "*.vcf"))), chunksize=5):
            route[name].update(n)
    with open(os.path.join(out, "copies.bed")) as fh:
        places = [int(e) - int(s) for _, s, e in map(str.split, fh)]
    with open(path, "w") as fh:
        json.dump({"schema_version": "1", "people": len(people), "loci": table, "genes_without_a_locus": without,
                   "fetched_from": {"places": len(places), "bases": sum(places)}, "changes_on_grch38": route, "cost": costs(steps)}, fh, indent=1)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for cmd, words in (("loci", "panels gtf screen out"), ("copies", "out paf"), ("calls", "panels out db geno work"), ("summary", "out work geno steps path")):
        p = sub.add_parser(cmd)
        for x in words.split():
            p.add_argument(x)
        if cmd == "loci":
            p.add_argument("regions", nargs="+")
        if cmd == "summary":
            p.add_argument("--other")
    a = vars(ap.parse_args(argv))
    {"loci": loci, "copies": copies, "calls": calls, "summary": summary}[a.pop("cmd")](**a)


if __name__ == "__main__":
    main()
