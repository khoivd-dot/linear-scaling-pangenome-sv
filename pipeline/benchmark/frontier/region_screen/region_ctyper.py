#!/usr/bin/env python3
"""ctyper's answers at the genes of the duplicated-regions study as changes on GRCh38 (docs/frontier/FRONTIER_DUPLICATED_REGIONS.md).

    region_ctyper.py prepare ALLELES.tsv.gz PANELS GENES.gtf.gz REGION_SCREEN.json OUT REGION...
        ALLELES.tsv.gz is the allele table published with ctyper's database (Zenodo 16340156, CC BY 4.0). Its last column aligns every allele to
        GRCh38 and holds the bases of every difference. PANELS/REGION.fa starts with GRCh38's window. -> OUT/REGION.json, OUT/left_out.json
        (genes that the database does not cover, and why) and OUT/samples.txt (whose genomes the database holds).
    region_ctyper.py unseen OUT PEOPLE.tsv
        The names of PEOPLE.tsv (column sample) that the database does not hold.
    region_ctyper.py calls PANELS OUT ANSWERS WORK
        ANSWERS/PERSON.out, as ctyper writes them -> WORK/regions/REGION/{region.fa,panels/ctyper.vcf,geno/PERSON_ctyper.vcf}, the layout that
        region_genes.py reads. Private.
    region_ctyper.py summary OUT ANSWERS WORK STEPS.tsv SUMMARY.json
        Totals that name nobody.

ctyper names one allele of its database for each copy of a gene that a person has. An allele stands where it aligns to GRCh38.
Two alleles at a place are the person's two sequences there. One allele: its changes count, and what it does not have stays open, because the
other copy may be gone or stand elsewhere. More than two: they are all given, and which copy is meant stays open. None: no answer.
Several gene groups of ctyper can cover one place. There the group with the longest GRCh38 allele answers.
GQ is ctyper's own score of the poorer allele, the percentage of its words that agree with the reads. It is not a Phred value.
"""
import argparse
import csv
import glob
import gzip
import json
import os
import re
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..")]
import region_calls as rc  # noqa: E402
from region_genotypes import costs  # noqa: E402
from region_locityper import HEAD, panel, spelled, spread  # noqa: E402

ARM = "ctyper"
SOLID = 30         # an alignment counts from its first to its last run of more equal bases than this, as in ctyper's own GenotypetoVCF.py
COVERED = 0.5      # a gene of which the database covers less is left out
NAME = re.compile(r"(.+?_group[^_]+)_(.+)_\d+")   # GROUP_SAMPLE_h1_NUMBER, or GROUP_chr1_NUMBER for GRCh38
SWAP = str.maketrans("ACGT", "TGCA")


def edits(span, cigar, start, R):
    """(first base, last base, [(start, end, bases)]) on the window R, from an alignment such as 5M1Xac2Itggg3Dcat90M. An insertion has the
    bases on both sides before its own, except at the ends. None if too little is aligned. A few alleles, nearly all of them GRCh38's own,
    have their plain sequence there. It counts if it is GRCh38's at that place."""
    a, b = map(int, span[:-1].split("-"))
    back = span[-1] == "-"
    if cigar.isalpha():
        seq, lo, hi = cigar.upper(), max(a - 1 - start, 0), min(b - start, len(R))
        seq = seq[::-1].translate(SWAP) if back else seq
        return (a - 1 - start, b - start, []) if len(seq) == b - a + 1 and seq[lo + start - a + 1:hi + start - a + 1] == R[lo:hi] else None
    ops = [(int(n), op, s.upper()) for n, op, s in re.findall(r"(\d+)([MIDX=])([A-Za-z]*)", cigar)]
    if sum(n for n, op, _ in ops if op != "I") != b - a + 1:
        raise SystemExit("FATAL: an alignment is not as long as its place on GRCh38")
    solid = [i for i, (n, op, _) in enumerate(ops) if op in "M=" and n > SOLID]
    if not solid:
        return None
    p, out, new, first, last = b - start if back else a - 1 - start, [], None, None, None
    for i, (n, op, s) in enumerate(ops):
        q = p if op == "I" else p - n if back else p + n
        lo, hi = min(p, q), max(p, q)
        if op in "DX" and 0 <= lo and hi <= len(R):
            gone = s[:n][::-1].translate(SWAP) if back else s[:n]
            if gone != R[lo:hi]:
                raise SystemExit("FATAL: an allele's alignment disagrees with GRCh38")
        if op in "M=":
            if i == solid[0]:
                first, new = p, None
            if new and first is not None and i <= solid[-1]:
                x, y, bases = new
                out.append((min(x, y), max(x, y), bases[::-1].translate(SWAP) if back else bases))
            new = None
            if i == solid[-1]:
                last = q
        else:
            x, _, bases = new or (p, p, "")
            new = (x, q, bases + (s[len(s) - n:] if op in "IX" else ""))
        p = q
    return min(first, last), max(first, last), sorted(out)


def tiles(own):
    """[(start, end, group)] of a window from GRCh38's alleles [(start, end, group)]; where groups overlap, the longest allele answers."""
    out = []
    for s, e, group in sorted(own, key=lambda x: (x[0] - x[1], x)):
        at = s
        for a, b, _ in sorted(x for x in out if x[0] < e and s < x[1]):
            if at < a:
                out.append((at, a, group))
            at = max(at, b)
        if at < e:
            out.append((at, e, group))
    return sorted(out)


def prepare(table, panels, gtf, screen, out, regions):
    from region_screen import read_genes
    os.makedirs(out, exist_ok=True)
    with open(screen) as fh:
        wanted = {r["region"]: {g for g, _ in r["genes"]} for r in json.load(fh)["regions"]}
    places, near, samples, unread = {r: panel(os.path.join(panels, r.replace(":", "_") + ".fa"))[:3] for r in regions}, defaultdict(dict), set(), 0
    with gzip.open(table, "rt") as fh:
        for f in (line.rstrip("\n").split("\t") for line in fh):
            group, who = NAME.fullmatch(f[0]).groups()
            samples.add(re.sub(r"_h\d+$", "", who))
            at = f[-1].split(":")
            if f[6] == "Decoy" or len(at) != 4:   # a decoy is no gene; without a place on GRCh38 there are three fields
                continue
            a, b = map(int, at[2][:-1].split("-"))
            for r, (chrom, start, R) in places.items():
                if at[1] == chrom and a - 1 < start + len(R) and start < b:
                    x = edits(at[2], at[3], start, R)
                    unread += x is None
                    if x:
                        near[r][f[0]] = (group, bool(re.fullmatch(r"chr[0-9XY]+", who)), *x)
    print(f"{sum(map(len, near.values()))} alleles, and {unread} without a usable alignment")
    everything, without = read_genes(gtf), {}
    for r, (chrom, start, R) in places.items():
        size = len(R)
        got = tiles([(max(0, s), min(size, e), g) for g, ref, s, e, _ in near[r].values() if ref])
        use = {g for *_, g in got}
        why, inside = {}, Counter()
        for c, s, e, g in everything:
            if c == chrom and g in wanted[r] and start <= s and e <= start + size:
                have = sum(max(0, min(b, e - start) - max(a, s - start)) for a, b, _ in got)
                if have < COVERED * (e - s):
                    why[g] = f"ctyper's database covers {100 * have / (e - s):.0f}% of it"
                else:
                    inside.update(genes=1, bases=e - s, bases_in_the_database=have)
        if why:
            without[r] = why
        with open(os.path.join(out, r.replace(":", "_") + ".json"), "w") as fh:
            json.dump({"region": r, "tiles": got, "genes": inside, "alleles": {n: (g, s, e, x) for n, (g, _, s, e, x) in near[r].items() if g in use}}, fh)
    with open(os.path.join(out, "left_out.json"), "w") as fh:
        json.dump(without, fh, indent=1)
    with open(os.path.join(out, "samples.txt"), "w") as fh:
        fh.write("\n".join(sorted(samples)) + "\n")


def held(out):
    with open(os.path.join(out, "samples.txt")) as fh:
        return set(fh.read().split())


def unseen(out, people):
    with open(people) as fh:
        print("\n".join(x["sample"] for x in csv.DictReader(fh, delimiter="\t") if x["sample"] not in held(out)))


def read_answer(path):
    """({allele: copies}, {allele: score}) from ctyper's own output."""
    count, score = Counter(), {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("result: "):
                count.update(x for x in line[8:].strip().split(",") if x)
            elif line.startswith("score: "):
                score.update((n, float(x)) for n, x in (y.rsplit(":", 1) for y in line[7:].strip().split(",") if y))
    return count, score


def within(x, s, e):
    """An allele's changes that lie wholly inside a stretch."""
    return [tuple(y) for y in x[3] if s < y[0] and y[1] < e]


def answer(d, count):
    """[(start, end, alleles there)] over the window: the pieces between which the number of alleles does not change."""
    out = []
    for s, e, group in d["tiles"]:
        here = [(n, d["alleles"][n]) for n, k in sorted(count.items()) if n in d["alleles"] and d["alleles"][n][0] == group for _ in range(k)]
        ends = sorted({s, e} | {p for _, x in here for p in x[1:3] if s < p < e})
        out += [(a, b, [n for n, x in here if x[1] <= a and b <= x[2]]) for a, b in zip(ends, ends[1:])]
    return out


def genotypes(chrom, start, R, d, count, score):
    """VCF lines of one person: for every piece one that says how far it is answered, then the changes. GT holds the person's two sequences
    where two alleles stand there, and "1/." for a change of a single one. PGT holds more than two, whose copy is open, always in the same order."""
    lines, at = [], 0
    say = lambda s, e, ref, alt, *x: lines.append(  # noqa: E731
        f"{chrom}\t{start + s + 1}\t.\t{ref}\t{alt}\t.\t.\t.\t{':'.join(('GT', 'GQ', 'PGT', 'PGQ')[:len(x)])}\t{':'.join(x)}\n")
    for s, e, names in [*answer(d, count), (len(R), len(R), [])]:
        if at < s:
            say(at, s, R[at:s], ".", "./.", "0")   # not in the database
        at = e
        if s == e:
            break
        gq = f"{min((score[n] for n in names), default=0):g}"
        haps = [set(within(d["alleles"][n], s, e)) for n in names]
        for x in [None, *sorted(set().union(*haps))]:
            p, ref, alt = rc.record(R, *x) if x else (s, R[s:e], ".")
            g = [str(int(x in h)) for h in haps]
            say(p, p + len(ref), ref, alt, *(("./.", "0", "/".join(g), gq) if len(g) > 2 else ("|".join(g), gq) if len(g) == 2 else
                                             ("1/.", gq) if x else ("./.", gq)))
    return lines


def known(chrom, start, R, d):
    """The database's own alleles as a panel of unnamed sequences that do not overlap: only what they hold counts."""
    rows, depth = defaultdict(set), 0
    for s, e, group in d["tiles"]:
        ends, had = [], set()
        for x in sorted((x for x in d["alleles"].values() if x[0] == group and x[1] < e and s < x[2]), key=lambda x: x[1:3]):
            mine = within(x, max(s, x[1]), min(e, x[2]))
            if not mine or (key := tuple(mine)) in had:
                continue
            had.add(key)
            k = next((k for k, end in enumerate(ends) if end <= x[1]), len(ends))
            ends[k:k + 1] = [x[2]]
            for y in mine:
                rows[y].add(k)
        depth = max(depth, len(ends))
    n = (depth + 1) // 2 or 1
    head = HEAD.replace("FORMAT\t", "FORMAT\t" + "\t".join(f"D{i + 1}" for i in range(n))) + "\n"
    lines = []
    for y, on in sorted(rows.items()):
        p, ref, alt = rc.record(R, *y)
        lines.append(f"{chrom}\t{start + p + 1}\t.\t{ref}\t{alt}\t.\t.\t.\tGT\t" + "\t".join(f"{int(2 * i in on)}|{int(2 * i + 1 in on)}" for i in range(n)) + "\n")
    return head + "".join(lines)


def load(out):
    for path in sorted(glob.glob(os.path.join(out, "chr*.json"))):
        with open(path) as fh:
            yield os.path.basename(path)[:-5], json.load(fh)


def calls(panels, out, answers, work):
    said = {os.path.basename(p)[:-4]: read_answer(p) for p in sorted(glob.glob(os.path.join(answers, "*.out")))}
    if set(said) & held(out):
        raise SystemExit("FATAL: ctyper's database holds a person")
    for name, d in load(out):
        fa = os.path.join(panels, name + ".fa")
        chrom, start, R, _ = panel(fa)
        here = os.path.join(work, "regions", name)
        for x in ("panels", "geno"):
            os.makedirs(os.path.join(here, x), exist_ok=True)
        if not os.path.exists(os.path.join(here, "region.fa")):
            os.symlink(os.path.abspath(fa), os.path.join(here, "region.fa"))
        with open(os.path.join(here, "panels", ARM + ".vcf"), "w") as fh:
            fh.write(known(chrom, start, R, d))
        for person, (count, score) in said.items():
            with open(os.path.join(here, "geno", f"{person}_{ARM}.vcf"), "w") as fh:
                fh.write(HEAD + person + "\n" + "".join(genotypes(chrom, start, R, d, count, score)))


def summary(out, answers, work, steps, path):
    said = [read_answer(p) for p in sorted(glob.glob(os.path.join(answers, "*.out")))]
    table, route = {}, defaultdict(Counter)
    with ProcessPoolExecutor() as pool:   # a stop in one of them stops the program
        for name, n in pool.map(spelled, sorted(glob.glob(os.path.join(work, "regions", "*", "geno", "*.vcf"))), chunksize=5):
            route[name].update(n)
    for name, d in load(out):
        _, _, R, _ = panel(os.path.join(work, "regions", name, "region.fa"))
        copies, scores, n = Counter(), [], route[name]
        for count, score in said:
            for s, e, names in answer(d, count):
                copies[min(len(names), 3)] += e - s
                scores += [score[x] for x in names]
        covered = sum(e - s for s, e, _ in d["tiles"])
        table[name] = {"bases": len(R), "bases_in_the_database": covered, "covered_genes": d["genes"], "gene_groups": len({g for *_, g in d["tiles"]}),
                       "share_of_them_with_alleles": {k: round(copies[i] / covered / len(said), 3) if covered else None
                                                      for i, k in enumerate(("none", "one", "two", "three or more"))},
                       "score": spread(scores), "edits_of_two_alleles": n["edits"], "edits_in_own_spelling": n["edits_in_own_spelling"]}
    with open(os.path.join(out, "left_out.json")) as fh:
        without = json.load(fh)
    with open(path, "w") as fh:
        json.dump({"schema_version": "1", "people": len(said), "regions": table, "genes_without_a_locus": without, "cost": costs(steps)}, fh, indent=1)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for cmd, words in (("prepare", "table panels gtf screen out"), ("unseen", "out people"), ("calls", "panels out answers work"),
                       ("summary", "out answers work steps path")):
        p = sub.add_parser(cmd)
        for x in words.split():
            p.add_argument(x)
        if cmd == "prepare":
            p.add_argument("regions", nargs="+")
    a = vars(ap.parse_args(argv))
    {"prepare": prepare, "unseen": unseen, "calls": calls, "summary": summary}[a.pop("cmd")](**a)


if __name__ == "__main__":
    main()
