#!/usr/bin/env python3
"""Genes with near-identical copies: how well assembled copies can be named by the sequence beside them.

    gene_pairs.py count --donors ids.txt --out private/ [--threads 4] [--genes GENE ...]  (minimap2 and samtools)
    gene_pairs.py total --twelve ids.txt private/
    gene_pairs.py targets --out DIR GENE ...                              (where reads of all chosen genes are sought)

The rules are in docs/frontier/FRONTIER_GENE_PAIRS.md and were written before any assembly was counted. `count` and
`total` use assemblies only, no reads. `count` writes one row per haplotype, which belongs outside the repository.
`total` prints totals. `targets` serves the reading of smn_long_reads.py for several genes at once.
Positions are GRCh38, 0-based half-open.
"""
import argparse
import gzip
import io
import json
import re
import statistics
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gene_benchmark import anchors, smn_long_reads as smn, variant_count as v  # noqa: E402
from gene_benchmark.eligibility import outside_repo  # noqa: E402

# The part of a disease gene that has copies, first, and every other place of GRCh38 that holds at least 80% of it at
# 90% identity or more. "-" lies against the first one.
LOCI = {
    "SMN": ("chr5", {"SMN1": (70925029, 70953942, "+"), "SMN2": (70049611, 70078522, "+")}),
    "CYP2D6": ("chr22", {"CYP2D6": (42126498, 42130865, "+"), "CYP2D7": (42140202, 42144538, "+"),
                         "CYP2D8P": (42149884, 42153543, "+")}),
    "CYP21A2": ("chr6", {"CYP21A2": (32038326, 32041644, "+"), "CYP21A1P": (32005592, 32008909, "+")}),
    "TNXB": ("chr6", {"TNXB": (32041152, 32046127, "+"), "TNXA": (32008417, 32013273, "+")}),
    "PMS2": ("chr7", {"PMS2": (5970924, 5989045, "+"), "PMS2CL": (6735644, 6753867, "-")}),
    "STRC": ("chr15", {"STRC": (43599562, 43618800, "+"), "STRCP1": (43699378, 43718262, "+")}),
    "OTOA": ("chr16", {"OTOA": (21729103, 21761935, "+"), "OTOAP1": (22545230, 22578077, "+")}),
    "IKBKG": ("chrX", {"IKBKG": (154555882, 154565046, "+"), "IKBKGP1": (154639390, 154648555, "-")}),
    "GBA1": ("chr1", {"GBA1": (155234451, 155242219, "+"), "GBAP1": (155213824, 155220073, "+")}),
    "HBA2": ("chr16", {"HBA2": (172875, 173614, "+"), "HBA1": (176679, 177425, "+")}),
    "NCF1": ("chr7", {"NCF1": (74774010, 74789315, "+"), "NCF1B": (73220624, 73235945, "+"),
                      "NCF1C": (75156638, 75171964, "-")}),
}
NEAR, FAR = 10000, 50000            # the sequence on each side that names a copy, and the end of the one that checks it
MARGIN = 10                         # as for SMN: how much better the best gene has to fit
SHIFT = 2000                        # an alignment of a side counts if it lies this close to its place beside the gene
COVERED, IDENTITY = 0.8, 0.9        # what counts as a copy
TRACT = 3                           # distinguishing places in a row with the other gene's base: a converted stretch
# the rule: least complete haplotypes, least copies with a name and with the same one twice; of the twelve people,
# least number with a change in complete haplotypes, and least changes
COMPLETE, NAMED, PEOPLE, CHANGES = 0.5, 0.95, 8, 60
FASTA = {"fasta": (anchors.ASSEMBLY, r"_@_hprc_r2_v1\.0\.1\.fa\.gz")}
MARKS = {k: anchors.FILES[k] for k in ("gaps", "flagger_hifi", "flagger_ont", "nucflag")}


def sides(before, after):
    """{side: sequence}, each read away from the gene. before and after: up to FAR bases beside it."""
    out = {}
    for name, seq in (("left", v.revcomp(before)), ("right", after)):
        out[name], out[name + "_far"] = seq[:NEAR], seq[NEAR:FAR]
    return out


def score(paf):
    """Matches minus differences of the alignments in place. paf: minimap2 lines of one side of a copy with --eqx."""
    total = 0
    for line in paf:
        f = line.rstrip("\n").split("\t")
        if f[4] == "+" and abs(int(f[2]) - int(f[7])) <= SHIFT:
            steps = re.findall(r"(\d+)([=XID])", next(x for x in f if x.startswith("cg:Z:")))
            total += sum({"=": int(n), "X": -int(n)}.get(op, -1) for n, op in steps)
    return total


def winner(scores, margin=MARGIN):
    """The gene whose side fits at least margin better than any other's, or None. scores: {gene: score()}."""
    best, other = sorted(scores, key=scores.get)[::-1][:2]
    return best if scores[best] >= scores[other] + margin else None


def naming_side(differ):
    """The one side that names every copy of a locus: where GRCh38's copies differ more. differ: {side: [how much
    each other gene differs from the disease gene there]}. For SMN this is the side past the 3' end, as before."""
    return max(("right", "left"), key=lambda side: min(differ[side]))


def tract(sites, copy):
    """Longest row of distinguishing places at which the copy has the other gene's base. Both: differences() to one
    gene, sites of the other gene's sequence and copy of the copy's."""
    here, best, row = set(copy), 0, 0
    for s in sites:
        row = row + 1 if s in here else 0
        best = max(best, row)
    return best


def copies_of(hits):
    """[(contig, start, end, strand)] from minimap2 lines of all GRCh38 copies of a gene against an assembly. Of hits
    that overlap the one with the most matching bases stays."""
    out = []
    for f in sorted((x.split("\t") for x in hits), key=lambda f: (f[5], int(f[7]))):
        size, a, b, s, e, same = (int(f[i]) for i in (1, 2, 3, 7, 8, 9))
        if b - a < COVERED * size or float(next(x for x in f if x.startswith("de:f:"))[5:]) > 1 - IDENTITY:
            continue
        if out and out[-1][0] == f[5] and s < out[-1][2]:
            if same > out[-1][4]:
                out[-1] = (f[5], s, e, f[4], same)
        else:
            out.append((f[5], s, e, f[4], same))
    return [x[:4] for x in out]


def complete(copies, sizes, marks, span):
    """Why a haplotype can't say how many copies it has, or "complete". A copy that is not there counts as missing
    only if the contig goes on for the length of the whole locus, and FAR more, on both sides of the others."""
    if not copies:
        return "no_copy_found"
    if len({c[0] for c in copies}) > 1:
        return "several_contigs"
    contig, lo, hi = copies[0][0], min(c[1] for c in copies), max(c[2] for c in copies)
    if lo < span + FAR or sizes[contig] - hi < span + FAR:
        return "contig_ends"
    for role, rows in marks.items():
        for s, e, what in rows.get(contig, []):
            if any(s < c[2] + NEAR and e > c[1] - NEAR for c in copies) and (
                    role != "nucflag" or re.match("MISJOIN|COLLAPSE", what)):
                return "flagged"
    return "complete"


def run(*cmd):
    return subprocess.run([str(c) for c in cmd], capture_output=True, text=True, check=True).stdout


def write_fasta(path, seqs):
    path.write_text("".join(f">{n}\n{s}\n" for n, s in seqs.items() if s))
    return path


def reference(locus):
    """{gene: (its copied part, sides())} of GRCh38, all in the direction of the disease gene."""
    contig, genes = LOCI[locus]
    out = {}
    for g, (s, e, strand) in genes.items():
        seq = v.fetch(v.GRCH38, contig, s - FAR, e + FAR)
        seq = seq if strand == "+" else v.revcomp(seq)
        out[g] = seq[FAR:-FAR], sides(seq[:FAR], seq[-FAR:])
    return out


def side_scores(ref, mine, tmp):
    """{side: {gene: score()}} for the sides of one copy."""
    out = {}
    for k, seq in mine.items():
        write_fasta(tmp / "q.fa", {k: seq})
        out[k] = {g: score(run("minimap2", "-cx", "asm20", "--eqx", "-N", 5, "-p", 0.3,
                               write_fasta(tmp / "t.fa", {g: there[k]}), tmp / "q.fa").splitlines())
                  for g, (_, there) in ref.items()}
    return out


def grch38(ref):
    """What GRCh38 alone says about how its copies differ, and the side that names them."""
    first, *others = ref
    with tempfile.TemporaryDirectory() as tmp:
        fit = side_scores(ref, ref[first][1], Path(tmp))
    out = {"length": len(ref[first][0]), "against": {}}
    for g in others:
        at = [d[0] for d in v.differences(ref[first][0], ref[g][0])[0]]
        ends = [0, *at, len(ref[first][0])]
        out["against"][g] = {"distinguishing_places": len(at),
                             "longest_stretch_without_one": max(b - a for a, b in zip(ends, ends[1:])),
                             **{f"{k}_10_kb_differs_by": NEAR - fit[k][g] for k in ("left", "right")}}
    out["named_by"] = naming_side({k: [o[f"{k}_10_kb_differs_by"] for o in out["against"].values()]
                                   for k in ("left", "right")})
    return out


def describe(ref, side, sites, repeats, region, strand, tmp):
    """One copy: its name by the naming side, what the rest says, and its changes that can be checked.

    far: the name by the next 40 kb of that side. other: the name by the 10 kb on the other side.
    """
    region = region if strand == "+" else v.revcomp(region)
    body = region[FAR:-FAR]
    said = {k: winner(s) for k, s in side_scores(ref, sides(region[:FAR], region[-FAR:]), tmp).items()}
    gene = said[side]
    out = {"gene": gene, "far": said[side + "_far"], "other": said["left" if side == "right" else "right"]}
    if gene:
        own, unread = v.differences(ref[gene][0], body)
        out["tract"] = max(tract(sites[gene, g], own) for g in ref if g != gene)
        out["changes"] = [d for d in own if max(len(d[1]), len(d[2])) < v.SMALL
                          and not any(s < d[0] + max(1, len(d[1])) and d[0] < e for s, e in repeats[gene])]
        out["all"], out["unread"] = own, unread           # what gene_pairs_reads.py needs to judge calls
    return out


def repeats_of(loci):
    """{locus: {gene: [(start, end)]}}: tandem repeats and runs of one base, counted from the start of the copied part
    in the direction of the disease gene."""
    bed = anchors.read_bed(io.TextIOWrapper(gzip.open(io.BytesIO(anchors.get(v.REPEATS)))))
    out = {}
    for x in loci:
        contig, genes = LOCI[x]
        out[x] = {}
        for g, (lo, hi, strand) in genes.items():
            near = [(max(s, lo) - lo, min(e, hi) - lo) for s, e, _ in bed[contig] if s < hi and e > lo]
            out[x][g] = near if strand == "+" else sorted((hi - lo - e, hi - lo - s) for s, e in near)
    return out


def windows(loci):
    """[(contig, start, end)] of the copies with NEAR on both sides, joined where they overlap."""
    out = []
    for contig, s, e in sorted((LOCI[x][0], s - NEAR, e + NEAR) for x in loci for s, e, _ in LOCI[x][1].values()):
        if out and out[-1][0] == contig and s <= out[-1][2]:
            out[-1] = contig, out[-1][1], max(e, out[-1][2])
        else:
            out.append((contig, s, e))
    return out


def targets(a):
    """SMN's own files, and the windows of the other genes added to find.fa. One reading of a file then finds all.
    Without SMN among the genes, find.fa holds the windows of the listed genes and nothing else."""
    smn.do_targets(a)
    with open(a.out / "find.fa", "a" if "SMN" in a.genes else "w") as f:
        for contig, s, e in windows(sorted(set(a.genes) - {"SMN"})):
            f.write(f">{contig}_{s}_{e}\n{v.fetch(v.GRCH38, contig, s, e)}\n")


def count(a):
    outside_repo(a.out, Path(__file__).resolve().parents[4])
    a.out.mkdir(parents=True, exist_ok=True)
    ref = {x: reference(x) for x in a.genes or LOCI}          # genes not listed stay closed
    side = {x: grch38(r)["named_by"] for x, r in ref.items()}
    sites = {x: {(g, h): v.differences(r[g][0], r[h][0])[0] for g in r for h in r if g != h} for x, r in ref.items()}
    repeats = repeats_of(ref)
    # every copy is looked for: where a gene occurs twice, minimap2 leaves out its less similar copies
    units = write_fasta(a.out / "units.fa", {f"{x}/{g}": body for x, r in ref.items() for g, (body, _) in r.items()})
    for donor in sorted(set(a.donors.read_text().split())):
        for hap in (1, 2):
            done = a.out / f"{donor}.{hap}.json"
            if done.exists():
                continue
            with tempfile.TemporaryDirectory(dir=a.out) as tmp:
                tmp, keys = Path(tmp), anchors.find(donor, hap, FASTA | MARKS)
                if None in keys.values():
                    done.write_text(json.dumps({"donor": donor, "missing_file": True}))
                    continue
                fasta = tmp / "hap.fa.gz"
                for end in ("", ".fai", ".gzi"):
                    run("curl", "-sSf", "--retry", 5, "-o", f"{fasta}{end}", anchors.BUCKET + keys["fasta"] + end)
                marks = {}
                for role in MARKS:
                    marks[role] = anchors.read_bed(anchors.get(anchors.BUCKET + keys[role]).decode().splitlines())
                sizes = {f[0]: int(f[1]) for f in map(str.split, open(f"{fasta}.fai"))}
                found = {}
                for line in run("minimap2", "-cx", "asm20", "-I", "1g", "-t", a.threads, "-N", 50, "-p", 0.1,
                                fasta, units).splitlines():
                    found.setdefault(line.split("/")[0], []).append(line)
                rows = {}
                for x, (_, genes) in ((x, LOCI[x]) for x in ref):
                    copies = copies_of(found.get(x, []))
                    span = max(g[1] for g in genes.values()) - min(g[0] for g in genes.values())
                    rows[x] = {"why": complete(copies, sizes, marks, span), "copies": []}
                    for c, s, e, strand in copies if rows[x]["why"] == "complete" else []:
                        got = run("samtools", "faidx", fasta, f"{c}:{s - FAR + 1}-{e + FAR}")
                        region = "".join(got.split("\n")[1:]).upper()
                        rows[x]["copies"].append(describe(ref[x], side[x], sites[x], repeats[x], region, strand, tmp))
            done.write_text(json.dumps({"donor": donor, "loci": rows}))


def total(rows, twelve):
    """{locus: counts over all haplotypes, and which points of the rule it meets}. Genes that fail only at "changes"
    have too few changes to test."""
    out = {}
    for x, (contig, genes) in LOCI.items():
        haps = [(r["donor"], r["loci"][x]) for r in rows if "loci" in r]
        why = Counter(h["why"] for _, h in haps)
        whole = [h for _, h in haps if h["why"] == "complete"]
        copies = [c for h in whole for c in h["copies"]]
        # a man has one X chromosome, so a haplotype without any copy says nothing on X
        asked = len(haps) - (why["no_copy_found"] if contig == "chrX" else 0)
        sure = [c for c in copies if c["gene"]]
        checked = [c for c in sure if c["far"]]
        agree = sum(c["far"] == c["gene"] for c in checked)
        first = next(iter(genes))
        mine = [c for c in checked if c["gene"] == first]
        per = defaultdict(list)
        for donor, h in haps:
            if h["why"] == "complete" or contig == "chrX" and h["why"] == "no_copy_found":
                per[donor].append({(c["gene"], *d) for c in h["copies"] for d in c.get("changes", [])})
        # people of whom nothing is missing: both haplotypes, or a man's one X
        per = {d: set().union(*p) for d, p in per.items()
               if len(p) == 2 and any(e == d and h["why"] == "complete" for e, h in haps)}
        those = [per[d] for d in twelve if d in per]
        n, different = sum(map(len, those)), set().union(*those)
        meets = {"complete": len(whole) >= COMPLETE * asked > 0, "people": len(those) >= PEOPLE,
                 "named": len(sure) >= NAMED * len(copies) > 0,
                 "confirmed": len(checked) >= len(sure) / 2 > 0 and agree >= NAMED * len(checked)
                 and sum(c["far"] == first for c in mine) >= NAMED * len(mine) > 0,
                 "changes": n >= CHANGES and sum(map(bool, those)) >= PEOPLE}
        out[x] = {
            "haplotypes": asked, "by_reason": dict(why), "copies_in_grch38": len(genes),
            "haplotypes_by_number_of_copies": dict(sorted(Counter(len(h["copies"]) for h in whole).items())),
            "haplotypes_without_the_disease_gene": sum(all(c["gene"] != first for c in h["copies"]) for h in whole),
            "haplotypes_with_one_of_each": sum(sorted(str(c["gene"]) for c in h["copies"]) == sorted(genes)
                                               for h in whole),
            "copies": len(copies), "named_by_10_kb": len(sure),
            "named_by_the_next_40_kb_too": len(checked), "same_name_there": agree,
            "disease_gene_named_twice": len(mine), "disease_gene_same_name": sum(c["far"] == first for c in mine),
            "other_side_names_another_gene": sum(c["other"] not in (None, c["gene"]) for c in sure),
            "named_copies_with_a_converted_stretch": sum(c["tract"] >= TRACT for c in sure),
            "copies_named_as_the_disease_gene_with_one": sum(c["tract"] >= TRACT for c in sure if c["gene"] == first),
            "changes_per_person_median": statistics.median(map(len, per.values())) if per else None,
            "of_the_twelve_people": len(those), "with_a_change": sum(map(bool, those)), "their_changes": n,
            "different_changes": len(different), "different_in_the_disease_gene": sum(d[0] == first for d in different),
            "meets": meets, "read": all(meets.values())}
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("count")
    p.add_argument("--donors", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--genes", nargs="+", choices=sorted(LOCI))
    p = sub.add_parser("total")
    p.add_argument("--twelve", type=Path, required=True)
    p.add_argument("dir", type=Path)
    p = sub.add_parser("targets")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("genes", nargs="+", choices=sorted(LOCI))
    a = ap.parse_args()
    if a.cmd != "total":
        return {"count": count, "targets": targets}[a.cmd](a)
    rows = [json.loads(f.read_text()) for f in sorted(a.dir.glob("*.json"))]
    print(json.dumps({"haplotypes_without_a_file": sum("loci" not in r for r in rows),
                      "grch38": {x: grch38(reference(x)) for x in LOCI},
                      "assemblies": total(rows, a.twelve.read_text().split())}, indent=1))


if __name__ == "__main__":
    main()
