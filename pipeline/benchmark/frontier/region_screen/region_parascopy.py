#!/usr/bin/env python3
"""Parascopy in the regions of the duplicated-regions study (docs/frontier/FRONTIER_DUPLICATED_REGIONS_TOOLS.md). region_parascopy.sh runs it.

    region_parascopy.py places WINDOWS.json GENES.gtf.gz REGION_SCREEN.json OUT.json REGION...
        prints a BED line for each region: the region and its genes that are at least half duplicated, as far as the gene lies in the
        region's window (region_genes.py leaves out the others too). OUT.json: {REGION: window, what is analysed, genes left out}.
        WINDOWS.json: region_people.py's totals.
    region_parascopy.py calls PLACES.json GENOME.fa CALLS OUT
        CALLS/PERSON (a folder of `parascopy call`) -> OUT/regions/REGION/{panels/parascopy.vcf,geno/PERSON_parascopy.vcf}, the layout that
        region_genes.py reads. Private. A line is one change at one copy, with that copy's genotype GT and the genotype PGT of all copies
        together. A line that Parascopy's own filter rejects has GQ and PGQ 0. INFO pos2 lists the same place in the
        other copies. A stretch that Parascopy did not analyse is one line with GT ./., and so is a region without calls (its fit failed).
        The panel has no people, because Parascopy uses none.
        OUT/regions/REGION/analysed.bed: the bases that were analysed in at least half of the people.
    region_parascopy.py summary PLACES.json FIT CALLS OUT STEPS.tsv SUMMARY.json
        Totals that name nobody. FIT may be missing folders: those regions had no fit.
    region_parascopy.py same OLD NEW
        Compares two folders of fits or calls line by line and ends with an error at the first difference. Only the order of Parascopy's
        marks inside one filter field may differ: it prints them from a set, in an order that changes each time Python starts.
"""
import argparse
import csv
import gzip
import itertools
import json
import os
import re
import statistics
import subprocess
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..")]
from region_people import place  # noqa: E402

ARM = "parascopy"
HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
KEYS = ("GT", "GQ", "PGT", "PGQ", "FILT")
MARK = ("HighCN|NoReliable|FewReliable|NoComplReliable|LowInfoContent|UncertainCN|NoGoodPSVs|UnknownAgCN|UnknownPsCN|ConflictingCN|OutOfBounds|"
        "ZeroPsCN|LowReadDepth|HighReadDepth|StrandBias|UnpairedBias")   # all marks of Parascopy's classes Filter and VarFilter
MARKS = re.compile(rf"\b(?:{MARK})(?:(?:;(?:{MARK}))+|(?:,(?:{MARK}))+)\b")
REJECTS = {"UnknownAgCN", "StrandBias", "UnpairedBias"}   # Parascopy gives these quality 0 in variants_pooled.vcf.gz, so PGQ gets it here too
LIMITS = (10, 20, 30, 40, 50)   # of --min-samples, to say what another limit would have skipped


def name(region):
    return region.replace(":", "_")


def places(windows, gtf, screen, out, regions):
    from region_screen import read_genes
    with open(windows) as fh:
        windows = json.load(fh)["regions"]
    with open(screen) as fh:
        wanted = {r["region"]: {g for g, _ in r["genes"]} for r in json.load(fh)["regions"]}
    everything, table = read_genes(gtf), {}
    for r in regions:
        chrom, a, b = place(r)
        _, lo, hi = place(windows[r]["window"])
        spans = {g: (s, e) for c, s, e, g in everything if c == chrom and g in wanted[r] and lo <= s and e <= hi}
        start, end = min([a - 1] + [s for s, _ in spans.values()]), max([b] + [e for _, e in spans.values()])
        table[r] = {"window": [chrom, lo, hi], "analysed": [chrom, start, end], "genes": sorted(spans),
                    "genes_beyond_the_window": sorted(wanted[r] - set(spans))}
        print(chrom, start, end, name(r), sep="\t")
    with open(out, "w") as fh:
        json.dump(table, fh, indent=1)


def lines(path):
    """The fields of a file's lines, without its headers. A region without calls has no file."""
    if os.path.exists(path):
        with gzip.open(path, "rt") as fh:
            yield from (x.rstrip("\n").split("\t") for x in fh if x[0] != "#")


def looked_at(folder, chrom):
    """Stretches of a chromosome with a total copy number, at the analysed place and at its copies."""
    for f in lines(os.path.join(folder, "res.samples.bed.gz")):
        if f[6].isdigit():
            for c, s, e in [(f[0], f[1], f[2])] + [(c, int(s) - 1, e) for c, s, e in re.findall(r"([^,:]+):(\d+)-(\d+)", f[12])]:
                if c == chrom:
                    yield int(s), int(e)


def rest(spans, lo, hi):
    """What the spans leave free between lo and hi."""
    at = lo
    for s, e in sorted(spans):
        if s >= hi:
            break
        if s > at:
            yield at, s
        at = max(at, e)
    if at < hi:
        yield at, hi


def rank(x):
    """Of two lines that overlap, the one with a genotype for its copy and the higher quality is kept."""
    return "." not in x["GT"], float(x["GQ"]), float(x["PGQ"])


def one(folder, chrom, lo, hi, seq, n):
    """(the VCF lines, the stretches without an analysis) of one person in one window; seq is GRCh38 from lo to hi."""
    kept = []
    for f in lines(os.path.join(folder, "variants.vcf.gz")):
        s = int(f[1]) - 1
        if f[0] != chrom or s < lo or s + len(f[3]) > hi:
            continue
        if seq[s - lo:s - lo + len(f[3])].upper() != f[3].upper():
            raise SystemExit("FATAL: a line does not fit GRCh38")
        x = dict(zip(f[8].split(":"), f[9].split(":")))
        x = {k: x.get(k) if x.get(k) not in (None, "") else "." for k in KEYS}
        if x["GT"] == "." or "?" in x["GT"]:
            x["GT"] = "./."
        for k in ("GQ", "PGQ"):
            x[k] = "0" if x[k] == "." else x[k]
        if REJECTS & set(re.split("[,;]", x["FILT"])):
            x["PGQ"] = "0"
        kept.append((s, s + len(f[3]), f, x))
    kept.sort(key=lambda r: r[:2])
    out = []
    for r in kept:
        while out and r[0] < out[-1][1] and rank(r[3]) > rank(out[-1][3]):
            out.pop()
            n["overlapping_lines_left_out"] += 1
        if out and r[0] < out[-1][1]:
            n["overlapping_lines_left_out"] += 1
        else:
            out.append(r)
    n["lines"] += len(out)
    for _, _, _, x in out:
        g = x["GT"].split("/")
        n["genotype_names_a_copy" if "." not in g else "copy_left_open"] += 1
        n["genotype_with_another_number_of_copies"] += "." not in g and len(g) != 2
        n["carries_a_change_on_some_copy"] += any(a not in "0." for a in x["PGT"].split("/"))
    rows = [(s, "\t".join(f[:8] + [":".join(KEYS), ":".join(x[k] for k in KEYS)])) for s, _, f, x in out]
    looked = [*looked_at(folder, chrom)]
    for s, e in rest(looked + [r[:2] for r in out], lo, hi):
        rows.append((s, f"{chrom}\t{s + 1}\t.\t{seq[s - lo:e - lo]}\t.\t.\t.\tnot_analysed\t{':'.join(KEYS)}\t./.:0:.:0:."))
    return [x for _, x in sorted(rows, key=lambda r: r[0])], [*rest(looked, lo, hi)]


def most(gaps, people, lo, hi):
    """Stretches between lo and hi that lie outside the gaps of at least half of the people."""
    change = Counter({lo: 0, hi: 0})
    for s, e in gaps:
        change[s] += 1
        change[e] -= 1
    out, deep, at = [], 0, sorted(change)
    for s, e in zip(at, at[1:]):
        deep += change[s]
        if 2 * deep <= people:
            if out and out[-1][1] == s:
                out[-1][1] = e
            else:
                out.append([s, e])
    return out


def calls(where, genome, folder, out):
    with open(where) as fh:
        table = json.load(fh)
    counts = {}
    for region, x in table.items():
        chrom, lo, hi = x["window"]
        fa = subprocess.run(["samtools", "faidx", genome, f"{chrom}:{lo + 1}-{hi}"], capture_output=True, text=True, check=True).stdout
        seq, n, here = "".join(fa.split("\n")[1:]).upper(), Counter(), os.path.join(out, "regions", name(region))
        if len(seq) != hi - lo:
            raise SystemExit("FATAL: the window is longer than its chromosome")
        for d in ("panels", "geno"):
            os.makedirs(os.path.join(here, d), exist_ok=True)
        with open(os.path.join(here, "panels", ARM + ".vcf"), "w") as fh:
            fh.write(HEAD + "\n")
        gaps, people = [], sorted(os.listdir(folder))
        for person in people:
            rows, more = one(os.path.join(folder, person, "loci", name(region)), chrom, lo, hi, seq, n)
            gaps += more
            with open(os.path.join(here, "geno", f"{person}_{ARM}.vcf"), "w") as fh:
                fh.write("\n".join([f"{HEAD}\t{person}", *rows]) + "\n")
        with open(os.path.join(here, "analysed.bed"), "w") as fh:
            fh.writelines(f"{chrom}\t{s}\t{e}\n" for s, e in most(gaps, len(people), lo, hi))
        counts[region] = dict(n)
    with open(os.path.join(out, "counts.json"), "w") as fh:
        json.dump(counts, fh)


def fitted(folder):
    """How many people had the usual copy number in each stretch of a fit, and how many markers can be trusted, or None without a fit."""
    path = os.path.join(folder, "em_use_psv_sample.csv")
    if not os.path.exists(path):
        return None
    people = []
    with open(path) as fh:
        for x in fh:
            if x.startswith("# Group"):
                people.append(0)
            elif x.startswith("#    ") and people:
                people[-1] += 1
    with open(os.path.join(folder, "em_f_values.csv")) as fh:
        rows = [x for x in csv.DictReader((x for x in fh if x[0] != "#"), delimiter="\t")]
    values = [[float(x[k]) for k in x if k.startswith("copy") and x[k] not in ("*", "nan", "NA", "", None)] for x in rows]
    return {"stretches": len(people), "people_with_the_usual_number": {"lowest": min(people), "median": statistics.median(people)} if people else None,
            "stretches_with_fewer_people_than": {k: sum(p < k for p in people) for k in LIMITS},
            "markers": len(rows), "markers_that_can_be_trusted": sum(bool(v) and min(v) >= 0.95 for v in values)}


def summary(where, fit, folder, out, steps, path):
    with open(where) as fh:
        table = json.load(fh)
    with open(os.path.join(out, "counts.json")) as fh:
        counts = json.load(fh)
    people, regions = sorted(os.listdir(folder)), {}
    for region, x in table.items():
        chrom, a, b = x["analysed"]
        n = Counter()
        for p in people:
            for f in lines(os.path.join(folder, p, "loci", name(region), "res.samples.bed.gz")):
                if f[12] != "*" and f[0] == chrom:   # a stretch that GRCh38 has more than once
                    size = int(f[2]) - int(f[1])
                    n["duplicated"] += size
                    n["total"] += size * f[6].isdigit()
                    n["each"] += size * (f[9] not in ("*", "") and "?" not in f[9])
        regions[region] = {"analysed_bases": b - a, "genes": len(x["genes"]),
                           "fit": fitted(os.path.join(fit, name(region))),
                           "duplicated_bases_with_a_total_number": round(n["total"] / n["duplicated"], 3) if n["duplicated"] else None,
                           "duplicated_bases_with_a_number_for_each_copy": round(n["each"] / n["duplicated"], 3) if n["duplicated"] else None,
                           "changes": counts[region]}
    without = {r: dict.fromkeys(x["genes_beyond_the_window"], "reaches beyond the window") | (
        dict.fromkeys(x["genes"], "Parascopy's fit failed") if not regions[r]["fit"] else {}) for r, x in table.items()}
    took = defaultdict(list)
    with open(steps) as fh:
        for step, *x in csv.reader(fh, delimiter="\t"):
            if x[3] == "0":
                took[step.split(".")[0]].append(tuple(map(int, x[:3])))
    cost = {k: {"runs": len(v), "seconds": round(statistics.mean(x[0] for x in v)), "most_seconds": max(x[0] for x in v),
                "processor_seconds": round(statistics.mean(x[1] for x in v)), "most_mb_of_one_process": max(x[2] for x in v)} for k, v in took.items()}
    with open(path, "w") as fh:
        json.dump({"schema_version": "1", "sum_of_logarithms": "quick_logsumexp.py in place of scipy's, for all people; the first 23 regions, fitted by 29 December 2026, 03:00 UTC, used scipy's",
                   "people": len(people), "regions": regions, "cost": cost,
                   "genes_without_a_locus": {r: x for r, x in without.items() if x}}, fh, indent=1)


def one_order(line):
    """The line with the marks of each filter field in alphabetical order."""
    return MARKS.sub(lambda m: (";" if ";" in m[0] else ",").join(sorted(re.split("[;,]", m[0]))), line)


def same(old, new):
    """Compares two folders of results: the same files with the same lines, or an error at the first difference. Left out are comment lines
    (they hold the command), indexes, and the files that only hold commands and times. The error names columns but no person and no value."""
    def files(top):
        return {os.path.relpath(os.path.join(d, f), top) for d, _, names in os.walk(top) for f in names
                if not f.endswith(".tbi") and f not in ("time.log", "took.tsv", "command.txt", "command_call.txt")
                and not {"pooled_reads", "var_extra"} & set(os.path.relpath(d, top).split(os.sep))}

    def content(path):
        with (gzip.open if path.endswith(".gz") else open)(path, "rt") as fh:
            yield from (x for x in fh if not x.startswith("##"))
    a, b, n, reordered = files(old), files(new), 0, 0
    if a != b or not a:
        raise SystemExit(f"DIFFERENT: {len(a)} and {len(b)} files, {len(a ^ b)} of them only on one side")
    for f in sorted(a):
        for i, (x, y) in enumerate(itertools.zip_longest(content(os.path.join(old, f)), content(os.path.join(new, f))), 1):
            if x != y:
                if x is None or y is None or one_order(x) != one_order(y):
                    p, q = ((z or "").split("\t") for z in (x, y))
                    where = [k for k, (u, v) in enumerate(itertools.zip_longest(p, q), 1) if u is None or v is None or one_order(u) != one_order(v)]
                    raise SystemExit(f"DIFFERENT: {os.path.basename(f)}, line {i} without comments, columns {where}, after {n} equal lines")
                reordered += 1
            n += 1
    print(json.dumps({"files": len(a), "lines": n, "different": 0, "lines_with_marks_in_another_order": reordered}))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for cmd, words in (("places", "windows gtf screen out"), ("calls", "where genome folder out"), ("summary", "where fit folder out steps path"), ("same", "old new")):
        p = sub.add_parser(cmd)
        for x in words.split():
            p.add_argument(x)
        if cmd == "places":
            p.add_argument("regions", nargs="+")
    a = vars(ap.parse_args(argv))
    {"places": places, "calls": calls, "summary": summary, "same": same}[a.pop("cmd")](**a)


if __name__ == "__main__":
    main()
