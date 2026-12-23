#!/usr/bin/env python3
"""B02 of the gene benchmark: can a read set that the arms never see count a person's gene copies?

    copy_total.py expect [--depth 7.4] [--read 100]                     error of one total from chance alone
    copy_total.py words --grch38 GRCh38.fa --grch37 hs37d5.fa --out words/
    copy_total.py measure --words words/ --jobs jobs.tsv --out private/counts.jsonl
    copy_total.py judge --people private/people.jsonl --counts private/counts.jsonl --trio private/trio.txt

Two sources are tried: the low-coverage genomes of 1000 Genomes phase 3 and the Omni-C reads of HPRC. words picks the
31-base words that both genes of a locus share and that occur nowhere else, and control words from random 1,000-base
windows with the same share of G and C. measure counts them. A total is twice the reads per gene word over the reads
per control word, divided by one correction for each source and locus. judge compares the totals with the assemblies of
people this project already used, by the rule in docs/frontier/FRONTIER_GENE_REFERENCE.md, and prints totals only.
"""
import argparse
import csv
import json
import random
import statistics
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gene_benchmark import variant_count as v  # noqa: E402
from gene_benchmark.eligibility import outside_repo  # noqa: E402

MAIN = [f"chr{n}" for n in range(1, 23)]
WINDOW, WINDOWS = 1000, 200                 # control windows for each locus
GC_AWAY = 0.02
KEPT = 0.8                                  # share of a window's words that must be unique
SEED = 20261223
OMNI_BASES = 12_400_000_000                 # of each mate, about 8x together
# The rule, committed before any total was measured
HALF = 0.5                                  # copies
PASS, FAIL = 0.90, 0.80                     # share of totals within HALF of the assembly
MIN_PEOPLE, MIN_OTHER, MIN_TRIO = 20, 5, 10
MAX_SPREAD = 0.25                           # 1.4826 times the median distance from the median
SOURCES_AGREE = 0.80


def kept(word):
    """The canonical form of a word, or None for the three in four that wordscan.c skips."""
    w = min(word, v.revcomp(word))
    x = int(w.translate(str.maketrans("ACGT", "0123")), 4)
    return None if (x * 0x9E3779B97F4A7C15 & (1 << 64) - 1) >> 62 else w


def error(name, depth, read, copies=4, chosen=None):
    """Standard deviation of one total in copies when reads fall at random. Real data can only be worse.
    chosen: the words that words() kept. Without it, every word that both genes share."""
    one, two = (v.words(v.fetch(v.GRCH38, v.LOCI[name]["contig"], s, e)) for s, e in v.LOCI[name]["genes"].values())
    mean = var = 0
    for gene in (one, two):
        has = [0] * (max(gene.values()) + 1)
        for w in gene:
            if w in one and w in two and kept(w) and (chosen is None or kept(w) in chosen):
                has[gene[w]] = 1
        upto = [0]
        for h in has:
            upto.append(upto[-1] + h)
        rate = depth / 2 / read * copies / 2                 # reads that start at one base
        for start in range(-read, len(has)):
            lo, hi = max(0, start), min(len(has), start + read - v.K + 1)
            n = upto[hi] - upto[lo] if hi > lo else 0
            mean, var = mean + rate * n, var + rate * n * n
    return copies * var ** 0.5 / mean


def contigs(path):
    name, parts = None, []
    with open(path) as f:
        for line in f:
            if line[0] == ">":
                if name:
                    yield name, "".join(parts).upper()
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    yield name, "".join(parts).upper()


def gc(s):
    return (s.count("G") + s.count("C")) / len(s)


def draw(genome, targets, avoid, rng, tries=30000):
    """{locus: [(contig, start, sequence)]}: random autosomal windows whose GC is within GC_AWAY of the target."""
    found = {k: [] for k in targets}
    for contig, seq in contigs(genome):
        if contig not in MAIN:
            continue
        for _ in range(tries * len(seq) // 150_000_000):
            at = rng.randrange(len(seq) - WINDOW)
            s = seq[at:at + WINDOW]
            if "N" in s or any(c == contig and at < e and at + WINDOW > b for c, b, e in avoid):
                continue
            for k, t in targets.items():
                if abs(gc(s) - t) <= GC_AWAY:
                    found[k].append((contig, at, s))
    for rows in found.values():
        rng.shuffle(rows)
    return found


def scan(tool, listed, genome):
    """{word number: [(contig, position)]} of every place in a genome."""
    out = defaultdict(list)
    with open(genome) as f:
        p = subprocess.Popen([tool, listed, "places"], stdin=f, stdout=subprocess.PIPE, text=True)
        for line in p.stdout:
            contig, at, n = line.split("\t")
            out[int(n)].append((contig, int(at)))
        if p.wait():
            raise RuntimeError("wordscan failed")
    return out


def primary(contig):
    return not contig.endswith(("_alt", "_decoy")) and not contig.startswith("HLA") and contig != "hs37d5"


def pick(genes, windows, in38, in37, groups):
    """The word numbers to keep, {group: [numbers]}. groups: word number -> locus or (locus, window)."""
    good = defaultdict(list)
    for n, group in enumerate(groups):
        here, there = ([p for p in found.get(n, []) if primary(p[0])] for found in (in38, in37))
        if isinstance(group, str):
            inside = {g for c, at in here for g, (contig, s, e) in genes[group].items() if c == contig and s <= at < e}
            if len(here) == len(there) == len(inside) == 2:
                good[group].append(n)
        elif len(here) == len(there) == 1:
            good[group].append(n)
    total = defaultdict(int)
    for g in groups:
        total[g] += 1
    out = {}
    for locus in genes:
        out[locus] = good[locus]
        full = [(locus, w) for w in range(windows[locus]) if total[(locus, w)] and
                len(good[(locus, w)]) >= KEPT * total[(locus, w)]]
        out.update({g: good[g] for g in full[:WINDOWS]})
    return out


def words(a):
    a.out.mkdir(parents=True, exist_ok=True)
    tool, rng = build_tool(a.out), random.Random(SEED)
    genes = {k: {g: (x["contig"], s, e) for g, (s, e) in x["genes"].items()} for k, x in v.LOCI.items()}
    shared, target = {}, {}
    for k, gs in genes.items():
        seqs = [v.fetch(v.GRCH38, *g) for g in gs.values()]
        one, two = map(v.words, seqs)
        shared[k], target[k] = [w for w in one if w in two], sum(map(gc, seqs)) / 2
    avoid = [(c, min(x[1] for x in gs.values()) - 2_000_000, max(x[2] for x in gs.values()) + 2_000_000)
             for gs in genes.values() for c in {x[0] for x in gs.values()}]
    drawn = {k: rows[:5 * WINDOWS] for k, rows in draw(a.grch38, target, avoid, rng).items()}
    listed, groups = {}, []
    control = (((k, n), v.words(s)) for k, r in drawn.items() for n, (_, _, s) in enumerate(r))
    for group, ws in [*shared.items(), *control]:
        for w in filter(None, map(kept, ws)):
            if w not in listed:
                listed[w] = len(groups)
                groups.append(group)
    first = a.out / "all.txt"
    first.write_text("".join(w + "\n" for w in listed))
    in38, in37 = scan(tool, first, a.grch38), scan(tool, first, a.grch37)
    chosen = pick(genes, {k: len(r) for k, r in drawn.items()}, in38, in37, groups)
    names, rows, places = list(listed), [], []
    for group, numbers in chosen.items():
        label = group if isinstance(group, str) else f"{group[0]}.{group[1]}"
        rows += [(names[n], label) for n in numbers]
        places += [p for n in numbers for p in in37[n]]
    (a.out / "words.txt").write_text("".join(w + "\n" for w, _ in rows))
    (a.out / "groups.txt").write_text("".join(g + "\n" for _, g in rows))
    bed = []
    for c, at in sorted(places):
        if bed and bed[-1][0] == c and at - 200 <= bed[-1][2]:
            bed[-1][2] = at + v.K + 200
        else:
            bed.append([c, max(0, at - 200), at + v.K + 200])
    (a.out / "grch37.bed").write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in bed))
    size = {k: [len(n) for g, n in chosen.items() if not isinstance(g, str) and g[0] == k] for k in genes}
    depths = {"low_coverage": (7.4, 100), "omni_c": (8, 150)}
    print(json.dumps({k: {"gene_words": len(chosen[k]), "of_shared": groups.count(k), "gc": round(target[k], 3),
                          "control_windows": len(size[k]), "control_words": sum(size[k]),
                          "error_at_4_copies": {source: round(error(k, *d, 4, {names[n] for n in chosen[k]}), 3)
                                                for source, d in depths.items()}} for k in genes}
                     | {"regions_grch37": len(bed), "bases_grch37": sum(e - s for _, s, e in bed)}))


def build_tool(folder):
    tool = folder / "wordscan"
    subprocess.run(["cc", "-O3", "-o", tool, Path(__file__).with_name("wordscan.c")], check=True)
    return tool.resolve()


def run(commands, cwd=None):
    """Exit codes of a pipeline, and the numbers its last command printed: reads, bases, then one count per word."""
    procs = []
    for c in commands:
        procs.append(subprocess.Popen(c, stdin=procs[-1].stdout if procs else subprocess.DEVNULL,
                                      stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, cwd=cwd))
        if len(procs) > 1:
            procs[-2].stdout.close()             # so that a reader who stops early also stops the writer
    out = [int(x) for x in procs[-1].stdout.read().split()]
    return [p.wait() for p in procs], out


def low_coverage(folder, url):
    with tempfile.TemporaryDirectory() as here:            # samtools leaves the index in its working directory
        codes, got = run([["samtools", "view", "-u", "-M", "-F", "0xF00", "-L", folder / "grch37.bed", url],
                          ["samtools", "fastq", "-"], [folder / "wordscan", folder / "words.txt", "counts"]], here)
    if any(codes) or got[0] == 0:
        raise RuntimeError("low-coverage reads not complete")
    return got


def omni_c(folder, files, target=OMNI_BASES):
    """The first `target` bases of one mate. files: [(url, bases)] in a fixed order."""
    total = None
    for url, size in files:
        left = target - (total[1] if total else 0)
        if left <= 0:
            break
        codes, got = run([["curl", "-sSf", "--speed-limit", "1000000", "--speed-time", "60", url], ["igzip", "-dc"],
                          [folder / "wordscan", folder / "words.txt", "counts", str(left)]])
        if codes[2] or got[1] < left and (codes != [0, 0, 0] or abs(got[1] - size) > 0.01 * size):
            raise RuntimeError("Omni-C file not complete")
        total = [x + y for x, y in zip(total, got)] if total else got
    if not total or total[1] < target:
        raise RuntimeError("too few Omni-C bases")
    return total


def sums(groups, counts):
    """{group: [reads' words, words]}: enough to compute every total again later."""
    out = defaultdict(lambda: [0, 0])
    for g, n in zip(groups, counts):
        out[g][0] += n
        out[g][1] += 1
    return dict(out)


def job(folder, groups, row):
    """One line of counts.jsonl, or None after three failures."""
    person, source, part, items = row
    for wait in (20, 60, 0):
        try:
            got = low_coverage(folder, items[0][0]) if source == "low_coverage" else omni_c(folder, items)
            return {"id": person, "source": source, "part": part, "reads": got[0], "bases": got[1],
                    "sums": sums(groups, got[2:])}
        except (RuntimeError, OSError, ValueError) as e:
            print(f"{source}: {type(e).__name__} {e}", file=sys.stderr, flush=True)
            time.sleep(wait)


def measure(a):
    """jobs.tsv: person, source, part, url, bases. A finished part is not read again."""
    outside_repo(a.out, Path(__file__).resolve().parents[4])
    folder, rows = a.words.resolve(), {}
    groups = (folder / "groups.txt").read_text().split()
    with open(a.jobs, newline="") as f:
        for person, source, part, url, bases in csv.reader(f, delimiter="\t"):
            rows.setdefault((person, source, part), []).append((url, int(bases)))
    done = {(r["id"], r["source"], r["part"]) for r in read_jsonl(a.out)} if a.out.exists() else set()
    todo = [(*k, sorted(x)) for k, x in rows.items() if k not in done]
    failed, stop = 0, time.time() + 60 * a.minutes
    with ProcessPoolExecutor(a.workers) as pool, open(a.out, "a") as f:
        for r in pool.map(partial(in_time, stop, folder, groups), todo):
            failed += r is None
            if r:
                f.write(json.dumps(r) + "\n")
                f.flush()
    print(json.dumps({"parts": len(rows), "already_done": len(done), "not_measured": failed}))


def in_time(stop, folder, groups, row):
    return job(folder, groups, row) if time.time() < stop else None


def read_jsonl(path):
    return [json.loads(x) for x in Path(path).read_text().splitlines()]


def raw_totals(rows):
    """{(source, locus): {person: total before the correction}}. The parts of one person are added up."""
    people = defaultdict(lambda: defaultdict(lambda: [0, 0]))
    parts = defaultdict(set)
    for r in rows:
        parts[(r["source"], r["id"])].add(r["part"])
        for g, (n, size) in r["sums"].items():
            people[(r["source"], r["id"])][g][0] += n
            people[(r["source"], r["id"])][g][1] = size
    out = defaultdict(dict)
    for (source, person), groups in people.items():
        if source == "omni_c" and parts[(source, person)] != {"R1", "R2"}:
            continue
        for locus in set(v.LOCI) & set(groups):
            depth = sorted(n / size for g, (n, size) in groups.items() if g.startswith(locus + "."))
            cut = len(depth) // 10                       # a control window can itself be deleted or doubled
            out[(source, locus)][person] = 2 * groups[locus][0] / groups[locus][1] / statistics.mean(
                depth[cut:len(depth) - cut])
    return out


def corrected(raw, assembly):
    """(person: total, the correction). The correction is the median of raw / assembly copies. Each person's own total
    is corrected by the median of the others, so nobody helps to correct themselves."""
    ratio = {p: raw[p] / assembly[p] for p in raw if p in assembly}
    if len(ratio) < 5:
        return {}, None
    return ({p: raw[p] / statistics.median(x for q, x in ratio.items() if q != p) for p in ratio},
            statistics.median(ratio.values()))


def share(off):
    return sum(abs(x) < HALF for x in off) / len(off) if off else None


def verdict(off, assembly, trio=None):
    """"passes", "in_between", "fails" or "too_few" for one source and locus. off: {person: total - assembly copies}.
    trio: for Omni-C, the people whose assembly was phased by their parents, without these reads."""
    other = [x for p, x in off.items() if assembly[p] != 4]
    if len(off) < MIN_PEOPLE or len(other) < MIN_OTHER:
        return "too_few"
    middle = statistics.median(off.values())
    spread = 1.4826 * statistics.median(abs(x - middle) for x in off.values())
    if share(off.values()) < FAIL:
        return "fails"
    apart = [x for p, x in off.items() if p in trio] if trio is not None else None
    sound = share(off.values()) >= PASS and share(other) >= FAIL and spread <= MAX_SPREAD
    if apart is not None:
        rest = [x for p, x in off.items() if p not in trio]
        sound = sound and len(apart) >= MIN_TRIO and share(apart) >= FAIL and bool(rest) and \
            abs(statistics.median(apart) - statistics.median(rest)) <= MAX_SPREAD
    return "passes" if sound else "in_between"


def judge(a):
    people, trio = read_jsonl(a.people), set(a.trio.read_text().split())
    assembly = {k: {p["id"]: p["assembly_copies"] for p in people if p["locus"] == k} for k in v.LOCI}
    before = {k: {p["id"]: p["read_copies"] / p["read_shift"] - p["assembly_copies"] for p in people
                  if p["locus"] == k and p["read_copies"]} for k in v.LOCI}
    raw, out, kept_totals = raw_totals(read_jsonl(a.counts)), {}, {}
    for (source, locus), values in sorted(raw.items()):
        totals, shift = corrected(values, assembly[locus])
        off = {p: t - assembly[locus][p] for p, t in totals.items()}
        kept_totals[(source, locus)] = totals
        group = trio if source == "omni_c" else None
        wrong = [p for p, x in off.items() if abs(x) >= HALF]
        ordered = sorted(off.values())
        out[f"{source}.{locus}"] = {
            "people": len(off), "correction": shift and round(shift, 4), "within_half_a_copy": len(off) - len(wrong),
            "people_without_4_copies": sum(assembly[locus][p] != 4 for p in off),
            "of_them_within": sum(assembly[locus][p] != 4 and p not in wrong for p in off),
            "distance": [round(x, 2) for x in (ordered[0], statistics.median(ordered), ordered[-1])] if off else None,
            "spread": round(1.4826 * statistics.median(abs(x - statistics.median(ordered)) for x in ordered), 3)
            if off else None,
            "outside_as_in_the_30x_reads": sum(
                abs(before[locus].get(p, 0)) >= HALF and before[locus][p] * off[p] > 0 for p in wrong),
            **({"trio_phased": len(set(off) & trio), "trio_within": len(set(off) & trio - set(wrong))}
               if group else {}),
            "verdict": verdict(off, assembly[locus], group)}
    for locus in v.LOCI:
        low, omni = (kept_totals.get((s, locus), {}) for s in ("low_coverage", "omni_c"))
        gap = [low[p] - omni[p] for p in low if p in omni]
        out[f"both.{locus}"] = {"people": len(gap), "within_half_a_copy": sum(abs(x) < HALF for x in gap),
                                "agree": len(gap) >= MIN_PEOPLE and share(gap) >= SOURCES_AGREE}
    print(json.dumps(out, indent=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="do", required=True)
    p = sub.add_parser("expect")
    p.add_argument("--depth", type=float, default=7.4)
    p.add_argument("--read", type=int, default=100)
    p = sub.add_parser("words")
    for x in ("--grch38", "--grch37", "--out"):
        p.add_argument(x, type=Path, required=True)
    p = sub.add_parser("measure")
    for x in ("--words", "--jobs", "--out"):
        p.add_argument(x, type=Path, required=True)
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("--minutes", type=int, default=150, help="start no new part after this")
    p = sub.add_parser("judge")
    for x in ("--people", "--counts", "--trio"):
        p.add_argument(x, type=Path, required=True)
    a = ap.parse_args()
    if a.do == "expect":
        print(json.dumps({k: {n: round(error(k, a.depth, a.read, n), 3) for n in (2, 4, 6)} for k in v.LOCI}))
    else:
        {"words": words, "measure": measure, "judge": judge}[a.do](a)


if __name__ == "__main__":
    main()
