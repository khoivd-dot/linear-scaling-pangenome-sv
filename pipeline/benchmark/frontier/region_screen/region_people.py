#!/usr/bin/env python3
"""Do the panel people's own assemblies cross the drawn regions, and can short reads still tell their copies apart?

    region_people.py windows region_screen.json GRCh38.fa segdups.bed.gz windows.json
    region_people.py person windows.json GRCh38.fa HAPS.tsv ROW OUT_DIR --unique-words BINARY [--tmp DIR] [--no-chains]
        one haplotype, the ROW-th (from 0) of HAPS.tsv (tier4/haps_heldout.tsv): OUT_DIR/ROW.json, and OUT_DIR/seq/REGION/ROW.fa
        for every region it crosses. Regions that OUT_DIR/ROW.json already holds are not measured again.
        --no-chains: for assemblies without HPRC's chains and duplication lists, such as Release 3. minimap2 looks for the ends in
        the whole assembly (about 6 GB of memory), and the share of readable bases is not measured
    region_people.py summary windows.json HAPS.tsv OUT_DIR totals.json
        counts over people, and which regions the study uses. Names nobody.
    region_people.py input windows.json GRCh38.fa HAPS.tsv OUT_DIR REGION IN.fa
        GRCh38 and both haplotypes of every person who crosses REGION, as the graph builders want them

    region_people.py study totals.json N1 N2 N3 [--without REGION ...] [--judged people.json] [--only-random]
        the main regions of a study with N1, N2 and N3 random regions (groups from the hardest), longest first, then the disease set's.
        --without: regions whose panels could not be built; the next of the group takes their place.
        --judged: a list of what region_calls.py people says. Regions that do not pass are replaced too, and none may be missing.
        --only-random: without the disease set. One of its regions counts as random only if the drawn order got as far as it.
        The development regions, the first of each group, are not among them

The rule was written before any assembly was opened (docs/frontier/FRONTIER_DUPLICATED_REGIONS_PANELS.md):
  window   a region plus, on each side, the nearest END bases without a listed duplication and without N. A region that has
           no such stretch within FAR cannot be placed on an assembly and fails.
  crosses  both ends lie on one contig of the haplotype, once, on one strand, half to twice as far apart as in GRCh38, with
           no N between them. HPRC's own chains only say where to look; minimap2 places the ends.
  share    of the haplotype's duplicated bases in the window (HPRC's list of its duplications, alignments of 10 kb or more),
           those under a 31-base word found once in that whole assembly, on either strand.
  passes   both haplotypes cross in at least PEOPLE of the 20 people, and the median share over those haplotypes is at least
           CUTOFF. A region that fails is replaced by the next of its group.
OUT_DIR holds sequences of single people and stays private. Needs samtools-style indexes beside each assembly.
"""
import argparse
import csv
import gzip
import json
import os
import statistics
import subprocess
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..")]
from region_screen import CUTOFF, merge  # noqa: E402

END, FAR = 45_000, 500_000   # locus_pilot.END_BP: the same length placed 80 of 80 haplotypes at SMN and CYP2D6
PEOPLE = 16                  # of 20
CHECKED = {"draw": None, "draw_disease": 24}   # regions of a group that are looked at, in the order of the draw. None: all
AROUND = 500_000             # of the contig on each side of what the chains say
MIN_DUPLICATION = 10_000     # as in the screen's list
# regions of a group that are listed. draw: all that pass, in the drawn order. The first is for development, the study takes the next
# ones, and the rest are there in case one has to be replaced
WANTED = {"draw": None, "draw_disease": 2}
APART = 4                    # the disease set avoids the first four drawn of each group, the first set's size when both were drawn
CONTROLS = {"22q11.2": ("chr22", 18_600_000, 21_500_000), "SMN": ("chr5", 69_400_000, 71_500_000)}
CHAINS = "annotation/chains/minigraph-cactus/{}_vs_GRCh38.chain.gz"
SEGDUPS = "annotation/segdups/{}.segdups_eichler.bed"


def place(text):
    chrom, _, span = text.partition(":")
    a, b = map(int, span.split("-"))
    return chrom, a, b


def clear_end(at, step, dups, seq_of):
    """(start, end) of the nearest END bases beyond `at` in direction step with no duplication and no N, or None."""
    d = 0
    while d <= FAR:
        a, b = (at - d - END, at - d) if step < 0 else (at + d, at + d + END)
        if a < 0:
            return None
        hit = [(s, e) for s, e in dups if s < b and a < e]
        if hit:
            d = max(d + 1, at - min(s for s, _ in hit) if step < 0 else max(e for _, e in hit) - at)
            continue
        seq = seq_of(a, b)
        if len(seq) < b - a:
            return None
        if "N" not in seq:
            return a, b
        d = at - (a + seq.index("N")) if step < 0 else a + seq.rindex("N") + 1 - at
    return None


def windows(screen, ref_fa, segdups_bed):
    import pysam
    dups = {}
    with gzip.open(segdups_bed, "rt") as fh:
        for f in map(str.split, fh):
            if len(f) >= 3 and f[1].isdigit():
                dups.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    lists = {f"{which}, {group}": order[:CHECKED[which]] for which in WANTED for group, order in screen[which].items()}
    out = {"lists": lists, "windows": {n: list(w) for n, w in CONTROLS.items()}}
    with pysam.FastaFile(ref_fa) as fa:
        for region in sorted({r for order in lists.values() for r in order}):
            chrom, a, b = place(region)
            ends = [clear_end(x, s, dups.get(chrom, []), lambda i, j: fa.fetch(chrom, i, j).upper()) for x, s in ((a, -1), (b, 1))]
            out["windows"][region] = [chrom, ends[0][0], ends[1][1]] if all(ends) else None
    return out


def in_chains(path, chrom, a, b):
    """Where GRCh38 [a, b) lies in an assembly by a chain file: {contig: [aligned bases, lowest, highest position]}."""
    out = {}
    with gzip.open(path, "rt") as fh:
        head = None
        for line in fh:
            f = line.split()
            if not f:
                continue
            if f[0] == "chain":
                head = f if f[7] == chrom else None
                if head:
                    t, back, size = int(f[5]), f[9] == "-", int(f[8])
                    q, last = int(f[10]), int(f[11])
                    if (size - last if back else q) >= b or (size - q if back else last) <= a:
                        head = None
                continue
            if not head:
                continue
            n = int(f[0])
            qs, qe = (size - q - n, size - q) if back else (q, q + n)
            lo, hi = max(a, qs), min(b, qe)
            if lo < hi:
                at = t + (qe - hi if back else lo - qs)
                x = out.setdefault(head[2], [0, at, at])
                x[0] += hi - lo; x[1] = min(x[1], at); x[2] = max(x[2], at + hi - lo)
            if len(f) == 3:
                t += n + int(f[1]); q += n + int(f[2])
    return out


def in_assembly(assembly, ref, windows, tmp):
    """What in_chains() says, for both ends of every window, from minimap2 on the whole assembly: {region: [left, right]}."""
    from gene_benchmark.locus_pilot import write_record
    query, out = os.path.join(tmp, "all_ends.fa"), {r: [{}, {}] for r in windows}
    with open(query, "w") as fh:
        for region, (chrom, a, b) in windows.items():
            for side, x in enumerate((a, b - END)):
                write_record(fh, f"{side}|{region}", ref.fetch(chrom, x, x + END).upper())
    with open(query + ".paf", "w") as fh:
        subprocess.run(["minimap2", "-x", "asm5", "--secondary=no", "-I", "1G", "-t", "2", assembly, query], stdout=fh, check=True, stderr=subprocess.DEVNULL)
    with open(query + ".paf") as fh:
        for f in (line.split("\t") for line in fh):
            side, _, region = f[0].partition("|")
            x = [int(f[9]), int(f[7]), int(f[8])]
            out[region][int(side)][f[5]] = max(x, out[region][int(side)].get(f[5], x))   # the best piece on each contig
    return out


def cut(fa, found, ref, window, tmp):
    """(contig, start, end, strand) of the window on an assembly, or a reason. found: where to look for its two ends."""
    import gene_benchmark.locus_pilot as lp
    chrom, a, b = window
    best = [max(x.items(), key=lambda kv: kv[1][0]) for x in found]
    if best[0][0] != best[1][0]:
        return "the ends lie on different contigs"
    contig = best[0][0]
    name = next((n for n in fa.references if n == contig or n.endswith("#" + contig) or contig.endswith("#" + n)), None)
    if name is None:
        raise SystemExit("FATAL: a contig of the chains is not in the assembly")
    lo = max(0, min(x[1][1] for x in best) - AROUND)
    hi = min(fa.get_reference_length(name), max(x[1][2] for x in best) + AROUND)
    R = ref.fetch(chrom, a, b).upper()
    base = os.path.join(tmp, f"{os.getpid()}")
    lp.write_ends(base + ".ends.fa", R)
    with open(base + ".fa", "w") as fh:
        lp.write_record(fh, "contig", fa.fetch(name, lo, hi).upper())
    with open(base + ".paf", "w") as fh:
        subprocess.run(["minimap2", "-x", "asm5", "-c", "--eqx", "-t", "1", base + ".fa", base + ".ends.fa"], stdout=fh, check=True,
                       stderr=subprocess.DEVNULL, timeout=lp.ALIGN_SECONDS)
    got = lp.ends(base + ".paf", len(R))
    for x in (".fa", ".ends.fa", ".paf"):
        os.remove(base + x)
    if isinstance(got, str):
        return "the ends lie too near or too far apart" if "bp apart" in got else got
    x, y, strand = got
    if strand == "-":
        x, y = hi - lo - y, hi - lo - x
    return name, lo + x, lo + y, strand


def duplicated(path, contig, a, b):
    """Merged duplications of the assembly inside [a, b) of one contig, from alignments of MIN_DUPLICATION or more."""
    out = []
    with open(path) as fh:
        col = fh.readline().lstrip("#").rstrip("\n").split("\t").index("aln_len")
        for f in (line.split("\t") for line in fh):
            if f[0] == contig and int(f[col]) >= MIN_DUPLICATION and int(f[1]) < b and a < int(f[2]):
                out.append((max(a, int(f[1])), min(b, int(f[2]))))
    return merge(out)


def person(win, ref_fa, rows, i, out_dir, binary, tmp, chains=True):
    import pysam
    from gene_benchmark.locus_pilot import write_record
    from pathwalk_call import revcomp
    done, bed = os.path.join(out_dir, f"{i}.json"), []
    out = {}
    if os.path.exists(done):
        with open(done) as fh:
            out = json.load(fh)
    if all(r in out for r, w in win["windows"].items() if w):
        return
    row, base = rows[i], rows[i]["url"].rsplit("/", 1)[0] + "/"
    asm, here = row["assembly"], os.path.join(tmp, f"row{i}")
    os.makedirs(here, exist_ok=True)
    path = {k: os.path.join(here, k) for k in ("a.fa.gz", "a.fa.gz.fai", "a.fa.gz.gzi", "chain.gz", "segdups.bed")}
    urls = [row["url"], row["url"] + ".fai", row["url"] + ".gzi", base + CHAINS.format(asm), base + SEGDUPS.format(asm)]
    for k, url in list(zip(path, urls))[:5 if chains else 3 if row["url"].endswith(".gz") else 1]:   # an unzipped assembly is indexed here
        if url.startswith("http"):
            subprocess.run(["curl", "-sSf", "--retry", "5", "--retry-all-errors", "-o", path[k], url], check=True)
        else:
            os.symlink(os.path.abspath(url), path[k])
    if not chains and not row["url"].endswith(".gz"):
        path["a.fa.gz"] = os.path.join(here, "a.fa")
        os.rename(os.path.join(here, "a.fa.gz"), path["a.fa.gz"])
    todo = {r: w for r, w in win["windows"].items() if w and r not in out}
    with pysam.FastaFile(path["a.fa.gz"]) as fa, pysam.FastaFile(ref_fa) as ref:
        look = None if chains else in_assembly(path["a.fa.gz"], ref, todo, here)
        for region, window in todo.items():
            chrom, a, b = window
            found = look[region] if look else [in_chains(path["chain.gz"], chrom, *w) for w in ((a, a + END), (b - END, b))]
            got = cut(fa, found, ref, window, here) if all(found) else f"an end is not in the {'chains' if chains else 'assembly'}"
            if isinstance(got, str):
                out[region] = {"why": got}
                continue
            contig, a, b, strand = got
            seq = fa.fetch(contig, a, b).upper()
            if "N" in seq:
                out[region] = {"why": "a gap (N) between the ends"}
                continue
            out[region] = {"why": None, "length": b - a, "in_grch38": window[2] - window[1]}
            if chains:
                dup = duplicated(path["segdups.bed"], contig, a, b)
                bed += [(region, contig, x, y) for x, y in dup]
                out[region].update(duplicated=sum(y - x for x, y in dup), readable=0)
            os.makedirs(os.path.join(out_dir, "seq", region.replace(":", "_")), exist_ok=True)
            with open(os.path.join(out_dir, "seq", region.replace(":", "_"), f"{i}.fa"), "w") as fh:
                write_record(fh, f"{row['sample']}#{row['hap']}#{contig.split('#')[-1]}{'_rc' if strand == '-' else ''}:{a}-{b}",
                             revcomp(seq) if strand == "-" else seq)
    if bed:
        fasta, spans = os.path.join(here, "a.fa"), os.path.join(here, "dup.bed")
        with open(fasta, "w") as fh:
            subprocess.run(["gzip", "-dc", path["a.fa.gz"]], stdout=fh, check=True)
        with open(spans, "w") as fh:
            fh.writelines(f"{c}\t{x}\t{y}\n" for c, x, y in sorted({x[1:] for x in bed}))
        lines = subprocess.run([binary, fasta, spans], check=True, capture_output=True, text=True).stdout.splitlines()
        covered = {}
        for c, x, y in (line.split("\t") for line in lines):
            covered.setdefault(c, []).append((int(x), int(y)))
        covered = {c: merge(v) for c, v in covered.items()}
        for region, c, x, y in bed:
            out[region]["readable"] += sum(max(0, min(y, e) - max(x, s)) for s, e in covered.get(c, []))
    with open(done + ".tmp", "w") as fh:
        json.dump(out, fh)
    os.replace(done + ".tmp", done)
    subprocess.run(["rm", "-rf", here], check=True)


def crossing(rows, results, region):
    """Rows of the people whose two haplotypes both cross."""
    ok = {(r["sample"], r["hap"]): i for i, r in enumerate(rows) if results[i].get(region, {"why": "-"})["why"] is None}
    return [ok[(s, h)] for s, h in sorted(ok) if (s, "1") in ok and (s, "2") in ok]


def summary(win, rows, results):
    out, passes = {}, {}
    for region, window in win["windows"].items():
        if not window:
            out[region] = {"passes": False, "why_not": "GRCh38 has no clear end on one side"}
            continue
        mine = crossing(rows, results, region)
        got = [results[i][region] for i in mine]
        share = [g["readable"] / g["duplicated"] if g["duplicated"] else 1.0 for g in got]
        x = out[region] = {
            "window": f"{window[0]}:{window[1]}-{window[2]}", "people_with_both_haplotypes": len(mine) // 2,
            "haplotypes_that_cross": sum(r.get(region, {"why": "-"})["why"] is None for r in results),
            "why_haplotypes_do_not": dict(Counter(r[region]["why"] for r in results if r[region]["why"])),
            "readable_share": {k: round(f(share), 4) for k, f in (("lowest", min), ("median", statistics.median), ("highest", max))} if share else None,
            "haplotypes_under_the_cutoff": sum(s < CUTOFF for s in share),
            "length_against_grch38": [round(f(g["length"] / g["in_grch38"] for g in got), 3) for f in (min, max)] if got else None}
        x["passes"] = len(mine) >= 2 * PEOPLE and x["readable_share"]["median"] >= CUTOFF
    lists, use = win["lists"], {}
    apart = {r for name, order in lists.items() if name.startswith("draw,") for r in order[:APART]}
    for name, order in lists.items():
        which = name.split(", ")[0]
        n = WANTED[which]
        got = [r for r in order if out[r]["passes"] and (name.startswith("draw,") or r not in apart)][:n]
        use[name] = got + [None] * (n - len(got) if CHECKED[which] else 0)   # None: look at more regions of this group
    return {"schema_version": "1", "rule": {"end": END, "far": FAR, "people": PEOPLE, "of": len(rows) // 2, "cutoff": CUTOFF,
                                            "min_duplication": MIN_DUPLICATION, "checked_per_group": CHECKED},
            "controls": {c: out.pop(c) for c in CONTROLS if c in out}, "regions": out, "use": use}


def study(totals, sizes, without=(), only_random=False):
    use, names = totals["use"], []
    draws = [k for k in use if k.startswith("draw,")]
    if len(sizes) != len(draws):
        raise SystemExit(f"region_people: {len(draws)} groups need {len(draws)} sizes")
    for k, n in zip(draws, sizes):
        got = [r for r in use[k][1:] if r and r not in without][:n]
        if len(got) < n:
            print(f"{k}: only {len(got)} of {n} regions pass", file=sys.stderr)
        names += got
    names += [] if only_random else [r for k, v in use.items() if k not in draws for r in v if r and r not in without]
    span = lambda r: (lambda w: w[2] - w[1])(place(totals["regions"][r]["window"]))  # noqa: E731
    return sorted(set(names), key=lambda r: (-span(r), r))


def read_rows(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for cmd, names in (("windows", "screen ref segdups out"), ("person", "windows ref haps row out_dir"),
                       ("summary", "windows haps out_dir out"), ("input", "windows ref haps out_dir region out"), ("study", "totals")):
        p = sub.add_parser(cmd)
        for n in names.split():
            p.add_argument(n)
        if cmd == "study":
            p.add_argument("sizes", nargs="+", type=int); p.add_argument("--without", nargs="*", default=[]); p.add_argument("--judged"); p.add_argument("--only-random", action="store_true")
        if cmd == "person":
            p.add_argument("--unique-words"); p.add_argument("--tmp", default="/tmp"); p.add_argument("--no-chains", action="store_true")
    a = ap.parse_args(argv)
    if a.cmd == "windows":
        with open(a.screen) as fh:
            got = windows(json.load(fh), a.ref, a.segdups)
        with open(a.out, "w") as fh:
            json.dump(got, fh, indent=1)
        print(f"{len(got['windows'])} windows, {sum(w is None for w in got['windows'].values())} without a clear end")
        return
    if a.cmd == "study":
        with open(a.totals) as fh:
            totals = json.load(fh)
        passes = None
        if a.judged:
            with open(a.judged) as fh:
                passes = {x["region"]: x["passes"] for x in json.load(fh)}
            a.without += [r for r, ok in passes.items() if not ok]
        names = study(totals, a.sizes, a.without, a.only_random)
        if passes is not None and set(names) - set(passes):
            raise SystemExit(f"region_people: not judged yet: {sorted(set(names) - set(passes))}")
        print("\n".join(names))
        return
    with open(a.windows) as fh:
        win = json.load(fh)
    rows = read_rows(a.haps)
    if a.cmd == "person":
        if not a.unique_words and not a.no_chains:
            ap.error("person needs --unique-words, or --no-chains")
        os.makedirs(a.out_dir, exist_ok=True)
        person(win, a.ref, rows, int(a.row), a.out_dir, a.unique_words, a.tmp, not a.no_chains)
        return
    results = []
    for i in range(len(rows)):
        with open(os.path.join(a.out_dir, f"{i}.json")) as fh:
            results.append(json.load(fh))
    if a.cmd == "summary":
        with open(a.out, "w") as fh:
            json.dump(summary(win, rows, results), fh, indent=1)
        return
    import pysam
    from gene_benchmark.locus_pilot import write_record
    chrom, s, e = win["windows"][a.region]
    with open(a.out, "w") as fh, pysam.FastaFile(a.ref) as ref:
        write_record(fh, f"GRCh38#0#{chrom}:{s}-{e}", ref.fetch(chrom, s, e).upper())
        for i in crossing(rows, results, a.region):
            with open(os.path.join(a.out_dir, "seq", a.region.replace(":", "_"), f"{i}.fa")) as one:
                fh.write(one.read())


if __name__ == "__main__":
    main()
