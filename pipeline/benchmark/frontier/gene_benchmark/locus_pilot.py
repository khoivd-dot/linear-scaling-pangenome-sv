#!/usr/bin/env python3
"""The parts of the SMN and CYP2D6 development pilot that locus_pilot.sh cannot do in shell (B07).

    locus_pilot.py check PEOPLE.tsv HAPS.tsv                 refuse tables that would mix panel, thresholds and test people
    locus_pilot.py tables IDS.tsv DIR                        write both tables for people named in IDS.tsv (columns id, role)
    locus_pilot.py setup LOCUS REF.fa SEGDUPS.bed DIR        genes.tsv, controls.fa, convertible.fa, regions.txt, keep.bed
    locus_pilot.py fasta LOCUS HAPS.tsv REF.fa WORK OUT.fa   GRCh38 and each panel haplotype over the locus, as PGGB's input
        [--expect CUTS.tsv]                                  stop if a cut differs from this earlier run's
    locus_pilot.py rules DIR                                 one JSON per candidate rule for the readout
    locus_pilot.py count GENOME.fa OUT_DIR WANTED... --keep keep.bed [keep.bed ...]
        which wanted k-mers occur in the genome outside the locus and its control windows (job 8)
    locus_pilot.py same A.gfa B.gfa OUT.json                 are two graph builds the same file?
    locus_pilot.py totals DIR OUT.json                       counts over people from the readouts' matched.json files
    locus_pilot.py panels LOCUS OUTCOMES_DIR OUT.json        counts of every panel, and whether copies without a name keep
        their veto over the k-mers that mark a gene (docs/frontier/FRONTIER_GENE_ARMS.md)
    locus_pilot.py unknown IN.fa EXPORTS.json GENES.tsv OUT.json
        how much of the panel's gene copies each arm leaves open (docs/frontier/FRONTIER_GENE_PILOT_GATE.md)

PEOPLE.tsv: sample, family_cluster, partition, role, reads. role is panel, thresholds or test; partition is panel or
development. The thresholds people choose the readout's thresholds and are never scored; test people are scored with the
thresholds the others chose. reads is a CRAM or BAM of whole-genome reads on GRCh38, empty for the panel.
HAPS.tsv: locus, sample, hap, contig, start, end, url, for the panel only: an assembly (bgzipped FASTA), the contig that
crosses the locus and where the gene copies lie on it (0-based). A haplotype that does not reach both ends of the locus
stops the run; it is not left out quietly.
Both tables name people: keep them, WORK and every per-person output out of the repository. PILOT_LOCI may name a JSON
file that replaces LOCI, for tests on invented sequence.
"""
import argparse
import collections
import concurrent.futures
import csv
import functools
import glob
import hashlib
import itertools
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, ".."), os.path.join(HERE, "..", "..", "..", "..")]
from gene_benchmark import arms, copy_evidence, schema  # noqa: E402
from pathwalk_call import revcomp  # noqa: E402
from pipeline.prepare.project_chunks import write_record  # noqa: E402

LOCI = {
    # the whole duplicated block (69,533,889-71,009,585) and the next one, with unique sequence at both ends: tier4 r5
    "SMN": {"chrom": "chr5", "start": 69_400_000, "end": 71_500_000,
            "genes": {"SMN1": [70_925_086, 70_953_015, "+"], "SMN2": [70_049_668, 70_077_595, "+"]},
            "convertible": {"SMN1": 70_951_945}},   # c.840 in exon 7: conversion moves it between the genes
    # cyp2d6_locus.json
    "CYP2D6": {"chrom": "chr22", "start": 42_080_000, "end": 42_200_000,
               "genes": {"CYP2D6": [42_126_498, 42_130_810, "-"], "CYP2D7": [42_139_575, 42_144_483, "-"]},
               "convertible": {}},
}
if os.environ.get("PILOT_LOCI"):
    with open(os.environ["PILOT_LOCI"]) as _fh:
        LOCI = json.load(_fh)
HAPS_COLUMNS = ("locus", "sample", "hap", "contig", "start", "end", "url")
AROUND_BP = 5_000_000         # of the contig, on each side of the gene copies: a whole chromosome is slow to fetch and to align
ALIGN_SECONDS = 1_800         # for one haplotype
END_BP = 45_000               # of the locus at each end, at most a quarter of it; GRCh38 has both pieces only once
MIN_END_BP = 10_000           # shortest alignment that places an end
RIVAL = 0.9                   # a second place with this share of the best one's matching bases makes an end unclear
CUT_TOLERANCE = 100           # bp by which a cut may differ from an earlier run's
EDGE_BP = 2_000               # an assembly must align to within this distance of both ends of the locus
CONTROLS, CONTROL_BP, CONTROL_STEP = 5, 10_000, 1_000_000
K = (31, 51, 71)              # candidate k-mer lengths, for reads of about 150 bases
MOLECULES = (2, 3, 4)         # candidate minimum numbers of molecules
FIXED = {"max_conflict": 0.1, "marker_share": 0.9, "min_ref_molecules": 5, "max_copy_gap": 0.25, "min_markers": 50}


def table(path, columns):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows or not set(columns) <= set(rows[0]):
        raise SystemExit(f"FATAL: {path} needs the columns {', '.join(columns)}")
    return rows


def check(people, haps):
    """Problems with the two input tables, without naming anyone."""
    bad = []
    count = collections.Counter(p["sample"] for p in people)
    if max(count.values()) > 1:
        bad.append("a person is in the table twice")
    role = {p["sample"]: p["role"] for p in people}
    fams = collections.defaultdict(set)
    for p in people:
        if p["role"] not in ("panel", "thresholds", "test"):
            bad.append(f"unknown role {p['role']!r}")
        if p["partition"] != ("panel" if p["role"] == "panel" else "development"):
            bad.append("partition and role disagree")
        if not p["family_cluster"]:
            bad.append("a person has no family")
        if p["role"] != "panel" and not p["reads"]:
            bad.append("a thresholds or test person has no reads")
        fams[p["family_cluster"]].add(p["role"])
    if any(len(r) > 1 for r in fams.values()):
        bad.append("a family is in more than one role")
    if not {"panel", "thresholds", "test"} <= set(role.values()):
        bad.append("a role has nobody")
    for locus in {h["locus"] for h in haps} | set(LOCI):
        here = sorted((h["sample"], h["hap"]) for h in haps if h["locus"] == locus)
        if locus not in LOCI:
            bad.append(f"unknown locus {locus!r}")
        elif here != sorted((s, h) for s, r in role.items() if r == "panel" for h in "12"):
            bad.append(f"{locus}: the haplotypes are not two for each panel person and nobody else")
    return sorted(set(bad))


def tables(ids, out_dir):
    """PEOPLE.tsv and HAPS.tsv from public indexes: HPRC release 2 assemblies and their gene annotation, 1000 Genomes
    30x CRAMs and the 1000 Genomes pedigree. Only counts are printed."""
    import gzip
    import io
    import urllib.parse
    import select_realistic2 as g1k
    from gene_benchmark import anchors
    people = table(ids, ("id", "role"))
    crams = g1k.crams()
    fam = {r["Individual ID"]: r["Family ID"] for r in csv.DictReader(g1k.get(g1k.PED).splitlines(), delimiter="\t")}
    want = {"genes": anchors.FILES["genes"], "fasta": (anchors.ASSEMBLY, r"_@_hprc_r2_v1\.0\.1\.fa\.gz")}

    def contigs(job):
        sample, hap = job
        keys = anchors.find(sample, hap, want)
        if None in keys.values():
            raise SystemExit("FATAL: a panel person lacks an assembly or its annotation")
        with gzip.open(io.BytesIO(anchors.get(anchors.BUCKET + urllib.parse.quote(keys["genes"])))) as raw:
            genes = anchors.read_genes(io.TextIOWrapper(raw))
        out = []
        for locus, names in anchors.GENES.items():
            copies = [x for g in names for x in genes.get(g, [])]
            on = {c for c, _, _ in copies}
            if len(on) != 1:
                raise SystemExit(f"FATAL: a panel haplotype has its {locus} copies on {len(on)} contigs")
            out.append((locus, sample, hap, on.pop(), min(a for _, a, _ in copies), max(b for _, _, b in copies), anchors.BUCKET + keys["fasta"]))
        return out

    with concurrent.futures.ThreadPoolExecutor(8) as pool:
        haps = [x for got in pool.map(contigs, [(p["id"], h) for p in people if p["role"] == "panel" for h in (1, 2)]) for x in got]
    rows = [(p["id"], fam.get(p["id"], "unlisted_" + p["id"]), "panel" if p["role"] == "panel" else "development", p["role"],
             "" if p["role"] == "panel" else crams.get(p["id"], "")) for p in people]
    os.makedirs(out_dir, exist_ok=True)
    for name, head, body in (("people.tsv", "sample family_cluster partition role reads", rows),
                             ("haps.tsv", " ".join(HAPS_COLUMNS), sorted(haps))):
        with open(os.path.join(out_dir, name), "w") as fh:
            fh.writelines("\t".join(map(str, r)) + "\n" for r in [head.split(), *body])
    print(f"{len(rows)} people, {len(haps)} haplotypes, {sum(r[1].startswith('unlisted_') for r in rows)} people not in the pedigree")


def fetch(url, contig, start, end, tries=4):
    """(full name, length, start, sequence) of one contig around [start, end), of a bgzipped assembly, local or remote."""
    import pysam
    for t in range(tries):
        try:
            with pysam.FastaFile(url) as f:
                name = [n for n in f.references if n == contig or n.endswith("#" + contig)]
                if len(name) != 1:
                    raise SystemExit("FATAL: a contig of HAPS.tsv is not in its assembly exactly once")
                n = f.get_reference_length(name[0])
                start, end = max(0, start - AROUND_BP), min(n, end + AROUND_BP)
                return name[0], n, start, f.fetch(name[0], start, end).upper()
        except (OSError, ValueError):
            if t == tries - 1:
                raise
            time.sleep(15 * (t + 1))


def end_length(size):
    return min(END_BP, size // 4)


def write_ends(path, R):
    """The two ends of the locus, which place a haplotype. What lies between them may be inverted, deleted or repeated."""
    n = end_length(len(R))
    with open(path, "w") as fh:
        write_record(fh, "left", R[:n])
        write_record(fh, "right", R[-n:])


def ends(paf, size):
    """(start, end, strand) of the stretch of a contig between the two ends of the locus, on the locus's strand; a reason
    when there is none. paf: write_ends() aligned to the contig; size: length of the locus in GRCh38.

    An end counts as placed when one alignment of it reaches the locus's outer edge and no other that does so has nearly
    as many matching bases."""
    at, n = {"left": [], "right": []}, 0
    with open(paf) as fh:
        for f in (line.split("\t") for line in fh):
            n, (qlen, qs, qe, ts, te, match) = int(f[6]), (int(f[i]) for i in (1, 2, 3, 7, 8, 9))
            outer = qs if (f[0] == "left") else qlen - qe
            if qe - qs >= MIN_END_BP and outer <= EDGE_BP:
                at[f[0]].append((match, ts, te, f[4]))
    for side, found in at.items():
        found.sort(reverse=True)
        if not found:
            return f"the {side} end of the locus is not on the contig"
        if len(found) > 1 and found[1][0] >= RIVAL * found[0][0]:
            return f"the {side} end of the locus is on the contig more than once"
    (_, ls, le, strand), (_, rs, re, other) = at["left"][0], at["right"][0]
    if strand != other:
        return "the two ends of the locus lie on different strands"
    a, b = (ls, re) if strand == "+" else (n - le, n - rs)
    if not size / 2 <= b - a <= size * 2:
        return f"the ends lie {b - a} bp apart, {size} in GRCh38"
    return a, b, strand


def one_hap(locus, ends_fa, size, work, row):
    """(record name, sequence) of one haplotype over the locus, on GRCh38's strand; None with a reason when it fails."""
    prefix = f"{row['sample']}#{row['hap']}"
    name, length, off, seq = fetch(row["url"], row["contig"], int(row["start"]), int(row["end"]))
    base = os.path.join(work, f"{locus}.{prefix.replace('#', '_')}")
    with open(base + ".fa", "w") as fh:
        write_record(fh, name, seq)
    with open(base + ".paf", "w") as fh:
        subprocess.run(["minimap2", "-x", "asm5", "-c", "--eqx", "-t", "2", base + ".fa", ends_fa], stdout=fh, check=True,
                       stderr=subprocess.DEVNULL, timeout=ALIGN_SECONDS)
    os.remove(base + ".fa")
    cut = ends(base + ".paf", size)
    if isinstance(cut, str):
        return None, cut
    a, b, strand = cut
    if strand == "-":
        seq = revcomp(seq)
        name += "_rc"
        off = length - off - len(seq)
    return f"{name if name.count('#') >= 2 else prefix + '#' + name}:{a + off}-{b + off}", seq[a:b]


def fasta(locus, haps_tsv, ref_fa, work, out, expect=None):
    """expect: a table (locus, sample, hap, start, end) of cuts from an earlier run, on the contigs' own
    strand; a different cut, or one on the other strand, stops the run."""
    import pysam
    x = LOCI[locus]
    os.makedirs(work, exist_ok=True)
    with pysam.FastaFile(ref_fa) as f:
        R = f.fetch(x["chrom"], x["start"], x["end"]).upper()
    ref_name, ends_fa = f"GRCh38#0#{x['chrom']}:{x['start']}-{x['end']}", os.path.join(work, f"{locus}.ends.fa")
    write_ends(ends_fa, R)
    rows = [r for r in table(haps_tsv, HAPS_COLUMNS) if r["locus"] == locus]
    rows.sort(key=lambda r: (r["sample"], r["hap"]))
    with concurrent.futures.ProcessPoolExecutor(max(1, (os.cpu_count() or 2) // 2)) as ex:
        got = list(ex.map(functools.partial(one_hap, locus, ends_fa, len(R), work), rows))
    failed = [f"haplotype {i + 1}: {why}" for i, (name, why) in enumerate(got) if name is None]
    if failed:
        raise SystemExit(f"FATAL: {locus}: {len(failed)} of {len(rows)} haplotypes do not cross the locus\n" + "\n".join(failed))
    if expect:
        was = {(e["sample"], e["hap"]): (int(e["start"]), int(e["end"])) for e in table(expect, ("locus", "sample", "hap", "start", "end"))
               if e["locus"] == locus}
        moved = []
        for i, (r, (name, _)) in enumerate(zip(rows, got)):
            a, b = map(int, name.rsplit(":", 1)[1].split("-"))
            x, y = was.get((r["sample"], r["hap"]), (-1, -1))
            if x < 0 or "_rc:" in name or max(abs(a - x), abs(b - y)) > CUT_TOLERANCE:
                moved.append(f"haplotype {i + 1}: " + ("not in the earlier run" if x < 0 else "other strand" if "_rc:" in name else f"{a - x:+d} and {b - y:+d} bp"))
        if moved:
            raise SystemExit(f"FATAL: {locus}: {len(moved)} of {len(rows)} cuts differ from the earlier run\n" + "\n".join(moved))
        print(f"{locus}: all {len(rows)} cuts are within {CUT_TOLERANCE} bp of the earlier run's")
    with open(out + ".tmp", "w") as fh:
        write_record(fh, ref_name, R)
        for name, seq in got:
            write_record(fh, name, seq)
    os.rename(out + ".tmp", out)
    n = [len(s) for _, s in got]
    print(f"{locus}: {len(got)} haplotypes, {min(n)}-{max(n)} bp, {sum(s.count('N') for _, s in got)} N")


def control_windows(length, start, end, segdups):
    """Windows of CONTROL_BP at least CONTROL_STEP from the locus and from each other, outside segmental duplications."""
    out = []
    for i in itertools.count(1):
        a, b = start - i * CONTROL_STEP - CONTROL_BP, end + i * CONTROL_STEP
        if a < 0 and b + CONTROL_BP > length:
            raise SystemExit("FATAL: the chromosome has too few control windows")
        for w in (a, b):
            if 0 <= w <= length - CONTROL_BP and not any(s < w + CONTROL_BP and w < e for s, e in segdups):
                out.append((w, w + CONTROL_BP))
                if len(out) == CONTROLS:
                    return sorted(out)


def setup(locus, ref_fa, segdups_bed, out_dir):
    import pysam
    x = LOCI[locus]
    chrom, start, end = x["chrom"], x["start"], x["end"]
    os.makedirs(out_dir, exist_ok=True)
    path = functools.partial(os.path.join, out_dir)
    with open(segdups_bed) as fh:
        sd = [(int(f[1]), int(f[2])) for f in map(str.split, fh) if f and f[0] == chrom]
    with pysam.FastaFile(ref_fa) as f:
        R = f.fetch(chrom, start, end).upper()
        n = end_length(end - start)
        if any(s < b and a < e for a, b in ((start, start + n), (end - n, end)) for s, e in sd):
            raise SystemExit(f"FATAL: an end of {locus} overlaps a segmental duplication, so it cannot place a haplotype")
        windows = control_windows(f.get_reference_length(chrom), start, end, sd)
        controls = [f.fetch(chrom, a, b).upper() for a, b in windows]
        alts = [c for c in f.references if c.startswith(chrom + "_") and c.endswith("_alt")]
    genes = [copy_evidence.Gene(g, a - start, b - start, s) for g, (a, b, s) in x["genes"].items()]
    with open(path("genes.tsv"), "w") as fh:
        fh.writelines(f"{g}\t{chrom}\t{a}\t{b}\t{s}\n" for g, (a, b, s) in x["genes"].items())
    with open(path("controls.fa"), "w") as fh:
        for (a, b), s in zip(windows, controls):
            write_record(fh, f"{chrom}:{a}-{b}", s)
    n = max(K) - 1   # every k-mer that holds the base, in each gene as GRCh38 has it
    with open(path("convertible.fa"), "w") as fh:
        for name, pos in x["convertible"].items():
            g = next(g for g in genes if g.name == name)
            at = [pos - start] + [copy_evidence.lift_table(R, g, o)[pos - start][0] for o in genes if o != g]
            for i, p in enumerate(at):
                write_record(fh, f"{name}_{pos}_{i}", R[p - n:p + n + 1])
    with open(path("keep.bed"), "w") as fh:
        fh.writelines(f"{chrom}\t{a}\t{b}\n" for a, b in [(start, end), *windows])
    with open(path("regions.txt"), "w") as fh:   # the reads to take: the locus, the controls and the chromosome's alts
        fh.writelines(f"{chrom}:{a + 1}-{b}\n" for a, b in [(start, end), *windows])
        fh.writelines(a + "\n" for a in alts)


def rules(out_dir):
    os.makedirs(out_dir, exist_ok=True)
    for k, m in itertools.product(K, MOLECULES):
        rule = dict(FIXED, k=k, min_molecules=m)
        copy_evidence.Rule(**rule)
        with open(os.path.join(out_dir, f"k{k}m{m}.json"), "w") as fh:
            json.dump(rule, fh)


def found_on(genome, keep, want, contig):
    """{k: wanted k-mers on one contig, outside the kept intervals}; want: {k: both strands of every wanted k-mer}."""
    import pysam
    with pysam.FastaFile(genome) as f:
        s = f.fetch(contig).upper()
    for c, a, b in keep:
        if c == contig:
            s = s[:a] + "N" * (b - a) + s[b:]
    return {k: {x for i in range(len(s) - k + 1) if (x := s[i:i + k]) in w} for k, w in want.items()}


def count(genome, out_dir, wanted, keep_beds):
    """Alternate loci and HLA alleles are left out: they are other versions of a place, not other places."""
    import pysam
    want = collections.defaultdict(set)
    for path in wanted:
        with open(path) as fh:
            for x in fh.read().split():
                want[len(x)] |= {x, revcomp(x)}
    keep = []
    for path in keep_beds:
        with open(path) as fh:
            keep += [(c, int(a), int(b)) for c, a, b in map(str.split, fh)]
    with pysam.FastaFile(genome) as f:
        contigs = sorted((c for c in f.references if not c.endswith("_alt") and not c.startswith("HLA")),
                         key=f.get_reference_length, reverse=True)
        bp = sum(map(f.get_reference_length, contigs))
    found = collections.defaultdict(set)
    with concurrent.futures.ProcessPoolExecutor() as ex:
        for got in ex.map(functools.partial(found_on, genome, keep, dict(want)), contigs):
            for k, v in got.items():
                found[k] |= {min(x, revcomp(x)) for x in v}
    os.makedirs(out_dir, exist_ok=True)
    res = {"genome_sha256": digest(genome), "contigs": len(contigs), "bp": bp, "left_out": "contigs named *_alt or HLA*",
           "kept_intervals": len(keep), "k": {}}
    for k in sorted(want):
        with open(os.path.join(out_dir, f"found.k{k}.txt"), "w") as fh:
            fh.writelines(x + "\n" for x in sorted(found[k]))
        res["k"][k] = {"wanted": len({min(x, revcomp(x)) for x in want[k]}), "found_elsewhere": len(found[k])}
    with open(os.path.join(out_dir, "count.json"), "w") as fh:
        json.dump(res, fh, indent=1)


def digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def totals(root, out):
    """Sums over people, so that no person's calls or copy counts leave the private folder."""
    res = {}
    for path in sorted(glob.glob(os.path.join(root, "*", "*", "*", "matched.json"))):   # build / rule / person
        build, rule = path.split(os.sep)[-4:-2]
        with open(path) as fh:
            m = json.load(fh)
        for arm, r in m["readout"].items():
            t = res.setdefault(f"{build}/{rule}", {}).setdefault(arm, {"people": 0, "panel": r["panel"],
                                                                        "reasons": collections.Counter(), "rule_sha256": r["rule_sha256"]})
            if t["panel"] != r["panel"] or t["rule_sha256"] != r["rule_sha256"]:
                raise SystemExit("FATAL: people were read with different panels or rules")
            t["people"] += 1
            t["reasons"].update(r["reasons"])
            for x in {"changes_placed_only_with_markers_an_unnamed_copy_has"} & set(r):
                t[x] = t.get(x, 0) + r[x]
    with open(out, "w") as fh:
        json.dump({"schema_version": schema.SCHEMA_VERSION, "unit": "variant families, summed over people", "readouts": res}, fh, indent=1)


def panels(locus, root, out):
    """The panel counts of `arms.py outcomes` over builds and rules, and the rule for copies without a name, set before the
    counts existed: they keep their veto unless it leaves a gene of any plus arm fewer than half of its marking k-mers."""
    res, lowest = {}, None
    for path in sorted(glob.glob(os.path.join(root, f"{locus}[12].*.json"))):
        with open(path) as fh:
            res[os.path.basename(path)[:-5]] = {a: x["panel"] for a, x in json.load(fh)["arms"].items()}
    if len(res) != 2 * len(K) * len(MOLECULES):
        raise SystemExit(f"FATAL: {len(res)} panel files for {locus}, not {2 * len(K) * len(MOLECULES)}")
    for name, x in res.items():
        for arm in sorted(set(x) - {"D"}):
            for g, n in x[arm]["kmers_that_mark_without_the_veto"].items():
                share = x[arm]["kmers_that_mark"][g] / n if n else None   # no marker either way: nothing for a veto to take
                if share is not None and (lowest is None or share < lowest[0]):
                    lowest = (round(share, 4), name, arm, g)
    with open(out, "w") as fh:
        json.dump({"schema_version": schema.SCHEMA_VERSION, "lowest_share_of_markers_kept": lowest,
                   "unnamed_copies_keep_their_veto": lowest is None or lowest[0] >= 0.5, "panels": res}, fh, indent=1)


def joined(sites, spans):
    """Unknown record sites of one haplotype, joined over what lies between two that follow each other in the VCF.
    sites: every record of the export as (start, end), sorted; spans: those that are unknown on this haplotype."""
    out, run = [], None
    for a, b in sites:
        if (a, b) not in spans:
            run = None
        elif run:
            run[1] = max(run[1], b)
        else:
            run = [a, b]; out.append(run)
    return [tuple(x) for x in out]


def unknown(source, exports_json, genes_tsv, out):
    """Per arm, the share of the panel's gene copies that the readout treats as unknown: unknown bases of partly unknown
    copies plus the full length of dropped ones, over haplotypes times gene length. It depends on the exports alone, so it
    is the same for everybody read with them. An arm without a coverage file marks only its records, so "joined" also
    counts the bases between neighbouring records that are both unknown. Totals over the panel, nobody is named."""
    bad, _, ex, cov = arms.matched(source, exports_json, None)
    if bad:
        raise SystemExit(f"FATAL: the arms are not matched: {bad}")
    chrom, start, R, _ = arms.split_source(arms.read_fasta(source), None)
    genes = arms.read_genes(genes_tsv, chrom, start, len(R))
    with open(exports_json) as fh:
        meta = json.load(fh)["arms"]
    size = lambda spans: sum(b - a for a, b in spans)  # noqa: E731
    res = {}
    for arm, haps in ex.items():
        with open(os.path.join(os.path.dirname(os.path.abspath(exports_json)), meta[arm]["vcf"])) as fh:
            sites = sorted((int(f[1]) - 1 - start, int(f[1]) - 1 - start + len(f[3])) for f in (x.split("\t", 4) for x in fh if x[0] != "#"))
        t = res[arm] = {"genes": {}}
        for g in genes:
            n = t["genes"][g.name] = collections.Counter(copies=0, copies_dropped=0, copies_partly_unknown=0, bp=0, unknown_bp=0, joined_unknown_bp=0)
            for hap, x in haps.items():
                spans = None if cov[arm] is None else cov[arm].get(hap, [])
                gaps = copy_evidence.unknown_spans(g, x, spans)
                silent = {y[:2] for f in ("missing", "unphased", "unusable") for y in x[f]}
                more = dict(x, missing=x["missing"] + joined(sites, silent))
                whole = gaps == [[g.start, g.end]]
                n.update(copies=1, copies_dropped=whole, copies_partly_unknown=bool(gaps) and not whole, bp=g.end - g.start,
                         unknown_bp=size(gaps), joined_unknown_bp=size(copy_evidence.unknown_spans(g, more, spans)))
        for k in ("unknown", "joined_unknown"):
            t[k + "_share"] = round(sum(n[k + "_bp"] for n in t["genes"].values()) / sum(n["bp"] for n in t["genes"].values()), 5)
    with open(out, "w") as fh:
        json.dump({"schema_version": schema.SCHEMA_VERSION, "unit": "panel haplotypes times gene copies on GRCh38", "arms": res}, fh, indent=1)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for cmd, args in (("check", "people haps"), ("tables", "ids out"), ("setup", "locus ref segdups out"), ("fasta", "locus haps ref work out"),
                      ("rules", "out"), ("same", "a b out"), ("totals", "root out"), ("panels", "locus root out"),
                      ("unknown", "source exports genes out")):
        p = sub.add_parser(cmd)
        for x in args.split():
            p.add_argument(x, **({"choices": sorted(LOCI)} if x == "locus" else {}))
    sub.choices["fasta"].add_argument("--expect")
    p = sub.add_parser("count"); p.add_argument("genome"); p.add_argument("out"); p.add_argument("wanted", nargs="+")
    p.add_argument("--keep", nargs="+", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "check":
        bad = check(table(a.people, ("sample", "family_cluster", "partition", "role", "reads")),
                    table(a.haps, HAPS_COLUMNS))
        if bad:
            raise SystemExit("FATAL: " + "; ".join(bad))
    elif a.cmd == "tables":
        tables(a.ids, a.out)
    elif a.cmd == "setup":
        setup(a.locus, a.ref, a.segdups, a.out)
    elif a.cmd == "fasta":
        fasta(a.locus, a.haps, a.ref, a.work, a.out, a.expect)
    elif a.cmd == "unknown":
        unknown(a.source, a.exports, a.genes, a.out)
    elif a.cmd == "rules":
        rules(a.out)
    elif a.cmd == "count":
        count(a.genome, a.out, a.wanted, a.keep)
    elif a.cmd == "panels":
        panels(a.locus, a.root, a.out)
    elif a.cmd == "totals":
        totals(a.root, a.out)
    else:
        x, y = digest(a.a), digest(a.b)
        with open(a.out, "w") as fh:
            json.dump({"identical": x == y, "sha256": [x, y]}, fh)


if __name__ == "__main__":
    main()
