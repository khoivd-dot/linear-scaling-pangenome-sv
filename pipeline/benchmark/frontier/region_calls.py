#!/usr/bin/env python3
"""One spelling for every panel arm of the duplicated-regions study (docs/frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md).

    region_calls.py score WORK REGION SEGDUPS.bed OUT_DIR --rtg RTG [--truth truth/r] [--arms A,B]
        PanGenie's genotypes -> the two sequences they say the person has -> variants, all read off in one way -> rtg vcfeval.
        OUT_DIR/table.tsv: a row per person and arm for region_score.py. It names people and stays private.
        OUT_DIR/score.json: totals, also by size of the change; from 50 bases up with a tolerant rule beside vcfeval. An arm without a genotype file counts as failed,
        unless --not-built names it: then the region has no such panel, and its rows say so.
    region_calls.py people WORK REGION SEGDUPS.bed OUT.json --rtg RTG [--truth truth/r]
        Before any call: how many people have enough truth records in the region, and how much of its duplicated sequence can be judged. Totals only.
    region_calls.py check WORK REGION SEGDUPS.bed OUT.json --rtg RTG [--truth truth/r] [--arms A,B] [--own truth/w]
        The same route with the truth's own sequence in every bubble that the arm's panel has, in place of PanGenie's choice.
        --own also scores a second truth, made with the truth command, against the first, for the people who have it. Totals only.
    region_calls.py truth REGION.fa OUT_PREFIX HAP.fa...
        The truth from a haplotype's own sequence of the window (region_people.py person), for people without a published
        alignment: OUT_PREFIX_SAMPLE_HAP.vcf and .bed, as tier3/truth_calls.py writes them.

WORK holds region.fa (first record GRCh38#0#CHROM:START-END), ref.fa and sdf (the chromosome with N outside the window),
panels/ARM.vcf (heldout.py bubbles), geno/PERSON_ARM.vcf, and truth/r_PERSON_HAP.vcf and .bed.

A genotype does not say which alleles lie on one chromosome, so the first allele of every bubble goes on the first sequence.
vcfeval ignores the phase as well. Each sequence is aligned to the window with minimap2's asm5 settings, as the truth's
contigs were with Winnowmap, and tier3/truth_calls.py reads the variants off both. The variants have to give back the
sequence, checked in the smallest groups that can be told apart. Where a group does not, or no alignment covers a bubble in
one piece, the bubble's own allele is used, and that is counted.
"""
import argparse
import glob
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import time
from collections import Counter, namedtuple
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "tier3")]
import realistic  # noqa: E402
import region_score  # noqa: E402
from gene_benchmark.match import SV_MIN, SV_RULE, one_to_one, similar  # noqa: E402
from heldout import read_vcf, trim  # noqa: E402

ARMS = ("standard", "standard_keep", "pathwalk", "pathwalk_exact", "mc")
COUNTS = ("tp_base", "fn", "tp_call", "fp")
LEAST_F1, MOST_APART = 99.5, 0.5   # the check's rule, written before any read was opened
LONGEST = 1_000    # vcfeval ignores records with a longer allele (its --max-length)
LEAST_JUDGED = 0.5   # a region needs this share of its duplicated bases judged, on average over the people who count
Hit = namedtuple("Hit", "query_sequence reference_start reference_end cigartuples query_alignment_length mapping_quality")


# ---------------------------------------------------------------- sequences and variants
def apply(R, edits):
    """R with edits (start, end, bases) put in; None if two of them touch the same bases."""
    parts, at = [], 0
    for s, e, b in sorted(edits):
        if s < at:
            return None
        parts += [R[at:s], b]
        at = e
    return "".join(parts) + R[at:]


def record(R, s, e, b):
    """The edit as (position from 0, REF, ALT), with the base before it where one side would be empty."""
    if s == e or not b:
        s -= 1
        b = R[s] + b
    return s, R[s:e], b


def align(R, seq):
    """seq on R, as the objects that tier3/truth_calls.py reads."""
    import mappy
    out = []
    for h in mappy.Aligner(seq=R, preset="asm5").map(seq):
        if h.is_primary:
            q = seq if h.strand > 0 else mappy.revcomp(seq)
            a = h.q_st if h.strand > 0 else len(seq) - h.q_en
            out.append(Hit(q[a:a + h.q_en - h.q_st], h.r_st, h.r_en, tuple((op, n) for n, op in h.cigar), h.q_en - h.q_st, h.mapq))
    return out


def read_off(R, alns, least=50_000, mapq=5):
    """(stretches of R under one long alignment, the variants in each), by the truth's own rules."""
    import truth_calls
    spans = truth_calls.callable_intervals(alns, 0, len(R), 10_000, least, mapq)
    return [(s, e, set(truth_calls.calls(a, R, s, e))) for s, e, a in spans]


def agreed(R, mine, found, reach=5_000):
    """[(records, edits)]: the smallest groups in which what is read off says what the genotypes say. At the end of an alignment one
    change can lie on different sides of it in the two spellings. Only its group then keeps the genotypes' spelling."""
    every = sorted([(*x, None) for x in mine] + [(*trim(*r), r) for r in found], key=lambda x: x[:2])
    groups, end = [], None
    for x in every:
        if end is None or x[0] > end:   # at least one base that neither spelling touches
            groups.append([])
        groups[-1].append(x)
        end = max(x[1], end or 0)
    out, i = [], 0
    while i < len(groups):
        first, both, j = groups[i][0][0], [], i
        while j < len(groups) and groups[j][0][0] <= first + reach:
            both, j = both + groups[j], j + 1
            last = max(x[1] for x in both)
            a, b = (apply(R[first:last], [(s - first, e - first, x) for s, e, x, r in both if (r is None) == k]) for k in (True, False))
            if a is not None and a == b:
                out.append(({r for *_, r in both if r}, {(s, e, x) for s, e, x, r in both if r is None}))
                i = j
                break
        else:
            i += 1
    return out


def spell(R, edits, n, aligner=align, own=None):
    """{(position, REF, ALT)} on R of the sequence that the edits make; n counts the edits that kept their own spelling, and the set own takes them."""
    edits = [x for x in (trim(s, R[s:e], b) for s, e, b in edits) if x[0] < x[1] or x[2]]
    seq = apply(R, edits)
    if seq is None:
        raise SystemExit("FATAL: two bubbles overlap")
    left, out = set(edits), set()
    # the truth also asks for 50 kb, to trust the place of a contig; here the place is known and checked
    for s, e, found in read_off(R, aligner(R, seq), 0, 0) if edits else []:
        mine = {x for x in edits if s < x[0] and x[1] < e}
        cut = [x for x in edits if x not in mine and x[0] <= e and s <= x[1]]
        found = {r for r in found if not any(r[0] <= b and a <= r[0] + len(r[1]) for a, b, _ in cut)}
        for a, b in agreed(R, mine, found):
            out |= a
            left -= b
    n["edits"] += len(edits)
    n["edits_in_own_spelling"] += len(left)
    kept = {record(R, *x) for x in left}
    out |= kept
    if own is not None:
        own |= kept
    if apply(R, [trim(*r) for r in out]) != seq:
        raise SystemExit("FATAL: the new spelling does not give the genotypes' sequence")
    return out


def chosen(path, start, n):
    """PanGenie's genotypes as the edits of two sequences; a bubble without a full genotype stays GRCh38, so it counts as missed."""
    haps = [], []
    for _, p, ref, alts, gts in read_vcf(path):
        (g,) = gts.values()
        n["bubbles"] += 1
        if len(g) != 2 or None in g:
            n["bubbles_without_a_genotype"] += 1
            continue
        for hap, k in zip(haps, g):
            if k:
                hap.append((p - start, p - start + len(ref), alts[k - 1]))
    return haps


def bubble_spans(path, start):
    return [(p - start, p - start + len(ref)) for _, p, ref, _, _ in read_vcf(path)]


def diploid(chrom, start, h1, h2):
    """VCF lines of two sets of variants. Two variants of one haplotype can share position and REF, such as a changed base and
    an insertion behind it; both are kept."""
    lines = []
    for p, ref in sorted({r[:2] for r in h1 | h2}):
        a, b = ({r[2] for r in h if r[:2] == (p, ref)} for h in (h1, h2))
        both, a, b = a & b, sorted(a - b), sorted(b - a)
        gts = [(x, "1|1") for x in sorted(both)] + [(f"{x},{y}", "1|2") for x, y in zip(a, b)]
        k = min(len(a), len(b))
        gts += [(x, "1|0") for x in a[k:]] + [(x, "0|1") for x in b[k:]]
        lines += [f"{chrom}\t{start + p + 1}\t.\t{ref}\t{x}\t60\tPASS\t.\tGT\t{g}\n" for x, g in gts]
    return lines


# ---------------------------------------------------------------- large changes, by the tolerant rule
JOIN = 50   # unchanged bases between two pieces of one kind on one haplotype that count as one change
Event = namedtuple("Event", "start end kind size bases")   # bases: the longer allele


def size_class(n):
    return "50 bases to 1 kb" if n < 1_000 else "1 to 10 kb" if n <= 10_000 else "over 10 kb"


def events(R, haps, least):
    """Insertions and deletions of `least` bases or more, once for every haplotype that has them, after joining pieces."""
    out = []
    for hap in haps:
        pieces = []
        for s, e, b in sorted(trim(*r) for r in hap):
            kind = "deletion" if e - s > len(b) else "insertion" if len(b) > e - s else None
            if kind and pieces and pieces[-1][3] == kind and s - pieces[-1][1] <= JOIN:
                a, at, old, _ = pieces[-1]
                pieces[-1] = [a, e, old + R[at:s] + b, kind]
            elif kind:
                pieces.append([s, e, b, kind])
        for s, e, b, kind in pieces:
            n = abs(e - s - len(b))
            if n >= least:
                out.append(Event(s, e, kind, n, b if kind == "insertion" else R[s:e]))
    return out


def same_event(a, b):
    """The distance of two events that are one by the project's tolerant rule, else None."""
    far = max(abs(a.start - b.start), abs(a.end - b.end))
    if a.kind != b.kind or far > SV_RULE["refdist"] or min(a.size, b.size) < SV_RULE["pctsize"] * max(a.size, b.size):
        return None
    return far if similar(a.bases, b.bases, SV_RULE["pctseq"]) else None


def label(R, x):
    """Insertions that repeat the sequence beside them are listed as duplications."""
    n = len(x.bases)
    beside = (R[max(0, x.start - n):x.start], R[x.end:x.end + n])
    return "duplication" if x.kind == "insertion" and any(similar(x.bases, y, SV_RULE["pctseq"]) for y in beside) else x.kind


def large(R, truth, calls, zone):
    """Counter over ("truth" or "calls", size, kind, matched). zone says which events count; the others can still be a match,
    and so can those a little under 50 bases, so that a change of 52 bases called as 48 is not missed and no false call."""
    least = int(SV_MIN * SV_RULE["pctsize"])
    t, c = events(R, truth, least), events(R, calls, least)
    pairs = one_to_one([(d, i, j) for i, x in enumerate(t) for j, y in enumerate(c) for d in [same_event(x, y)] if d is not None])
    out = Counter()
    for side, rows, hit in (("truth", t, {i for i, _ in pairs}), ("calls", c, {j for _, j in pairs})):
        out.update((side, size_class(x.size), label(R, x), k in hit) for k, x in enumerate(rows) if x.size >= SV_MIN and zone(x))
    return out


def shares(count):
    """{"truth": {size: {kind: {"all", "matched"}}}, "calls": ...} of large()'s or small()'s Counter."""
    out = {}
    for key, n in sorted(count.items()):
        *path, last, matched = key
        x = out
        for k in path:
            x = x.setdefault(k, {})
        x = x.setdefault(last, {"all": 0, "matched": 0})
        x["all"] += n
        x["matched"] += n * matched
    return out


# ---------------------------------------------------------------- scoring
def small(folder, sd):
    """vcfeval's truth records inside duplications by size, as a Counter over (size, found)."""
    out = Counter()
    for name, found in (("tp-baseline", True), ("fn", False)):
        with gzip.open(os.path.join(folder, name + ".vcf.gz"), "rt") as fh:
            for f in (line.split("\t", 5) for line in fh if line[0] != "#"):
                if realistic.inside(f[0], int(f[1]) - 1, sd):
                    n = max(map(len, [f[3], *f[4].split(",")]))
                    out["single bases" if n == 1 else "insertions and deletions under 50 bases" if n <= SV_MIN else "50 bases to 1 kb", found] += 1
    return out


def compare(d, truth, calls, bed, sd, rtg, tmp):
    """{name: (vcfeval's counts inside duplications, small())} for calls {name: (h1, h2)}, all on the same truth records, and
    the number of bases left out.

    vcfeval drops a stretch it finds too complex. Such a stretch is then left out for every name, together with every record that
    touches it: a record that reaches past its end would still be judged, but only for the names where vcfeval did not give up.
    --ref-overlap: without it
    vcfeval cannot use both of two changes that overlap on different chromosomes, such as deletions of one and of two bases in
    one run of A, and counts one of them as missed and as wrong even if the calls are the truth itself."""
    os.makedirs(tmp, exist_ok=True)
    ref = os.path.join(d.work, "ref.fa")
    header = ["##fileformat=VCFv4.2\n", f"##contig=<ID={d.chrom},length={d.start + len(d.R)}>\n",
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n',
              "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"]
    for line in open(ref + ".fai"):
        header[1] = f"##contig=<ID={d.chrom},length={line.split(chr(9))[1]}>\n"
    vcf = lambda name, haps: realistic.bgzip_vcf(header, diploid(d.chrom, d.start, *haps), os.path.join(tmp, name + ".vcf"))  # noqa: E731
    base, files, hard = vcf("truth", truth), {name: vcf("calls_" + name, haps) for name, haps in calls.items()}, set()
    spans = {(d.start + p, d.start + p + len(ref)) for haps in (truth, *calls.values()) for h in haps for p, ref, alt in h
             if max(len(ref), len(alt)) <= LONGEST}
    rounds, begun = 0, time.monotonic()
    while True:
        rounds += 1
        out_of_it = realistic.merge([(d.chrom, a, b) for a, b in whole(hard, spans)])
        left = realistic.subtract(bed, out_of_it)
        regions, before = realistic.write_bed(left, os.path.join(tmp, "score.bed")), len(hard)
        out = {}
        for name, path in files.items():
            od = os.path.join(tmp, "eval_" + name)
            subprocess.run(["rm", "-rf", od], check=True)
            p = subprocess.run([rtg, "vcfeval", "-b", base, "-c", path, "-t", os.path.join(d.work, "sdf"), "-e", regions, "-o", od,
                                "--vcf-score-field", "QUAL", "--ref-overlap", "-T", "4"], capture_output=True, text=True)
            if p.returncode:
                raise SystemExit(f"FATAL: vcfeval failed: {(p.stdout + p.stderr)[-500:]}")
            hard |= too_complex(p.stdout + p.stderr)
            progress(f"round {rounds}, {name}: {len(hard)} stretches too complex, {time.monotonic() - begun:.0f} s")
            out[name] = Counter({k: v for k, v in realistic.stratify(od, d.chrom, sd)["sd"].items() if k in COUNTS}), small(od, sd)
        if len(hard) == before:
            break
    if len({x["tp_base"] + x["fn"] for x, _ in out.values()}) > 1:
        raise SystemExit("FATAL: the arms were scored on different truth records")
    return out, sum(b - a for _, a, b in out_of_it)


def progress(text):
    """What the scoring does, without any result: with REGION_CALLS_PROGRESS, a line in that file for each run of vcfeval. It names no person."""
    path = os.environ.get("REGION_CALLS_PROGRESS")
    if path:
        with open(path, "a") as fh:
            fh.write(f"{time.strftime('%H:%M:%S')} {os.getpid()} {text}\n")


def too_complex(text):
    """The stretches that vcfeval's message names, from 0, with a base more on each side for a variant that starts at the edge."""
    return {(int(a) - 2, int(b) + 1) for a, b in re.findall(r"too complex .*? at reference region [^\s:]+:(\d+)-(\d+)", text)}


def whole(stretches, spans):
    """The stretches, each made longer until no record (start, end) reaches over its edge."""
    out = []
    for a, b in sorted(stretches):
        while more := [(s, e) for s, e in spans if s < b and a < e and (s < a or b < e)]:
            a, b = min(a, *(s - 1 for s, _ in more)), max(b, *(e + 1 for _, e in more))
        out.append((a, b))
    return out


def f1(c):
    x = realistic.prf(*(c[k] for k in COUNTS))["f1"]
    return None if x is None else round(100 * x, 2)


Data = namedtuple("Data", "work chrom start R sd people truth")


def load(work, segdups, truth):
    from gene_benchmark.arms import read_fasta
    name, R = next(iter(read_fasta(os.path.join(work, "region.fa")).items()))
    chrom, start = re.fullmatch(r"GRCh38#0#([^:]+):(\d+)-\d+", name).groups()
    prefix = os.path.join(work, truth)
    people = sorted(os.path.basename(p)[len(os.path.basename(prefix)) + 1:-6] for p in glob.glob(glob.escape(prefix) + "_*_1.vcf"))
    if not people:
        raise SystemExit("FATAL: no truth")
    return Data(work, chrom, int(start), R.upper(), realistic.read_bed(segdups, chrom), people, prefix)


def truth_of(d, person, prefix=None):
    """Both haplotypes' variants on the window, and where both can be judged."""
    haps, beds = [], []
    for h in "12":
        at = f"{prefix or d.truth}_{person}_{h}"
        beds.append(realistic.read_bed(at + ".bed", d.chrom))
        haps.append({(p - d.start, ref, alts[0]) for _, p, ref, alts, _ in read_vcf(at + ".vcf")
                     if d.start < p and p + len(ref) < d.start + len(d.R)})
    return haps, realistic.intersect(realistic.intersect(*beds), [(d.chrom, d.start, d.start + len(d.R))])


def truth_records(d, person, rtg, tmp):
    """(the person's truth records inside duplications, share of the window's duplicated bases that can be judged), without any call:
    the truth is compared with itself, so that a stretch too complex for vcfeval is left out here as well."""
    truth, bed = truth_of(d, person)
    if not bed:
        return 0, 0
    c = compare(d, truth, {"truth": truth}, bed, d.sd, rtg, tmp)[0]["truth"][0]
    window = realistic.intersect(d.sd, [(d.chrom, d.start, d.start + len(d.R))])
    size = lambda spans: sum(e - s for _, s, e in spans)  # noqa: E731
    return c["tp_base"] + c["fn"], size(realistic.intersect(window, bed)) / size(window)


def people(d, region, rtg, tmp):
    got = [truth_records(d, p, rtg, tmp) for p in d.people]
    shutil.rmtree(tmp, ignore_errors=True)
    count = [share for n, share in got if n >= region_score.MIN_TRUTH]
    judged = round(sum(count) / len(count), 3) if count else 0
    return {"region": region, "people_with_a_truth": len(got), "people_who_count": len(count), "judged_share_of_duplicated_bases": judged,
            "rule": {"truth_records": region_score.MIN_TRUTH, "people": region_score.MIN_PEOPLE, "judged_share": LEAST_JUDGED},
            "passes": len(count) >= region_score.MIN_PEOPLE and judged >= LEAST_JUDGED}


def score_person(d, person, arms, rtg, tmp):
    """(truth records, bases left out, {arm: (called, route, vcfeval's counts, by size, large changes)}), or None if nothing can be judged."""
    truth, bed = truth_of(d, person)
    if not bed:
        return None
    geno, route = {a: os.path.join(d.work, "geno", f"{person}_{a}.vcf") for a in arms}, {a: Counter() for a in arms}
    calls = {a: [spell(d.R, x, route[a]) for x in chosen(p, d.start, route[a])] if os.path.exists(p) else (set(), set())
             for a, p in geno.items()}
    progress("sequences spelled")
    records, _ = truth_records(d, person, rtg, tmp)
    got, dropped = compare(d, truth, calls, bed, d.sd, rtg, tmp)
    zone = lambda x: (realistic.inside(d.chrom, d.start + x.start, d.sd)  # noqa: E731
                      and any(s < d.start + x.start and d.start + x.end < e for _, s, e in bed))
    out = {a: (os.path.exists(geno[a]), route[a], c, by_size, large(d.R, truth, calls[a], zone)) for a, (c, by_size) in got.items()}
    shutil.rmtree(tmp, ignore_errors=True)
    progress("person done")
    return records, dropped, out


def score(d, region, arms, out_dir, rtg, not_built=(), jobs=1):
    for a in not_built:
        if glob.glob(os.path.join(d.work, "geno", f"*_{a}.vcf")) or os.path.exists(os.path.join(d.work, "panels", a + ".vcf")):
            raise SystemExit(f"FATAL: {a} is said to be not built, but {region} has files of it")
    arms = [a for a in arms if a not in not_built]
    os.makedirs(out_dir, exist_ok=True)
    route, total, sizes, big = ({a: Counter() for a in arms} for _ in range(4))
    rows, hard = [], 0
    # nobody's score depends on anybody else's, so people can be scored side by side; they are added up in the same order
    with ProcessPoolExecutor(jobs, mp_context=get_context("fork")) as pool:
        runs = [(p, pool.submit(score_person, d, p, arms, rtg, os.path.join(out_dir, "tmp", str(i)))) for i, p in enumerate(d.people)]
        for person, run in runs:
            if run.result() is None:   # nothing can be judged, so this person cannot count here
                continue
            records, dropped, got = run.result()
            hard += dropped
            for a, (called, way, c, by_size, events_) in got.items():
                route[a].update(way)
                total[a] += c
                sizes[a] += by_size
                big[a] += events_
                rows.append((region, person, a, "called" if called else "failed", records, *(c[k] for k in COUNTS)))
            rows += [(region, person, a, "not_built", records, 0, 0, 0, 0) for a in not_built]
    shutil.rmtree(os.path.join(out_dir, "tmp"), ignore_errors=True)
    with open(os.path.join(out_dir, "table.tsv"), "w") as fh:
        fh.write("region\tperson\tarm\tstatus\ttruth_records\ttp_truth\tfn\ttp_call\tfp\n")
        fh.writelines("\t".join(map(str, r)) + "\n" for r in rows)
    out = {"region": region, "people": len(d.people), "not_built": sorted(not_built), "bases_too_complex_for_vcfeval": hard,
           "arms": {a: {"f1_of_the_pooled_counts": f1(total[a]), **total[a], "route": dict(route[a]),
                        "found_by_vcfeval": shares(sizes[a]), "tolerant_rule": shares(big[a]),
                        "failed": sum(r[2] == a and r[3] == "failed" for r in rows)} for a in arms}}
    with open(os.path.join(out_dir, "score.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    return out


def check(d, region, arms, rtg, tmp, own=None):
    route, total, second = {a: Counter() for a in arms}, {a: Counter() for a in arms}, Counter()
    owners = [p for p in d.people if own and all(os.path.exists(f"{os.path.join(d.work, own)}_{p}_{h}.vcf") for h in "12")]
    for person in d.people:
        truth, bed = truth_of(d, person)
        for a in arms:
            spans = bubble_spans(os.path.join(d.work, "panels", a + ".vcf"), d.start)
            edits = [{trim(*r): r for r in h} for h in truth]
            inside = [{x: r for x, r in h.items() if any(s < x[0] and x[1] <= e for s, e in spans)} for h in edits]
            for h in inside:   # two variants of the truth that touch say nothing about the route
                if apply(d.R, h) is None:
                    route[a]["truth_haplotypes_left_out"] += 1
                    break
            else:
                mine = realistic.intersect(bed, realistic.merge([(d.chrom, d.start + s, d.start + e) for s, e in spans]))
                if not mine:
                    continue
                got, _ = compare(d, [set(h.values()) for h in inside], {a: [spell(d.R, list(h), route[a]) for h in inside]}, mine, d.sd, rtg, tmp)
                total[a] += got[a][0]
        if person in owners:
            haps, other = truth_of(d, person, os.path.join(d.work, own))
            got, _ = compare(d, truth, {"own": haps}, realistic.intersect(bed, other), d.sd, rtg, tmp)
            second += got["own"][0]
    shutil.rmtree(tmp, ignore_errors=True)   # the last person's records
    f = {a: f1(total[a]) for a in arms}
    ok = None not in f.values() and min(f.values()) >= LEAST_F1 and max(f.values()) - min(f.values()) <= MOST_APART
    out = {"region": region, "people": len(d.people), "rule": {"least_f1": LEAST_F1, "most_apart": MOST_APART}, "passes": ok,
           "arms": {a: {"f1": f[a], **total[a], "route": dict(route[a])} for a in arms}}
    if own:
        out["own_truth_against_the_published_alignment"] = {"people": len(owners), "f1": f1(second), **second}
    return out


def make_truth(region_fa, prefix, paths):
    from gene_benchmark.arms import read_fasta
    name, R = next(iter(read_fasta(region_fa).items()))
    chrom, start = re.fullmatch(r"GRCh38#0#([^:]+):(\d+)-\d+", name).groups()
    start, R = int(start), R.upper()
    for path in paths:
        (name, seq), = read_fasta(path).items()
        sample, hap = name.split("#")[:2]
        spans = read_off(R, align(R, seq))
        with open(f"{prefix}_{sample}_{hap}.bed", "w") as fh:
            fh.writelines(f"{chrom}\t{start + s}\t{start + e}\n" for s, e, _ in spans)
        with open(f"{prefix}_{sample}_{hap}.vcf", "w") as fh:
            fh.write("##fileformat=VCFv4.2\n" + '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            fh.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n")
            fh.writelines(f"{chrom}\t{start + p + 1}\t.\t{r}\t{a}\t60\tPASS\t.\tGT\t1\n" for p, r, a in sorted(set().union(*(x[2] for x in spans))))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for cmd in ("score", "people", "check"):
        p = sub.add_parser(cmd)
        for x in ("work", "region", "segdups", "out"):
            p.add_argument(x)
        p.add_argument("--rtg", required=True); p.add_argument("--truth", default="truth/r")
        if cmd != "people":
            p.add_argument("--arms", default=",".join(ARMS))
        if cmd == "check":
            p.add_argument("--own")
        if cmd == "score":
            p.add_argument("--not-built", default="", help="arms without a panel here, as not_built in the panels' summary.json")
            p.add_argument("--jobs", type=int, default=1, help="people scored side by side; the result is the same")
    p = sub.add_parser("truth")
    p.add_argument("region_fa"); p.add_argument("prefix"); p.add_argument("haps", nargs="+")
    a = ap.parse_args(argv)
    if a.cmd == "truth":
        return make_truth(a.region_fa, a.prefix, a.haps)
    d = load(a.work, a.segdups, a.truth)
    if a.cmd == "people":
        out = people(d, a.region, a.rtg, os.path.splitext(a.out)[0] + "_tmp")
        with open(a.out, "w") as fh:
            json.dump(out, fh, indent=1)
        print(json.dumps(out))
        return
    arms = a.arms.split(",")
    if a.cmd == "score":
        out = score(d, a.region, arms, a.out, a.rtg, [x for x in a.not_built.split(",") if x], a.jobs)
    else:
        out = check(d, a.region, arms, a.rtg, os.path.splitext(a.out)[0] + "_tmp", a.own)
        with open(a.out, "w") as fh:
            json.dump(out, fh, indent=1)
    print(json.dumps({k: v.get("f1", v.get("f1_of_the_pooled_counts")) for k, v in out["arms"].items()}), out.get("passes", ""))


if __name__ == "__main__":
    main()
