#!/usr/bin/env python3
"""B02 of the gene benchmark: how many usable small variants one person has, in people this project already used.

    variant_count.py --donors development_ids.txt --out private/ [--locus SMN|CYP2D6] [--min-unique 20000]

For every haplotype that passes anchors.py, each annotated copy is read from the assembly, turned to the gene's
direction, compared with both GRCh38 genes of the locus and their flanks, and named by reference.py. Its differences
from the named gene are counted inside the mask. The comparison chains shared unique 31-base words and fills the gaps
between them by exact alignment, so it shares no code with the aligner of arm C. Per-person rows go to --out, outside
the repository; only distributions are printed. Coordinates are GRCh38, 0-based half-open. Never run it on people who
may still be in the final set: their variants are labels.
"""
import argparse
import csv
import gzip
import io
import json
import statistics
import struct
import sys
import traceback
import urllib.request
from bisect import bisect_right
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gene_benchmark import anchors, reference  # noqa: E402
from gene_benchmark.eligibility import outside_repo  # noqa: E402

GRCH38 = ("https://1000genomes.s3.amazonaws.com/technical/reference/GRCh38_reference_genome/"
          "GRCh38_full_analysis_set_plus_decoy_hla.fa")
REPEATS = ("https://ftp.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/GRCh38@all/"
           "LowComplexity/GRCh38_AllTandemRepeatsandHomopolymers_slop5.bed.gz")
# flank: bases read beside each gene. inside: how far the parts that name a copy reach into the gene.
# SMN is named by the flank past its 3' end, CYP2D6 by both ends. Both gene pairs lie on one strand in GRCh38.
LOCI = {
    "SMN": {"contig": "chr5", "genes": {"SMN1": (70925086, 70953015), "SMN2": (70049668, 70077595)}, "flank": 10000,
            "inside": 0, "aside": 100000,                      # bases of the contig read beyond the duplicated block
            "marker": 70951945,                                # the c.840 base: C in SMN1, T in SMN2
            "sides": ((69433889, 69533889), (71450397, 71550397))},      # chr5 beside the duplicated block
    "CYP2D6": {"contig": "chr22", "genes": {"CYP2D6": (42126498, 42130810), "CYP2D7": (42139575, 42144483)},
               "flank": 500, "inside": 500, "aside": 20000, "marker": None, "sides": ()},
}
MARGIN = 10              # how many fewer differences the better gene needs
K = 31
MAX_GAP = 1000           # a longer stretch without a shared word, on both sides, is left unread
SMALL = 50


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def words(s):
    """{word: position} for the words that occur once."""
    seen = {}
    for i in range(len(s) - K + 1):
        w = s[i:i + K]
        seen[w] = i if w not in seen else None
    return {w: i for w, i in seen.items() if i is not None and "N" not in w}


def chain(ref, query):
    """Longest run of shared unique words that increases in both sequences: [(ref position, query position)]."""
    q = words(query)
    hits = sorted((i, q[w]) for w, i in words(ref).items() if w in q)
    tails, last, back = [], [], []
    for n, (_, j) in enumerate(hits):
        k = bisect_right(tails, j)
        back.append(last[k - 1] if k else None)
        if k == len(tails):
            tails.append(j)
            last.append(n)
        else:
            tails[k], last[k] = j, n
    out, n = [], last[-1] if last else None
    while n is not None:
        out.append(hits[n])
        n = back[n]
    return out[::-1]


def align(a, b):
    """Cheapest global alignment of two short strings as steps: "M" pairs two bases, "D" skips one of a, "I" one of b.

    Costs: match 0, mismatch 4, gap 6 plus 2 per base.
    """
    inf, n, m = float("inf"), len(a), len(b)
    cost = {"M": [0] + [inf] * m, "D": [inf] * (m + 1), "I": [inf] + [6 + 2 * j for j in range(1, m + 1)]}
    back = [{"M": [""] * (m + 1), "D": [""] * (m + 1), "I": ["", "M"] + ["I"] * (m - 1)}]
    for i in range(1, n + 1):
        new = {s: [inf] * (m + 1) for s in "MDI"}
        came = {s: [""] * (m + 1) for s in "MDI"}
        for j in range(m + 1):
            new["D"][j], came["D"][j] = min((cost[s][j] + (2 if s == "D" else 8), s) for s in "MDI")
            if j:
                c, came["M"][j] = min((cost[s][j - 1], s) for s in "MDI")
                new["M"][j] = c + (a[i - 1] != b[j - 1]) * 4
                new["I"][j], came["I"][j] = min((new[s][j - 1] + (2 if s == "I" else 8), s) for s in "MDI")
        cost = new
        back.append(came)
    s, i, j, steps = min("MDI", key=lambda s: cost[s][m]), n, m, []
    while i or j:
        steps.append(s)
        s, i, j = back[i][s][j], i - (s != "I"), j - (s != "D")
    return "".join(reversed(steps))


def differences(ref, query):
    """([(position, ref bases, query bases)], [unread (start, end, length change)]) for the same place in two sequences.

    Every base change is one difference, every insertion or deletion is one, moved left as far as the
    difference before it allows.
    """
    out, unread = [], []

    def gap(r, i, q, j):
        a, b = ref[r:i], query[q:j]
        if min(len(a), len(b)) > MAX_GAP or (a and b and max(len(a), len(b)) > 5 * MAX_GAP):
            unread.append((r, i, (j - q) - (i - r)))
            return
        steps = align(a, b) if a and b else "D" * len(a) + "I" * len(b)
        x = y = 0
        while steps:
            op = steps[0]
            n = 1 if op == "M" else len(steps) - len(steps.lstrip(op))
            da, db = a[x:x + n * (op != "I")], b[y:y + n * (op != "D")]
            if da != db:
                at, floor = r + x, max((v[0] + len(v[1]) for v in out[-1:]), default=0)
                while op != "M" and at > floor and ref[at - 1] == (da or db)[-1]:
                    at -= 1
                    da, db = (ref[at] + v[:-1] if v else v for v in (da, db))
                out.append((at, da, db))
            x, y, steps = x + len(da), y + len(db), steps[n:]
    r = q = 0
    for i, j in chain(ref, query):
        if i - r == j - q and i <= r:      # the next word overlaps the last one
            r, q = i + K, j + K
        elif i >= r and j >= q:
            gap(r, i, q, j)
            r, q = i + K, j + K
    gap(r, len(ref), q, len(query))
    return sorted(out), unread


def fetch(url, contig, start, end):
    """Bases [start, end) of one contig, from a plain or block-gzipped FASTA with its index files."""
    row = next(f for f in (x.split("\t") for x in anchors.get(url + ".fai").decode().splitlines()) if f[0] == contig)
    offset, per_line, width = (int(x) for x in row[2:5])
    lo, hi = (offset + p // per_line * width + p % per_line for p in (start, end))
    skip = 0
    if url.endswith(".gz"):
        raw = anchors.get(url + ".gzi")
        blocks = [(0, 0)] + list(struct.iter_unpack("<QQ", raw[8:]))      # (compressed, uncompressed) offsets
        plain = [u for _, u in blocks]
        first, last = bisect_right(plain, lo) - 1, bisect_right(plain, hi)
        lo, hi, skip, size = blocks[first][0], blocks[last][0] if last < len(blocks) else "", lo - plain[first], hi - lo
    data = anchors.get(urllib.request.Request(url, headers={"Range": f"bytes={lo}-{hi - 1 if hi != '' else ''}"}))
    if url.endswith(".gz"):
        data = gzip.decompress(data)[skip:skip + size]
    out = data.decode().replace("\n", "").upper()
    if len(out) != end - start:
        raise ValueError(f"{contig}: expected {end - start} bases, got {len(out)}")
    return out


def direction(locus, region):
    """"+" or "-" for a contig region that runs along or against GRCh38, from the unique sequence beside the block."""
    here, signs = words(region), set()
    for s, e in locus["sides"]:
        seq = fetch(GRCH38, locus["contig"], s, e)
        fwd, rev = (sum(w in here for w in words(x)) for x in (seq, revcomp(seq)))
        if max(fwd, rev) > 1000 and max(fwd, rev) > 10 * min(fwd, rev):
            signs.add("+" if fwd > rev else "-")
    return signs.pop() if len(signs) == 1 else None      # one side is enough, two sides must agree


def compare(ref, query):
    """(differences, unread, start in query) of a gene window and a longer query, or None if the ends do not match."""
    hits = chain(ref, query)
    if not hits or hits[0][0] > 1000 or hits[-1][0] < len(ref) - 1000:
        return None
    start, end = hits[0][1] - hits[0][0], hits[-1][1] + len(ref) - hits[-1][0]
    if start < 0 or end > len(query):
        return None
    return (*differences(ref, query[start:end]), start)


def end_gene(locus, by_gene, end):
    """The gene whose GRCh38 sequence fits one end of a copy at least MARGIN differences better, or None.

    end: "low" or "high" coordinates in GRCh38. SMN runs from low to high, so "high" is the flank past its 3' end.
    """
    n = {}
    for g, (diffs, unread, _) in by_gene.items():
        size, reach = 2 * locus["flank"] + locus["genes"][g][1] - locus["genes"][g][0], locus["flank"] + locus["inside"]
        lo, hi = (0, reach) if end == "low" else (size - reach, size)
        n[g] = float("inf") if any(s < hi and e > lo for s, e, _ in unread) else sum(lo <= d[0] < hi for d in diffs)
    best, other = sorted(n, key=n.get)
    return best if n[best] + MARGIN <= n[other] and n[other] != float("inf") else None


def name_copies(locus, copies, places):
    """[(copy key or None, reason, flags)] by the rules of reference.py. copies: {gene: compare()} or None for each."""
    if "SMN1" not in locus["genes"]:           # CYP2D genes run from high to low coordinates, so the high end is 5'
        return [(*reference.name_cyp2d6_copy(*(c and end_gene(locus, c, end) for end in ("high", "low")), True), [])
                for c in copies]
    described = []
    for c, place in zip(copies, places):
        marker = None
        if c:
            at = locus["marker"] - locus["genes"]["SMN1"][0] + locus["flank"]
            there = [d for d in c["SMN1"][0] if d[0] <= at < d[0] + max(1, len(d[1]))]  # or a deletion
            marker = "SMN1" if not there else "SMN2" if there == [(at, "C", "T")] else None
        described.append({"downstream": c and end_gene(locus, c, "high"), "place": place, "marker": marker})
    return reference.name_smn_copies({"anchored": True, "copies": described})


def sort_differences(locus, gene, diffs, unread, query_start, checks, repeats):
    """[(position, ref, alt, class)] of the differences inside the gene, class "usable" or the first reason it is not.

    checks: query position -> reason or None. repeats: [(start, end)] left out for everyone.
    """
    lo, hi = locus["genes"][gene]
    at0 = lo - locus["flank"]
    out, shift, skips = [], 0, sorted(unread)
    for pos, a, b in diffs:
        while skips and skips[0][0] < pos:
            shift += skips.pop(0)[2]
        q = query_start + pos + shift
        shift += len(b) - len(a)
        x = at0 + pos
        if not lo <= x < hi:
            continue
        if max(len(a), len(b)) >= SMALL:
            why = "50_bases_or_more"
        elif any(s < x + max(len(a), 1) and e > x for s, e in repeats):
            why = "repeat"
        else:
            why = checks(q) or "usable"
        out.append((x, a, b, why))
    return out


def aligned(size, diffs, unread, start=0):
    """[(ref position, query position, length)]: ungapped pieces of an alignment from differences()."""
    out, r, q = [], 0, start
    for p, a, b in sorted([(p, len(a), len(b)) for p, a, b in diffs if len(a) != len(b)]
                          + [(s, e - s, e - s + change) for s, e, change in unread]) + [(size, 0, 0)]:
        if p > r:
            out.append((r, q, p - r))
        r, q = p + a, q + p - r + b
    return out


def readable(locus, gene, diffs, unread, start, on_contig, good):
    """Where on GRCh38 one copy was read and checked, as sorted intervals inside the gene.

    on_contig: query position -> contig position. good: checked, unflagged contig intervals. A small insertion or
    deletion with good bases on both sides does not interrupt an interval. Unread stretches, changes of SMALL bases or
    more and changes that cross an end of the gene do.
    """
    lo, hi = locus["genes"][gene]
    at0, pieces, along = lo - locus["flank"], [], on_contig(1) > on_contig(0)
    for r, q, n in aligned(hi - lo + 2 * locus["flank"], diffs, unread, start):
        s, e = sorted((on_contig(q), on_contig(q + n - 1)))
        for t, f in reference.intersect([[s, e + 1]], good):
            i, j = (t - s, f - s) if along else (e + 1 - f, e + 1 - t)
            pieces.append([at0 + r + i, at0 + r + j])
    spans = [(at0 + p, at0 + p + len(a), max(len(a), len(b)) < SMALL) for p, a, b in diffs if len(a) != len(b)]
    small = {(s, e) for s, e, ok in spans if ok}
    out = []
    for s, e in sorted(pieces):
        if out and (out[-1][1] == s or (out[-1][1], s) in small):
            out[-1][1] = e
        else:
            out.append([s, e])
    closed = [(s - 1, e + 1) for s, e, ok in spans if not ok or s < lo < e or s < hi < e]
    return reference.subtract(reference.intersect(out, [[lo, hi]]), closed)


def spread(values):
    """Minimum, quartiles, maximum, zeros and how many reach 10, 30 and 100. Fewer than 5 people: the size alone."""
    if len(values) < 5:
        return {"people": len(values)}
    q = statistics.quantiles(values, n=4, method="inclusive")
    return {"people": len(values), "min": min(values), "q1": q[0], "median": q[1], "q3": q[2], "max": max(values),
            "none": sum(v == 0 for v in values),
            **{f"at_least_{k}": sum(v >= k for v in values) for k in (10, 30, 100)}}


def haplotype(locus, donor, hap, min_unique, windows, repeats):
    """{"reason", "copies": [(gene or None, naming reason, flags, differences)], "extra": copies not annotated,
    "readable": for each copy, where on GRCh38 it was read and checked}"""
    data = anchors.load(donor, hap)
    if not data:
        return {"reason": "missing_file", "copies": []}
    copies = [c for g in locus["genes"] for c in data["genes"].get(g, [])]
    reason = anchors.judge(copies, data, min_unique)
    if reason != "passes":
        return {"reason": reason, "copies": []}
    contig = copies[0][0]
    block = anchors.block_around([(s, e) for _, s, e in copies], data["segdups"].get(contig, []), min_unique)
    lo, hi = max(0, block[0] - locus["aside"]), min(data["lengths"][contig], block[1] + locus["aside"])
    fasta = {"fasta": (anchors.ASSEMBLY, r"_@_hprc_r2_v1\.0\.1\.fa\.gz")}
    region = fetch(anchors.BUCKET + anchors.find(donor, hap, fasta)["fasta"], contig, lo, hi)
    sign = direction(locus, region)
    # GRCh38 has SMN2 towards the centromere and SMN1 towards the telomere
    places = {"+": ("SMN2", "SMN1"), "-": ("SMN1", "SMN2")}.get(sign) if len(copies) == 2 else None
    first, flank = next(iter(locus["genes"])), locus["flank"]
    one, two = (words(w[flank:-flank]) for w in windows.values())
    seen = Counter(region[i:i + K] for i in range(len(region) - K + 1))
    found = round(statistics.median(seen[w] + seen[revcomp(w)] for w in one if w in two))

    def check(at):       # at: position on the contig
        def inside(*roles):
            return any(s <= at < e for role in roles for s, e, _ in data[role].get(contig, []))
        if inside("flagger_hifi", "flagger_ont", "nucflag"):
            return "flagged"
        return None if inside("mappable_hifi", "mappable_ont") else "not_checked"

    def unflagged(role, a=lo, b=hi):
        return reference.subtract([[a, b]], [(s, e) for s, e, _ in data[role].get(contig, []) if s < b and a < e])
    good = [[lo, hi]]
    for role in ("flagger_hifi", "flagger_ont", "nucflag"):
        good = reference.intersect(good, unflagged(role))
    good = reference.subtract(good, reference.intersect(unflagged("mappable_hifi"), unflagged("mappable_ont")))
    own, compared, contig_place, inverted = words(windows[first]), [], [], []
    for _, s, e in sorted(copies):
        s, e = max(lo, s - flank - 5000), min(hi, e + flank + 5000)
        seq = region[s - lo:e - lo]
        along = sum(w in own for w in words(seq)) > sum(w in own for w in words(revcomp(seq)))
        by_gene = {g: compare(w, seq if along else revcomp(seq)) for g, w in windows.items()}
        compared.append(None if None in by_gene.values() else by_gene)
        contig_place.append(lambda q, s=s, e=e, along=along: s + q if along else e - 1 - q)
        inverted.append(sign is not None and along != (sign == "+"))
    out, read = [], []
    for (gene, why, flags), by_gene, on_contig, turned in zip(
            name_copies(locus, compared, places or (None,) * len(copies)), compared, contig_place, inverted):
        diffs = sort_differences(locus, gene, *by_gene[gene], lambda q, f=on_contig: check(f(q)),
                                 repeats[gene]) if gene in locus["genes"] else []    # a hybrid is not one gene
        out.append((gene, why if by_gene else "ends_not_matched", flags + ["inverted"] * turned, diffs))
        read.append(readable(locus, gene, *by_gene[gene], on_contig, good) if gene in locus["genes"] else [])
    return {"reason": "passes", "direction": sign, "copies": out, "readable": read, "extra": found - len(copies)}


def person(locus, min_unique, windows, repeats, donor):
    haps = []
    for h in (1, 2):
        try:
            haps.append(haplotype(locus, donor, h, min_unique, windows, repeats))
        except Exception as e:       # one bad file must not lose the other people; the reason is counted and printed
            traceback.print_exc()
            haps.append({"reason": f"error_{type(e).__name__}", "copies": []})
    return donor, haps


def other_gene_bases(locus, windows):
    """{gene: {(position, ref, alt)}}: differences that only turn a gene into the GRCh38 sequence of its partner."""
    out = {}
    for g, h in (tuple(windows), tuple(windows)[::-1]):
        at0 = locus["genes"][g][0] - locus["flank"]
        out[g] = {(at0 + p, a, b) for p, a, b in differences(windows[g], windows[h])[0]}
    return out


def summary(genes, people, partner):
    """Counts and distributions only. people: [(donor, [haplotype, haplotype])]."""
    whole = [haps for _, haps in people if all(h["reason"] == "passes" for h in haps)]
    counts = {k: [] for k in (*genes, "both", "both_without_partner_bases")}
    classes, naming, flagged = Counter(), Counter(), Counter()
    for haps in whole:
        copies = [c for h in haps for c in h["copies"]]
        usable = {(g, *d[:3]) for g, _, _, diffs in copies for d in diffs if d[3] == "usable"}
        for g in genes:
            counts[g].append(sum(u[0] == g for u in usable))
        counts["both"].append(len(usable))
        counts["both_without_partner_bases"].append(sum(u[1:] not in partner[u[0]] for u in usable))
        classes.update(d[3] for c in copies for d in c[3])
    judged = [h for _, haps in people for h in haps if h["reason"] == "passes"]
    for name, _, flags, _ in (c for h in judged for c in h["copies"]):
        naming[name or "unnamed"] += 1
        flagged.update(f"{name or 'unnamed'}:{f}" for f in flags)
    return {"people": len(people), "haplotypes_by_reason": dict(Counter(h["reason"] for _, hs in people for h in hs)),
            "people_with_both_haplotypes_anchored": len(whole),
            "people_with_an_unnamed_copy": sum(any(c[0] is None for h in hs for c in h["copies"]) for hs in whole),
            "haplotypes_with_another_copy_count_by_shared_words": sum(h["extra"] != 0 for hs in whole for h in hs),
            "judged_haplotypes_by_copy_number": dict(Counter(len(h["copies"]) for h in judged)),
            "judged_haplotypes_with_unknown_direction": sum(h["direction"] is None for h in judged),
            "copies_on_judged_haplotypes_by_name": dict(naming), "copy_flags": dict(flagged),
            "differences_on_named_copies_by_class": dict(classes),
            "usable_distinct_variants_per_person": {k: spread(v) for k, v in counts.items()}}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--donors", type=Path, required=True, help="people already used in the project, one ID per line")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--locus", choices=tuple(LOCI), default="SMN")
    ap.add_argument("--min-unique", type=int, default=20000)
    a = ap.parse_args()
    outside_repo(a.out, Path(__file__).resolve().parents[4])
    locus, genes = LOCI[a.locus], LOCI[a.locus]["genes"]
    windows = {g: fetch(GRCH38, locus["contig"], s - locus["flank"], e + locus["flank"]) for g, (s, e) in genes.items()}
    bed = anchors.read_bed(io.TextIOWrapper(gzip.open(io.BytesIO(anchors.get(REPEATS)))))[locus["contig"]]
    repeats = {g: [(s, e) for s, e, _ in bed if s < hi and e > lo] for g, (lo, hi) in genes.items()}
    donors = sorted(set(a.donors.read_text().split()))
    with ProcessPoolExecutor() as pool:
        people = list(pool.map(partial(person, locus, a.min_unique, windows, repeats), donors))
    a.out.mkdir(parents=True, exist_ok=True)
    with open(a.out / "variants.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["donor", "haplotype", "copy", "gene", "naming", "flags", "position", "ref", "alt", "class"])
        for donor, haps in people:
            for h, hap in enumerate(haps, 1):
                for n, (gene, why, flags, diffs) in enumerate(hap["copies"], 1):
                    w.writerows([donor, h, n, gene, why, ",".join(flags), *d] for d in diffs or [("", "", "", "")])
    masked = {g: sum(min(e, hi) - max(s, lo) for s, e in repeats[g]) for g, (lo, hi) in genes.items()}
    print(json.dumps({"locus": a.locus, "min_unique": a.min_unique, "margin": MARGIN, "repeat_bases_left_out": masked,
                      "gene_bases": {g: e - s for g, (s, e) in genes.items()},
                      **summary(genes, people, other_gene_bases(locus, windows))}, indent=1))


if __name__ == "__main__":
    main()
