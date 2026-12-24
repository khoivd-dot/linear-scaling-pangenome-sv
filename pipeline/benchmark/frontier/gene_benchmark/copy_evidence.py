#!/usr/bin/env python3
"""What a haplotype carries at a site, and which gene copy a variant sits on, with "cannot tell" kept as an answer.

    site_state(records, pos0, hap, covered, masked)   one haplotype at one site, as (state, base, reason)
    assign_copy(event, copies, molecules, rule, ...)  the gene copy an observed variant belongs to, from linked molecules
    readout(R, chrom, start, genes, export, ...)      every variant of one arm's panel in one sample's reads, as schema rows

Two rules hold throughout. A site with no record is reference only when the caller says the haplotype was compared
there. A gene is named only when molecules carrying the variant also carry sequence that the other genes lack; the
variant's own bases, and any marker the caller lists as convertible, never count as that sequence.

readout() is the shared layer of arms A+, B+ and C+ (B07). The arm supplies the panel: the variants to look for and
the copy sequences they imply. Everything else (reads, background, rule) is the same for all arms. It is an
evidence-only rule, not a calibrated model. It finds only variants the panel represents, does not phase, and takes
dosage from k-mer depth over a two-copy control, leaving it empty when the depth is not close to a whole number.
A Rule has no defaults because its values must be chosen on development data and then locked.

Repeats: a k-mer that stops inside a run of A, or any other tandem repeat, fits every longer run too, and one that ends
at the variant fits other changes at the same place. A variant therefore counts only k-mers that hold EDGE bases beyond
it on each side, and a variant that changes the length counts only those that also cover any repeat it touches. When
that is longer than k, the variant gets no call with the reason repeat_longer_than_k; reads that span the repeat do
not help unless k is raised (up to FLANK). What remains is a donor allele that is not in the panel and happens to agree
with a panel allele over the variant and those EDGE bases, such as a C put into a run of A against an A changed to C
there: it can still be taken for the panel's. A long allele that is not a repeat, such as a 300-base insertion, is still
called from k-mers that cover part of it, and carries the flag allele_not_spanned: a donor allele that shares part of
it and is not in the panel can be taken for it.
"""
import collections
import dataclasses
import gzip
import hashlib
import itertools
import json
import os
import re
import statistics
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from gene_benchmark import schema, variant_count  # noqa: E402
from heldout import compose, trim  # noqa: E402

COMP = str.maketrans("ACGTN", "TGCAN")
FLANK = 200   # bases kept on each side of a variant; k may not exceed it
EDGE = 3      # bases a k-mer must hold beyond the variant on each side
NAMED_BY_FLANK = {"SMN": 10000}   # loci whose copies are named by the bases past their 3' end; elsewhere the place names them
UNIT = 6      # longest repeat unit looked for next to a variant that changes the length
Record = collections.namedtuple("Record", "start ref alts alleles phased gq")   # alleles: index or None per haplotype
SiteState = collections.namedtuple("SiteState", "state base reason")


# ---- one haplotype at one site ----

def read_records(path, sample, chrom=None):
    """The sample's records as [Record], keeping phase and missing alleles as they are written."""
    out, col = [], None
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                if sample not in f[9:]:
                    raise ValueError(f"{path}: the requested sample has no column")
                col = f.index(sample, 9)
                continue
            if chrom is not None and f[0] != chrom:
                continue
            v = dict(zip(f[8].split(":"), f[col].split(":")))
            gt = v.get("GT", ".")
            al = tuple(None if a == "." else int(a) for a in re.split(r"[|/]", gt))
            gq = v.get("GQ", ".")
            out.append(Record(int(f[1]) - 1, f[3].upper(), tuple(f[4].upper().split(",")), al, "/" not in gt,
                              None if gq == "." else float(gq)))
    return out


def _allele_at(rec, k, pos0):
    """(state, base, reason) of allele k of a record that spans pos0."""
    here = rec.ref[pos0 - rec.start]
    if k == 0:
        return "ref", here, "reference_genotype"
    alt = rec.alts[k - 1]
    if alt == "*":
        return "deleted", None, "spanning_deletion"
    if set(alt) - set("ACGTN"):
        return "complex", None, "symbolic_allele"
    s, e, ins = trim(rec.start, rec.ref, alt)
    if not s <= pos0 < e:
        return "ref", here, "allele_keeps_base"
    if not ins:
        return "deleted", None, "deletion"
    if len(ins) == e - s:
        b = ins[pos0 - s]
        return ("ref", b, "allele_keeps_base") if b == here else ("alt", b, "substitution")
    return "complex", None, "replacement"


def site_state(records, pos0, hap, covered=None, masked=(), min_ref_gq=None):
    """State of haplotype `hap` (0 or 1) at 0-based pos0; states are schema.SITE_STATE.

    covered: [(start, end)] the haplotype was compared over (pathwalk_call.py --covered), or None when unknown.
    masked: [(start, end)] that must not be read. min_ref_gq: a reference genotype below it, or without GQ, is
    missing."""
    def inside(iv):
        return any(a <= pos0 < b for a, b in iv)
    if inside(masked):
        return SiteState("not_callable", None, "masked")
    if covered is not None and not inside(covered):
        return SiteState("not_callable", None, "haplotype_not_compared")
    seen = []
    for r in records:
        if not r.start <= pos0 < r.start + len(r.ref):
            continue
        if hap >= len(r.alleles):
            seen.append(("missing", None, "no_genotype_for_haplotype")); continue
        if not r.phased and len(set(r.alleles)) > 1:
            if None in r.alleles:
                seen.append(("missing", None, "missing_genotype")); continue
            each = {_allele_at(r, k, pos0) for k in r.alleles}
            seen.append(("het_unphased", None, "unphased_genotype") if len({x[:2] for x in each}) > 1 else min(each))
            continue
        k = r.alleles[hap]
        if k is None:
            seen.append(("missing", None, "missing_genotype")); continue
        x = _allele_at(r, k, pos0)
        if k == 0 and min_ref_gq is not None and (r.gq is None or r.gq < min_ref_gq):
            x = ("missing", None, "low_quality_reference")
        seen.append(x)
    changed = {x for x in seen if x[0] in ("alt", "deleted", "complex")}
    if len({x[:2] for x in changed}) > 1:
        return SiteState("complex", None, "conflicting_records")
    if changed:
        return SiteState(*min(changed))
    for state in ("missing", "het_unphased", "ref"):
        for x in seen:
            if x[0] == state:
                return SiteState(*x)
    if covered is None:
        return SiteState("missing", None, "no_record_and_coverage_unknown")
    return SiteState("ref", None, "compared_without_a_record")


# ---- which gene copy ----

@dataclasses.dataclass(frozen=True)
class Rule:
    k: int                  # k-mer length
    min_molecules: int      # molecules needed to call a variant, and to place it on a gene
    max_conflict: float     # largest share of placed or contradictory molecules allowed to disagree with the answer
    marker_share: float     # share of a gene's hypothesis copies that must have a k-mer for it to mark the gene
    min_ref_molecules: int  # reference molecules placed on a gene that are needed to call a variant absent there
    max_copy_gap: float     # largest distance from a whole number of copies
    min_markers: int        # k-mers needed for a depth estimate

    def __post_init__(self):
        if not 2 * EDGE + 1 <= self.k <= FLANK or min(self.min_molecules, self.min_ref_molecules, self.min_markers) < 1:
            raise ValueError(f"k must be from {2 * EDGE + 1} to {FLANK} and the minimum counts at least 1")
        if not (0 <= self.max_conflict < 0.5 and 0 <= self.marker_share <= 1 and 0 <= self.max_copy_gap < 0.5):
            raise ValueError("max_conflict and max_copy_gap must be in [0, 0.5) and marker_share in [0, 1]")

    def digest(self):
        return hashlib.sha256(json.dumps(dataclasses.asdict(self), sort_keys=True).encode()).hexdigest()


@dataclasses.dataclass(frozen=True)
class Copy:
    key: str       # one copy sequence in the hypothesis, e.g. "SMN1.2"
    paralog: str   # its gene, a schema.COPY_KEYS value, or None when the rule that names copies cannot tell
    seq: str       # N where the export does not say what the copy carries
    maybe: frozenset = frozenset()   # k-mers other copies of the gene have at those places: this one may have them too


@dataclasses.dataclass(frozen=True)
class Event:
    """A variant with its flanking sequence, all on one strand."""
    left: str
    ref: str
    alt: str
    right: str


@dataclasses.dataclass(frozen=True)
class Molecule:
    """Everything read from one DNA molecule: a long read, or both mates of a pair, under one id."""
    id: str
    seqs: tuple
    evidence_group: str = "sample_reads"


@dataclasses.dataclass(frozen=True)
class Assignment:
    detected: bool
    paralogs: tuple           # genes the variant is assigned to; more than one when each has enough molecules
    copy_key: str             # the one hypothesis copy that fits, or None
    alternatives: tuple       # copies still possible when no gene, or no single copy, is resolved
    reason: str
    votes: dict               # gene -> molecules that carry the variant and fit only that gene
    molecules: dict           # counts: with_event, uninformative, conflicting, on_native_gene
    evidence_groups: tuple


def kmer_list(seq, k):
    """Strand-neutral k-mers in order, without those that hold a base other than ACGT."""
    seq = seq.upper()
    rc = seq.translate(COMP)[::-1]
    n = len(seq)
    out = [min(seq[i:i + k], rc[n - k - i:n - i]) for i in range(n - k + 1)]
    return out if not set(seq) - set("ACGT") else [x for x in out if not set(x) - set("ACGT")]


def kmers(seq, k):
    return set(kmer_list(seq, k))


def union(sets):
    return set().union(*sets)


class Markers:
    """Which copies, and which single gene, each k-mer of the hypotheses points to."""

    def __init__(self, copies, k, share=0.0, drop=frozenset(), veto=True):
        """veto: a k-mer of a copy without a name (paralog None) marks no gene. Without it such copies count neither for
        nor against a k-mer, and self.unnamed holds the marking k-mers that one of them has."""
        keys = [c.key for c in copies]
        self.gene = {c.key: c.paralog for c in copies}
        if len(set(keys)) != len(keys) or len(set(self.gene.values()) - {None}) < 2:
            raise ValueError("copies need distinct keys and at least two competing genes")
        size = collections.Counter(self.gene.values())
        where = collections.defaultdict(set)
        for c in copies:
            for x in kmers(c.seq, k) | c.maybe:
                where[x].add(c.key)
        self.copies, self.genes, self.unnamed = {}, {}, set()
        for x, ks in where.items():
            if x in drop:
                continue
            if len(ks) < len(keys):
                self.copies[x] = frozenset(ks)
            n = collections.Counter(self.gene[y] for y in ks)
            g = [y for y in n if y is not None]
            if len(g) == 1 and not (veto and n[None]) and n[g[0]] >= share * size[g[0]]:
                self.genes[x] = g[0]
                if n[None]:
                    self.unnamed.add(x)

    def indistinguishable(self):
        """Groups of copies that no k-mer tells apart."""
        sig = {key: set() for key in self.gene}
        for x, ks in self.copies.items():
            for key in ks:
                sig[key].add(x)
        groups = collections.defaultdict(list)
        for key, x in sig.items():
            groups[frozenset(x)].append(key)
        return sorted(tuple(sorted(g)) for g in groups.values() if len(g) > 1)


def allele_kmers(event, k, allele):
    """k-mers that contain the allele: a base of it, or the junction when it is empty."""
    left, right = event.left[-(k - 1):].upper(), event.right[:k - 1].upper()
    s = left + allele.upper() + right
    a, b = len(left), len(left) + len(allele)
    first, last = max(0, a - k + 1), min(len(s) - k, b - 1 if allele else a - 1)
    return union(kmers(s[i:i + k], k) for i in range(first, last + 1))


def telling_kmers(event, k):
    """(k-mers that tell event.alt from other alleles at the same place, "spanned" | "partial" | "repeat").

    spanned: they cover the whole allele and EDGE bases on each side, or as many as the flank has. For a change of
    length they also cover every place it can slide to and any repeat it touches. repeat: that does not fit in k, so
    there are none. partial: the allele itself does not fit in k and is not a repeat, so they cover a part of it."""
    left, ref, alt, right = (x.upper() for x in (event.left, event.ref, event.alt, event.right))
    n, lo, hi, slide = abs(len(alt) - len(ref)), 0, 0, 0
    if n:
        s = left + max(ref, alt, key=len) + right
        a, b = len(left), len(s) - len(right)
        for unit in {n, *range(1, min(n, UNIT) + 1)}:
            x = y = 0
            while x < a and s[a - x - 1] == s[a - x - 1 + unit]:
                x += 1
            while b + y < len(s) and s[b + y] == s[b + y - unit]:
                y += 1
            lo, hi, slide = max(lo, x), max(hi, y), x + y if unit == n else slide
        if lo == a or hi == len(right):   # the repeat may go on beyond the sequence that is known
            return set(), "repeat"
    s = left + alt + right
    first, last = max(0, len(left) - lo - EDGE), min(len(s), len(left) + len(alt) + hi + EDGE)
    if last - first <= k:
        return union(kmers(s[i:i + k], k) for i in range(max(0, last - k), min(first, len(s) - k) + 1)), "spanned"
    if len(alt) + 2 * EDGE <= k or n and slide >= n or any(alt[u:] == alt[:-u] for u in range(1, len(alt) // 2 + 1)):
        return set(), "repeat"
    return allele_kmers(event, k, alt), "partial"


def telling(events, k):
    """telling_kmers() over several flanking sequences, as (k-mers, set of kinds)."""
    got = [telling_kmers(e, k) for e in events]
    return union(x for x, _ in got), {kind for _, kind in got}


def scan(molecules, wanted, k):
    """({molecule id: its wanted k-mers}, {molecule id: evidence group}, how often each wanted k-mer was read)"""
    hits, groups, depth = collections.defaultdict(set), {}, collections.Counter()
    seen, either = {}, {y: x for x in wanted for y in (x, x.translate(COMP)[::-1])}   # both strands: no k-mer of a read is turned
    for m in molecules:   # a molecule given twice is one piece of evidence
        if groups.setdefault(m.id, m.evidence_group) != m.evidence_group:
            raise ValueError("one molecule id in two evidence groups")
        for s in m.seqs:
            u = s.upper()
            got = [either[x] for i in range(len(u) - k + 1) if (x := u[i:i + k]) in either]
            if got and s not in seen.setdefault(m.id, set()):
                seen[m.id].add(s)
                hits[m.id].update(got); depth.update(got)
    return hits, groups, depth


def place(hits, own, markers, exclude):
    """The molecules that hold a k-mer of `own`, as {id: the genes it points to} with the copies each still fits."""
    out = {}
    for mid, ks in hits.items():
        if ks & own:
            use = [x for x in ks if x not in exclude]
            genes = frozenset(markers.genes[x] for x in use if x in markers.genes)
            fit = frozenset(markers.gene).intersection(*(markers.copies[x] for x in use if x in markers.copies))
            out[mid] = (genes, frozenset(c for c in fit if markers.gene[c] in genes))
    return out


def decide(placed, groups, markers, rule, native=(), lacking=None):
    """Turn placed molecules into an Assignment. native: genes whose normal sequence already is the variant's.
    lacking: why no k-mer can show the variant, when that is so."""
    keys = sorted(markers.gene)
    votes, count = collections.Counter(), collections.Counter(with_event=len(placed), uninformative=0, conflicting=0,
                                                              on_native_gene=0)
    fits = collections.defaultdict(list)
    for genes, fit in placed.values():
        if len(genes) != 1:
            count["conflicting" if genes else "uninformative"] += 1
        elif next(iter(genes)) in native:
            count["on_native_gene"] += 1
        else:
            g = next(iter(genes)); votes[g] += 1; fits[g].append(fit)

    def result(reason, detected=True, genes=(), copy_key=None, alternatives=keys):
        return Assignment(detected, tuple(genes), copy_key, tuple(alternatives), reason, dict(sorted(votes.items())),
                          dict(count), tuple(sorted({groups[m] for m in placed})))

    if lacking:
        return result(lacking, False)
    n = sum(votes.values()) + (0 if native else count["uninformative"] + count["conflicting"])
    if n < rule.min_molecules:   # with a native gene, a molecule nobody can place may simply come from that gene
        return result("variant_not_observed" if not placed else "variant_matches_other_gene" if native
                      else "too_few_molecules_with_variant", False)
    winners = sorted(g for g, m in votes.items() if m >= rule.min_molecules)
    against = count["conflicting"] + sum(m for g, m in votes.items() if g not in winners)
    if not winners:
        return result("conflicting_molecules" if count["conflicting"] else "too_few_placed_molecules" if votes
                      else "copies_indistinguishable")
    if against > rule.max_conflict * (sum(votes.values()) + count["conflicting"]):
        return result("conflicting_molecules")
    possible = [c for c in keys if markers.gene[c] in winners]
    if len(winners) > 1:
        return result("variant_on_several_genes", genes=winners, alternatives=possible)
    single = collections.Counter(next(iter(f)) for f in fits[winners[0]] if len(f) == 1)
    if len(possible) > 1 and len(single) == 1 and next(iter(single.values())) >= rule.min_molecules:
        return result("copy_resolved", genes=winners, copy_key=next(iter(single)), alternatives=())
    return result("gene_resolved", genes=winners, alternatives=possible)


def why_lacking(own, kinds):
    return None if own else "repeat_longer_than_k" if kinds == {"repeat"} else "variant_has_no_own_sequence"


def assign_copy(event, copies, molecules, rule, background=(), convertible=(), native=()):
    """Assign one observed variant to a gene copy, or say why not.

    event: an Event, or one Event per flanking sequence when genes differ within k bases of the variant on both sides;
    with only one gene's flanks the variant cannot be seen on the others. copies: the competing Copy hypotheses, all
    genes together. background: other sequence the molecules could come from. convertible: sequences whose k-mers must
    not identify a gene, such as the exon 7 marker context. native: genes that normally have the variant's sequence."""
    k, events = rule.k, (event,) if isinstance(event, Event) else tuple(event)
    ref_k = union(allele_kmers(e, k, e.ref) for e in events)
    alt_k = union(allele_kmers(e, k, e.alt) for e in events)
    back = union(kmers(b, k) for b in background)
    markers = Markers(copies, k, rule.marker_share, back)
    exclude = ref_k | alt_k | union(kmers(s, k) for s in convertible)
    tell, kinds = telling(events, k)
    own = tell - ref_k - back
    hits, groups, _ = scan(molecules, own | set(markers.copies) | set(markers.genes), k)
    return decide(place(hits, own, markers, exclude), groups, markers, rule, native, why_lacking(own, kinds))


# ---- one arm's panel in one sample ----

@dataclasses.dataclass(frozen=True)
class Gene:
    name: str
    start: int   # 0-based half-open on the region sequence
    end: int
    strand: str


def locus_of(genes):
    names = {g.name for g in genes}
    locus = next((x for x in schema.LOCI if names <= set(schema.COPY_KEYS[x])), None)
    if locus is None or len(names) != len(genes):
        raise ValueError("genes must be distinct copy keys of one locus")
    return locus


def lift_table(R, a, b):
    """{position in gene a: (position in gene b, same strand?)} from an alignment of the two reference copies."""
    import mappy
    hits = [h for h in mappy.Aligner(seq=R[b.start:b.end], preset="asm20", extra_flags=0x4000000).map(R[a.start:a.end])
            if h.is_primary]
    out = {}
    for h in hits[:1]:
        r, q = h.r_st, 0
        for n, op in h.cigar:
            if op in (7, 8):
                for i in range(n):
                    j = h.q_st + q + i if h.strand == 1 else h.q_en - 1 - q - i
                    out[a.start + j] = (b.start + r + i, h.strand == 1)
            r += n * (op in (2, 7, 8)); q += n * (op in (1, 7, 8))
    return out


def lift(R, table, s, e, alt):
    """The change R[s:e] -> alt at the matching place of another gene, as (start, end, alt), or None."""
    ends = [table.get(i) for i in range(s - 1, e + 1)]
    if None in ends or len({x[1] for x in ends}) != 1:
        return None
    pos, same = [x[0] for x in ends], ends[0][1]
    if any(y - x != (1 if same else -1) for x, y in zip(pos, pos[1:])):
        return None
    return (pos[0] + 1, pos[-1], alt) if same else (pos[-1] + 1, pos[0], alt.translate(COMP)[::-1])


def unknown_spans(g, x, spans):
    """Where, inside gene g, the export does not say what a haplotype carries: missing, unphased or unresolved
    genotypes, calls that reach across an end of the gene, and what lies outside `spans` when that is known."""
    out = [y[:2] for f in ("missing", "unphased", "unusable") for y in x[f]]
    out += [c[:2] for c in x["calls"] if c[0] < g.start < c[1] or c[0] < g.end < c[1]]
    if spans is not None:
        at = g.start
        for a, b in [*sorted(spans), (g.end, g.end)]:
            if at < a:
                out.append((at, a))
            at = max(at, b)
    merged = []
    for a, b in sorted((max(a, g.start), min(b, g.end)) for a, b in out if a < g.end and g.start < b):
        if merged and a <= merged[-1][1]:
            merged[-1][1] = max(b, merged[-1][1])
        else:
            merged.append([a, b])
    return merged


def spell(R, lo, hi, calls, gaps):
    """R[lo:hi] as a haplotype carries it, GRCh38's bases where it is unknown, and those stretches in the new sequence."""
    seq, used, _ = compose(R, lo, hi, calls)
    grown = lambda x: x - lo + sum(len(c[3]) - len(c[2]) for c in used if c[1] <= x)  # noqa: E731
    return seq, [(grown(a), grown(b)) for a, b in gaps]


def known_calls(lo, hi, x, spans):
    """(calls inside R[lo:hi] that touch nothing unknown, unknown stretches) of one haplotype."""
    gaps = unknown_spans(Gene("", lo, hi, "+"), x, spans)
    return sorted(c for c in x["calls"] if lo <= c[0] and c[1] <= hi
                  and not any(c[0] < b and a < c[1] for a, b in gaps)), gaps


def touches(q, d, unknown):
    """Whether a difference (position, bases of q, other bases) can also be written at an unknown stretch of q."""
    return any(s <= b and a <= e for s, e, _ in places(q, d[0], d[0] + len(d[1]), d[2]) for a, b in unknown)


def name_by_flank(R, genes, q, flank, unknown=()):
    """The gene whose GRCh38 sequence fits q, the `flank` bases past the 3' end of a copy, with at least MARGIN fewer
    differences than the other's, or None: the reference's rule for SMN (reference.name_smn_copies). Differences at
    `unknown` stretches of q count for neither gene."""
    n = {}
    for o in genes:
        diffs, unread = variant_count.differences(q, R[o.end:o.end + flank])
        if unread:
            return None
        n[o.name] = sum(not touches(q, d, unknown) for d in diffs)
    best, other = sorted(n, key=n.get)[:2]
    return best if n[best] + variant_count.MARGIN <= n[other] else None


def name_copy(R, genes, x, spans, g, flank):
    """name_by_flank() for the panel copy in gene g's window, from what the export says of its haplotype (x) alone."""
    q, unknown = spell(R, g.end, g.end + flank, *known_calls(g.end, g.end + flank, x, spans))
    return name_by_flank(R, genes, q, flank, unknown)


def on_gene(R, g, h, calls, gaps):
    """A copy that lies in gene g's window, written as changes of gene h: (calls, unknown stretches, unread stretches).
    An unread stretch has no alignment with h; it becomes unknown, and the caller counts it."""
    q, unknown = spell(R, g.start, g.end, calls, gaps)
    diffs, unread = variant_count.differences(q, R[h.start:h.end])
    steps = sorted([(p, p + len(a), len(b) - len(a)) for p, a, b in diffs] + unread)
    at = lambda a, b: h.start + a + sum(d for s, e, d in steps if (s, e) < (a, b))  # noqa: E731
    out, open_ = [], [(at(a, b), at(a, b) + b - a + d) for a, b, d in unread]
    for a, b in unknown:   # an end inside a difference takes in the whole difference
        a = min([s for s, e, _ in steps if s < a < e], default=a)
        b = max([e for s, e, _ in steps if s < b < e], default=b)
        open_.append(sorted((h.start + a + sum(d for s, e, d in steps if e <= a), h.start + b + sum(d for s, e, d in steps if s < b))))
    for p, a, b in diffs:
        s = at(p, p + len(a))
        if touches(q, (p, a, b), unknown):
            open_.append((s, s + len(b)))
        else:
            out.append((s, s + len(b), b, a))
    merged = []
    for a, b in sorted(map(tuple, open_)):
        if merged and a <= merged[-1][1]:
            merged[-1][1] = max(b, merged[-1][1])
        else:
            merged.append([a, b])
    return sorted(out), merged, unread


def panel_hypotheses(R, genes, export, k, covered=None, name_flank=0):
    """(copies, {(gene, start, end, alt): {(left, right) flanks}}, counts) that one arm's export implies.

    export: arms.read_export(). Where the export does not say what a panel haplotype carries, its copy holds N, and
    Copy.maybe holds what the gene's other copies have there, so the gap never counts as evidence that the copy lacks
    a k-mer. Only a copy that is unknown from end to end is dropped. Arms differ in how much they leave open, and
    dropping a 28 kb copy for one missing genotype would turn that into a loss of whole copies.

    A copy belongs to the gene in whose GRCh38 window it lies. With name_flank it is named by that many bases past its 3'
    end instead (name_copy), and a copy of the other gene is written as changes of the gene it belongs to. A copy without
    a name has paralog None: what it carries is looked for, but it marks no gene and stops its k-mers from marking one."""
    if name_flank and any(g.strand != "+" or g.end + name_flank > len(R) for g in genes):
        raise ValueError("naming copies by what follows them needs genes on the + strand and the region past their ends")
    seqs, units = {}, collections.defaultdict(set)
    n = collections.Counter(copies_dropped=0, copies_used=0, copies_partly_unknown=0, unknown_bp=0, calls_skipped=0,
                            calls_beside_unknown=0)
    by, members = {g.name: g for g in genes}, {g.name: [] for g in genes}   # (gene or None, calls, unknown stretches)
    names = {g.name: collections.Counter() for g in genes}
    for g in genes:
        for hap, x in sorted(export.items()):
            spans = None if covered is None else covered.get(hap, [])
            calls, gaps = known_calls(g.start, g.end, x, spans)
            if gaps == [[g.start, g.end]]:
                n["copies_dropped"] += 1; continue
            n["copies_used"] += 1; n["copies_partly_unknown"] += bool(gaps)
            n["unknown_bp"] += sum(b - a for a, b in gaps)
            name = name_copy(R, genes, x, spans, g, name_flank) if name_flank else g.name
            names[g.name][name or "unnamed"] += 1
            if name not in (g.name, None):
                n["calls_skipped"] += len(compose(R, g.start, g.end, calls)[2])
                calls, gaps, unread = on_gene(R, g, by[name], calls, gaps)
                n["stretches_not_written_on_named_gene"] += len(unread)
                n["bp_not_written_on_named_gene"] += sum(b - a for a, b, _ in unread)
            members[name or g.name].append((name, calls, gaps))
    for g in genes:
        seqs[(g.name, R[g.start:g.end], frozenset())] = None   # GRCh38 is a hypothesis too
        full = [(name, sorted(calls + [(a, b, R[a:b], "N" * (b - a)) for a, b in gaps if a < b], key=lambda c: c[:2]), gaps)
                for name, calls, gaps in members[g.name]]
        there = {}
        for a, b in {tuple(y) for _, _, gaps in full for y in gaps}:
            lo, hi = max(g.start, a - k + 1), min(g.end, b + k - 1)
            there[(a, b)] = union(kmers(x, k) for x in {
                compose(R, lo, hi, [c for c in calls if lo <= c[0] and c[1] <= hi])[0] for calls in [[], *(m[1] for m in full)]})
        for name, calls, gaps in full:
            seq, used, skipped = compose(R, g.start, g.end, calls)
            n["calls_skipped"] += len(skipped)
            seqs[(name, seq, frozenset(union(there[tuple(y)] for y in gaps)))] = None
            shift = -g.start
            for c in used:
                s, e, alt = trim(c[0], c[2], c[3])
                at = s + shift
                shift += len(c[3]) - len(c[2])
                if "N" in alt:
                    continue
                left = seq[max(0, at - FLANK):at].rpartition("N")[2]
                right = seq[at + len(alt):at + len(alt) + FLANK].partition("N")[0]
                if min(len(left), len(right)) < EDGE:
                    n["calls_beside_unknown"] += 1; continue
                units[(g.name, s, e, alt)].add((left, right))
    num = collections.Counter()
    copies = []
    for name, seq, maybe in seqs:
        copies.append(Copy(f"{name or 'unnamed'}.{num[name]}", name, seq, maybe)); num[name] += 1
    stats = dict(n)
    if name_flank:
        stats["copies_by_window_and_name"] = {w: dict(sorted(x.items())) for w, x in names.items()}
        for key in ("stretches_not_written_on_named_gene", "bp_not_written_on_named_gene"):
            stats.setdefault(key, 0)
    return copies, dict(units), stats


def places(R, s, e, alt, lo=0, hi=None):
    """Every equal placement, inside R[lo:hi], of a trimmed insertion or deletion, first to last; any other change as it is."""
    if (e > s) == bool(alt):
        return [(s, e, alt)]
    x, hi = alt or R[s:e], len(R) if hi is None else hi
    while s > lo and R[s - 1] == x[-1]:
        x, s, e = x[-1] + x[:-1], s - 1, e - 1
    out = [(s, e, x if alt else "")]
    while e < hi and R[e] == x[0]:
        x, s, e = x[1:] + x[0], s + 1, e + 1
        out.append((s, e, x if alt else ""))
    return out


def families(R, genes, units):
    """Join units that are one change: written at equal places of a repeat, or seen on homologous places of several genes.
    Each family is {"at": {gene: (start, end, alt)}, "panel": genes whose panel has it, "native": genes with that
    sequence in GRCh38, "events": the change with every flank it was seen in}. "at" keeps one position per gene, the
    first of the equal places, so a change has one row per gene however the exports write it. A change is carried over to
    another gene from the first of its equal places that has a match there, so equal records go to the same place."""
    by = {g.name: g for g in genes}
    tables = {(a.name, b.name): lift_table(R, a, b) for a in genes for b in genes if a != b}
    out, seen = [], {}
    for (name, s, e, alt), flanks in sorted(units.items()):
        equal = places(R, s, e, alt, by[name].start, by[name].end)
        at = {name: equal[0]}
        for g in genes:
            if g.name != name:
                x = next((x for y in equal for x in [lift(R, tables[(name, g.name)], *y)] if x), None)
                if x:
                    at[g.name] = places(R, *x, g.start, g.end)[0]
        same = sorted({seen[y] for y in at.items() if y in seen})
        if not same:
            same = [len(out)]; out.append({"at": {}, "panel": set(), "native": set(), "events": set()})
        i, f = same[0], out[same[0]]
        for j in same[1:]:   # this unit shows that two families are one
            for g, x in out[j]["at"].items():
                f["at"].setdefault(g, x)
            for part in ("panel", "native", "events"):
                f[part] |= out[j][part]
            seen.update({y: i for y, m in seen.items() if m == j}); out[j] = None
        f["panel"].add(name)
        f["events"].update(Event(left, R[s:e], alt, right) for left, right in flanks)
        for g, (s2, e2, alt2) in at.items():
            f["at"].setdefault(g, (s2, e2, alt2)); seen[(g, (s2, e2, alt2))] = i
            if R[s2:e2] == alt2:
                f["native"].add(g)
            else:
                lo, hi = by[g].start, by[g].end
                f["events"].add(Event(R[max(lo, s2 - FLANK):s2], R[s2:e2], alt2, R[e2:min(hi, e2 + FLANK)]))
    return [f for f in out if f]


def whole(x, gap):
    n = int(x + 0.5)
    return n if abs(x - n) <= gap else None


def prepare(R, genes, export, rule, covered=None, controls=(), background=(), background_kmers=None, convertible=(),
            name_flank=0, veto=True):
    """Everything the readout looks for, before any read is opened. prepare(...)["wanted"], built without
    background_kmers, is the list to count genome-wide."""
    k = rule.k
    copies, units, stats = panel_hypotheses(R, genes, export, k, covered, name_flank)
    fams = families(R, genes, units)
    rest, at = [], 0
    for g in sorted(genes, key=lambda g: g.start):
        rest.append(R[at:g.start + k - 1]); at = max(at, g.end - k + 1)
    back = union(kmers(b, k) for b in [*rest, R[at:], *background]) | set(background_kmers or ())
    gene_back = back | union(kmers(c, k) for c in controls)   # reads of the control windows are fetched too
    markers = Markers(copies, k, rule.marker_share, gene_back, veto)
    in_ref = {g.name: kmers(R[g.start:g.end], k) for g in genes}
    conv = union(kmers(s, k) for s in convertible)
    touched = set()
    for f in fams:
        ref_k = union(allele_kmers(e, k, e.ref) for e in f["events"])
        alt_k = union(allele_kmers(e, k, e.alt) for e in f["events"])
        plain = [v for g, v in in_ref.items() if g not in f["native"]]
        tell, f["kinds"] = telling(f["events"], k)
        fits = {x for x in alt_k - ref_k if x not in gene_back and not any(x in v for v in plain)}
        f["alt_k"], f["own"], f["hint"] = alt_k, fits & tell, fits - tell   # hint: fits this allele and others
        f["ref_own"] = {x for x in ref_k - alt_k if x not in gene_back}
        f["exclude"] = ref_k | alt_k | conv
        touched |= ref_k | alt_k
    for f in fams:   # a part of a long allele says nothing when another panel allele at the place has it too
        if "partial" in f["kinds"]:
            near = [o for o in fams if o is not f and any(
                g in o["at"] and s <= o["at"][g][1] and o["at"][g][0] <= e for g, (s, e, _) in f["at"].items())]
            shared = f["own"] & union(o["alt_k"] for o in near)
            f["own"] -= shared; f["hint"] |= shared
    n = collections.Counter(x for c in controls for x in kmer_list(c, k))
    ctl = {x for x, m in n.items() if m == 1 and x not in back and not any(x in v for v in in_ref.values())}
    size = collections.Counter(c.paralog for c in copies)
    fixed = {g.name: [] for g in genes}   # k-mers every copy of the gene has, away from any panel variant
    for x, g in markers.genes.items():
        if sum(markers.gene[c] == g for c in markers.copies.get(x, ())) == size[g] and x not in touched and x not in conv:
            fixed[g].append(x)
    return {"copies": copies, "variants": len(units), "families": fams, "stats": stats, "markers": markers,
            "controls": ctl, "fixed": fixed,
            "wanted": union(f["own"] | f["hint"] | f["ref_own"] for f in fams) | set(markers.copies) | set(markers.genes) | ctl}


def readout(R, chrom, start, genes, export, molecules, rule, row, covered=None, controls=(), background=(),
            background_kmers=None, convertible=(), name_flank=0, veto=True, build="GRCh38", prepared=None, answer=None):
    """Predictions for every variant of one arm's panel. Returns (prediction rows, execution rows, report).

    R, start: the region's reference sequence and its 0-based start on chrom. genes: [Gene], every competing gene.
    row: schema_version, run_id, specimen_key, arm and replicate for the rows. controls: sequences present in two
    copies per person. background: other sequence reads may come from, besides the rest of the region.
    background_kmers: which of prepare()'s wanted k-mers a genome-wide count found elsewhere; None when not checked.
    prepared: prepare() of the same input. answer: outcomes() puts its own (Assignment, reference molecules, molecules
    with a part of the change) for a family here, in place of what the reads say."""
    names = {g.name for g in genes}
    locus = locus_of(genes)
    p = prepared or prepare(R, genes, export, rule, covered, controls, background, background_kmers, convertible,
                            name_flank, veto)
    copies, fams, markers, ctl = p["copies"], p["families"], p["markers"], p["controls"]
    hits, groups, depth = scan(molecules, p["wanted"], rule.k)
    having = collections.defaultdict(set)
    for mid, ks in hits.items():
        for x in ks:
            having[x].add(mid)

    def placed_with(ks, exclude):
        return place({m: hits[m] for m in sorted(union(having[x] for x in ks if x in having))}, ks, markers, exclude)

    # depth: how many copies of each gene, in units of half the two-copy control
    one = statistics.median(depth[x] for x in ctl) / 2 if len(ctl) >= rule.min_markers else 0
    dosage = {}
    for g, ks in sorted(p["fixed"].items()):
        est = statistics.median(depth[x] for x in ks) / one if one and len(ks) >= rule.min_markers else None
        dosage[g] = {"estimate": None if est is None else round(est, 3), "markers": len(ks),
                     "copies": None if est is None else whole(est, rule.max_copy_gap)}

    rows = []
    reasons, unsure = collections.Counter(), 0
    for f in fams:
        a = decide(placed_with(f["own"], f["exclude"]), groups, markers, rule, f["native"],
                   why_lacking(f["own"], f["kinds"]))
        reasons[a.reason] += 1
        if a.paralogs and markers.unnamed:
            sure = decide(placed_with(f["own"], f["exclude"] | markers.unnamed), groups, markers, rule, f["native"])
            unsure += sure.paralogs != a.paralogs
        refs, hints = (collections.Counter(next(iter(g)) for g, _ in placed_with(f[x], f["exclude"]).values()
                                           if len(g) == 1) for x in ("ref_own", "hint"))
        if answer:
            a, refs, hints = answer(f)
        base_flags = ["phase_not_established"] + (["background_region_only"] if background_kmers is None else [])
        if "partial" in f["kinds"]:
            base_flags.append("allele_not_spanned")
        if f["native"]:
            base_flags.append("other_gene_has_same_sequence")
        dose, dose_flag = None, None
        if a.detected:
            if not one:
                dose_flag = "no_depth_control"
            elif len(a.paralogs) != 1 or f["native"]:
                dose_flag = "dose_not_separable"
            else:
                dose = whole(statistics.median(depth[x] for x in f["own"]) / one, rule.max_copy_gap)
                n = dosage[a.paralogs[0]]["copies"]
                if not dose:
                    dose, dose_flag = None, "dose_unresolved"
                elif n is not None and dose > n:
                    dose, dose_flag = None, "dose_exceeds_gene_copies"

        def emit(gene, status, reason, value=None, placed=False, f=f, a=a, flags=tuple(base_flags), dose=None):
            s, e, alt = f["at"][gene]
            flags = list(flags)
            if placed:
                n = dosage[gene]["copies"]
                flags += ["gene_copies_unresolved"] if n is None else ["gene_not_two_copies"] if n != 2 else []
            small = max(len(alt), e - s) < 50   # the scorer's rule (match.py)
            rows.append(dict(row, locus=locus, endpoint=f"{locus.lower()}.{'small_variant' if small else 'sv'}",
                             prediction_key=f"{gene}:{start + s}:{start + e}:{alt or '-'}", status=status, value=value,
                             alternatives=None, dose=dose, copy_key=gene if placed else None,
                             copy_level="paralog" if placed else "none",
                             resolution="resolved" if placed else "partial" if status == "called" else "unresolved",
                             variant=dict(build=build, contig=chrom, start=start + s, end=start + e, ref=R[s:e], alt=alt,
                                          strand=next(g.strand for g in genes if g.name == gene)),
                             phase_set=None, haplotypes=None, confidence=None, reason_code=reason, qc_flags=flags,
                             scope="in_panel" if gene in f["panel"] else "out_of_panel", native_digest=None))

        first = sorted(f["panel"])[0]
        more = tuple(base_flags) + ((dose_flag,) if dose_flag else ())
        if a.detected and not a.paralogs:
            emit(first, "called", a.reason, "present", flags=more)
            continue
        here = [g for g in a.paralogs if g in f["at"]]
        if len(here) < len(a.paralogs):   # placed on a gene where the change has no matching position
            more += ("also_on_a_gene_without_position",) if here else ()
            if not here:
                emit(first, "called", "no_position_on_assigned_gene", "present", flags=more)
        for g in here:   # one row per gene: a gene with a position is never also the stand-in for one without
            emit(g, "called", a.reason, "present", True, flags=more, dose=dose)
        for g in sorted(f["panel"] - set(a.paralogs) - ({first} if a.paralogs and not here else set())):
            if refs[g] >= rule.min_ref_molecules and not a.votes.get(g) and f["own"]:
                if hints[g] >= rule.min_molecules:   # part of the variant was read there, but not all of it
                    emit(g, "no_call", "similar_allele_seen")
                else:
                    emit(g, "called", "only_reference_molecules", "absent", True)
            else:
                emit(g, "no_call", "variant_on_other_gene" if a.paralogs else a.reason)
    execution = []
    for end, (loc, kind, _) in schema.ENDPOINTS.items():
        if loc == locus:
            ok = kind == "event"
            execution.append(dict(row, locus=locus, endpoint=end, status="called" if ok else "unsupported",
                                  reason_code=None if ok else "arm_does_not_produce_this_endpoint"))
    report = {"panel": dict(p["stats"], copies=len(copies), variants=p["variants"], variant_families=len(fams)),
              "gene_depth": dosage, "molecules_with_a_wanted_kmer": len(hits), "reasons": dict(reasons),
              **({"changes_placed_only_with_markers_an_unnamed_copy_has": unsure} if name_flank else {}),
              "genes_without_a_marker": sorted(names - set(markers.genes.values())),
              "background": "region only" if background_kmers is None else "genome-wide k-mer list",
              "rule": dataclasses.asdict(rule), "rule_sha256": rule.digest()}
    return schema.validate_table("prediction", rows), schema.validate_table("execution", execution), report


def outcomes(R, chrom, start, genes, export, rule, row, **given):
    """Send every answer the reads could give for every change of the panel through readout() and its checks, without
    reads. Returns (answers tried, problems, panel), so that a run cannot stop on a row that no test had. panel: counts
    that need no reads either. Its k-mers that mark a gene are an upper limit, before the genome-wide count, and are given
    with and without the veto of copies that have no name."""
    p = prepare(R, genes, export, rule, **given)
    known = set(p["markers"].copies) | set(p["markers"].genes)   # not in the rest of the region
    mark = {v: collections.Counter(g for x, g in Markers(p["copies"], rule.k, rule.marker_share, veto=v).genes.items() if x in known)
            for v in (True, False)}
    panel = dict(p["stats"], copies=len(p["copies"]), variants=p["variants"], variant_families=len(p["families"]),
                 kmers_that_mark={g.name: mark[True][g.name] for g in genes},
                 kmers_that_mark_without_the_veto={g.name: mark[False][g.name] for g in genes})
    names, by = sorted(g.name for g in genes), {g.name: g for g in genes}
    problems, tried = [], 0
    if sum(len(f["panel"]) for f in p["families"]) > sum(len(set(f["panel"]) & set(f["at"])) for f in p["families"]):
        problems.append("a panel change has no position on its own gene")
    for n in range(len(names) + 1):
        for on in itertools.combinations(names, n):
            for detected, seen in itertools.product((True, False) if not on else (True,), (0, rule.min_ref_molecules)):
                def answer(f):
                    placed = tuple(g for g in on if g not in f["native"])   # decide() never names a native gene
                    a = Assignment(detected, placed, None, (), "outcome_check", {g: rule.min_molecules for g in placed}, {}, ())
                    return a, dict.fromkeys(names, seen), dict.fromkeys(names, 0)
                tried += 1
                try:
                    rows = readout(R, chrom, start, genes, export, (), rule, row, prepared=p, answer=answer, **given)[0]
                except (ValueError, KeyError) as err:
                    problems.append(f"genes {on}, detected {detected}: {type(err).__name__}: {err}"); continue
                keys = collections.Counter((g, *places(R, v["start"] - start, v["end"] - start, v["alt"], by[g].start, by[g].end)[0])
                                           for r in rows for v in [r["variant"]] for g in [r["prediction_key"].split(":")[0]])
                problems += [f"genes {on}: one change has two rows: {x[0]}:{start + x[1]}" for x, m in keys.items() if m > 1]
    return tried, sorted(set(problems)), panel
