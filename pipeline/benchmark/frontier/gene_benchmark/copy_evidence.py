#!/usr/bin/env python3
"""What a haplotype carries at a site, and which gene copy a variant sits on, with "cannot tell" kept as an answer.

    site_state(records, pos0, hap, covered, masked)   one haplotype at one site, as (state, base, reason)
    assign_copy(event, copies, molecules, ...)        the copy an observed variant belongs to, from linked molecules
    prediction_rows(assignment, base, ...)            the same as schema.py "prediction" rows

Two rules hold throughout. A site with no record is reference only when the caller says the haplotype was compared
there. A copy is named only when molecules carrying the variant also carry sequence that the other copies lack; the
variant's own bases, and any marker the caller lists as convertible, never count as that sequence.

The evidence rule is the simple comparator the plan asks for (B03). It models neither depth nor dosage: B07 adds
that, and until then Assignment.dosage is always None. The thresholds have no defaults because they must be chosen
on development data. Copies taken from a panel are hypotheses about the sample, which `basis` records.
"""
import collections
import dataclasses
import gzip
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from gene_benchmark import schema  # noqa: E402
from heldout import trim  # noqa: E402

COMP = str.maketrans("ACGTN", "TGCAN")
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


# ---- which copy ----

@dataclasses.dataclass(frozen=True)
class Copy:
    key: str       # one physical copy in the hypothesis, e.g. "SMN1.a"
    paralog: str   # its gene, a schema.COPY_KEYS value
    seq: str


@dataclasses.dataclass(frozen=True)
class Event:
    """A small variant with its flanking sequence, all on one strand."""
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
    copy_key: str             # the physical copy, or None
    alternatives: tuple       # copies still possible when no gene, or no single copy, is resolved
    reason: str
    votes: dict               # gene -> molecules that carry the variant and fit only that gene
    molecules: dict           # counts: with_event, informative, uninformative, conflicting
    native_paralogs: tuple    # genes whose hypothesis sequence already has the variant's sequence
    evidence_groups: tuple
    basis: str
    dosage: object = None     # not modelled here


def kmers(seq, k):
    """Strand-neutral k-mers without N."""
    seq = seq.upper()
    rc = seq.translate(COMP)[::-1]
    n = len(seq)
    return {min(seq[i:i + k], rc[n - k - i:n - i]) for i in range(n - k + 1) if "N" not in seq[i:i + k]}


def copy_markers(copies, k, background=(), exclude=frozenset()):
    """{k-mer: keys of the copies that have it}, for k-mers some copies lack and the background sequences never have."""
    where = collections.defaultdict(set)
    for c in copies:
        for x in kmers(c.seq, k):
            where[x].add(c.key)
    drop = set(exclude).union(*(kmers(b, k) for b in background))
    return {x: frozenset(v) for x, v in where.items() if len(v) < len(copies) and x not in drop}


def indistinguishable(copies, k, background=(), exclude=frozenset()):
    """Groups of two or more copies that no marker tells apart."""
    sig = {c.key: set() for c in copies}
    for x, keys in copy_markers(copies, k, background, exclude).items():
        for key in keys:
            sig[key].add(x)
    groups = collections.defaultdict(list)
    for key, s in sig.items():
        groups[frozenset(s)].append(key)
    return sorted(tuple(sorted(g)) for g in groups.values() if len(g) > 1)


def allele_kmers(event, k, allele):
    """k-mers that contain the allele: a base of it, or the junction when it is empty."""
    left, right = event.left[-(k - 1):].upper(), event.right[:k - 1].upper()
    s = left + allele.upper() + right
    a, b = len(left), len(left) + len(allele)
    hit = range(max(0, a - k + 1), min(len(s) - k, b - 1) + 1) if allele else range(max(0, a - k + 1), min(len(s) - k, a - 1) + 1)
    return set().union(*(kmers(s[i:i + k], k) for i in hit))


def assign_copy(event, copies, molecules, k, min_molecules, max_conflict, background=(), convertible=(), basis="panel_hypothesis"):
    """Assign an observed variant to a gene copy, or say why not.

    event: an Event, or one Event per flanking sequence when copies differ within k bases of the variant on
    both sides; with only one gene's flanks the variant cannot be seen on the others. copies: the competing Copy hypotheses, all genes together. background: other sequence the molecules could come
    from. min_molecules: molecules needed to call the variant and to name a copy. max_conflict: largest share, among
    molecules that fit one gene or none, allowed to disagree with the answer. convertible: sequences whose k-mers must not identify a gene, such as
    the exon 7 marker context."""
    keys = [c.key for c in copies]
    if len(set(keys)) != len(keys) or not copies:
        raise ValueError("copies need distinct keys")
    if min_molecules < 1 or not 0 <= max_conflict < 0.5:
        raise ValueError("min_molecules must be at least 1 and max_conflict in [0, 0.5)")
    gene = {c.key: c.paralog for c in copies}
    events = (event,) if isinstance(event, Event) else tuple(event)
    ref_k = set().union(*(allele_kmers(e, k, e.ref) for e in events))
    alt_k = set().union(*(allele_kmers(e, k, e.alt) for e in events))
    back = set().union(*(kmers(b, k) for b in background))
    own = alt_k - ref_k - back
    markers = copy_markers(copies, k, background, ref_k | alt_k | set().union(*(kmers(s, k) for s in convertible)))
    native = tuple(sorted({c.paralog for c in copies if own & kmers(c.seq, k)}))

    merged, groups_of = collections.defaultdict(set), {}
    for m in molecules:     # the same molecule given twice is one piece of evidence
        if groups_of.setdefault(m.id, m.evidence_group) != m.evidence_group:
            raise ValueError("one molecule id in two evidence groups")
        for s in m.seqs:
            merged[m.id] |= kmers(s, k)
    fits, count = [], collections.Counter(with_event=0, informative=0, uninformative=0, conflicting=0)
    groups = set()
    for mid, ks in sorted(merged.items()):
        if not ks & own:
            continue
        count["with_event"] += 1; groups.add(groups_of[mid])
        sets = [markers[x] for x in ks if x in markers]
        if not sets:
            count["uninformative"] += 1; continue
        count["informative"] += 1
        fit = frozenset.intersection(*sets)
        if fit:
            fits.append(fit)
        else:
            count["conflicting"] += 1
    votes = collections.Counter()
    for fit in fits:
        genes = {gene[x] for x in fit}
        if len(genes) == 1:
            votes[genes.pop()] += 1

    def result(reason, paralogs=(), copy_key=None, alternatives=(), detected=True):
        return Assignment(detected, tuple(paralogs), copy_key, tuple(sorted(alternatives)), reason,
                          dict(sorted(votes.items())), dict(count), native, tuple(sorted(groups)), basis)

    if not own:
        return result("variant_has_no_own_sequence", detected=False, alternatives=keys)
    if count["with_event"] < min_molecules:
        return result("variant_not_observed" if not count["with_event"] else "too_few_molecules_with_variant",
                      detected=False, alternatives=keys)
    winners = sorted(g for g, n in votes.items() if n >= min_molecules)
    against = count["conflicting"] + sum(n for g, n in votes.items() if g not in winners)
    if not winners:
        reason = ("copies_indistinguishable" if not sum(votes.values()) and not count["conflicting"]
                  else "conflicting_molecules" if count["conflicting"] else "too_few_informative_molecules")
        return result(reason, alternatives=keys)
    if against > max_conflict * (sum(votes.values()) + count["conflicting"]):
        return result("conflicting_molecules", alternatives=keys)
    if len(winners) > 1:
        return result("variant_on_several_genes", winners, alternatives=[x for x in keys if gene[x] in winners])
    single = collections.Counter(next(iter(f)) for f in fits if len(f) == 1 and gene[next(iter(f))] == winners[0])
    here = [x for x in keys if gene[x] == winners[0]]
    if len(here) == 1:   # the only copy of this gene in the hypothesis, which does not show the sample has only one
        return result("gene_resolved", winners, alternatives=here)
    if len(single) == 1 and next(iter(single.values())) >= min_molecules:
        return result("copy_resolved", winners, next(iter(single)))
    return result("gene_resolved_copy_ambiguous", winners, alternatives=here)


def prediction_rows(a, base, variant):
    """schema "prediction" rows for one assignment: one row per assigned gene, or a single row without a copy.
    base: the row's key and run fields (schema_version, run_id, specimen_key, locus, endpoint, arm, replicate,
    prediction_key, scope, native_digest)."""
    row = dict(base, value=None, alternatives=None, variant=variant, dose=a.dosage, copy_key=None, copy_level="none",
               phase_set=None, haplotypes=None, confidence=None, qc_flags=None, resolution="unresolved", reason_code=a.reason, status="no_call")
    if a.detected:
        row.update(status="called", value="present", resolution="partial")
    out = [row]
    if a.detected and a.paralogs:
        many = len(a.paralogs) > 1
        out = [dict(row, copy_key=g, copy_level="physical_copy" if a.copy_key else "paralog", resolution="resolved",
                    prediction_key=f"{base['prediction_key']}.{g}" if many else base["prediction_key"]) for g in a.paralogs]
    return schema.validate_table("prediction", out)
