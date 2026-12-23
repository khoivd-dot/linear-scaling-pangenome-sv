#!/usr/bin/env python3
"""B02 of the gene benchmark: rules for an independent reference, fixed before any label is opened.

    name_smn_copies(haplotype)      which gene each SMN copy of one assembled haplotype is, from its place
    name_cyp2d6_copy(...)           the schema copy key of one CYP2D copy, from the origin of its two ends
    grade(facts)                    what a piece of evidence may support, from what it shares with the tested methods
    callable_mask(...)              where a donor's reference is complete enough to call a change absent
    settle(votes)                   the outcome of two reviewers, and a third where they differ
    check_reference(rows, masks)    refuse reference rows that claim more than their evidence

The reasons and the reviewer rubric are in docs/frontier/FRONTIER_GENE_REFERENCE.md. Nothing here reads the output of a
tested method. Reasons are lower_snake_case codes; coordinates are GRCh38, 0-based half-open.
"""
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gene_benchmark import schema  # noqa: E402

SMN = schema.COPY_KEYS["SMN"]
COUNTED_BY = ("counted_by_marker", "counted_by_location")   # the two meanings of an SMN1 count, kept in uncertainty
PRESENCE = ("present", "absent", "cannot_tell")
# What grade() must be told. None means not checked, and stops the grading.
FACTS = ("synthetic", "donor_or_relative_in_panel", "uses_tested_reads", "uses_tested_method", "measures")


def name_smn_copies(haplotype):
    """[(copy_key or None, reason, flags)] for the copies of one haplotype, in GRCh38 order (centromere to telomere).

    haplotype: {"anchored": the contig reaches non-duplicated sequence on both sides without a flagged error,
    "copies": [{"strand", "left", "right", "marker"}]}. left and right name the gene whose usual surroundings that
    flank matches, or None. marker is the gene its exon 7 base suggests, or None. The marker never decides.
    """
    copies = haplotype["copies"]
    for c in copies:
        if c["strand"] not in ("+", "-") or {c["left"], c["right"], c["marker"]} - {*SMN, None}:
            raise ValueError("bad copy description")
    if not haplotype["anchored"]:
        return [(None, "contig_not_anchored", []) for _ in copies]
    # Two copies in the reference order are named by place, SMN2 first and SMN1 last, unless both flanks of a copy match
    # the other gene: a deleted SMN1 beside a doubled SMN2 looks the same from the order alone.
    placed = ("SMN2", "SMN1") if [c["strand"] for c in copies] == ["+", "+"] else (None,) * len(copies)
    out = []
    for c, place in zip(copies, placed):
        flanks = {c["left"], c["right"]}
        if place and None not in flanks and place not in flanks:
            out.append((None, "place_and_flanks_disagree", []))
            continue
        gene = place or (flanks.pop() if len(flanks) == 1 else None)
        if gene is None:
            out.append((None, "flank_unknown" if None in (c["left"], c["right"]) else "flanks_disagree", []))
            continue
        flags = [f"{k}_of_other_gene" for k in ("left", "right", "marker") if c[k] not in (gene, None)]
        out.append((gene, "place" if place else "both_flanks", flags))
    return out


def name_cyp2d6_copy(five_prime, three_prime, spanned):
    """(copy key or None, reason). five_prime and three_prime: gene of origin of each end, or None when undecided.
    spanned: one molecule, or a contig without a flagged error, covers the whole copy and reaches unique sequence."""
    if not spanned:
        return None, "copy_not_spanned"
    if five_prime is None or three_prime is None:
        return None, "end_undecided"
    key = five_prime if five_prime == three_prime else f"{five_prime}::{three_prime}"
    if key not in schema.COPY_KEYS["CYP2D6"]:
        raise ValueError(f"unknown copy {key}")
    return key, "both_ends"


def grade(facts):
    """The schema evidence class. Only the independent classes can support an accuracy claim."""
    if set(facts) != set(FACTS) or facts["measures"] not in ("phased_sequence", "dosage", None):
        raise ValueError(f"facts must answer {FACTS}")
    if facts["synthetic"]:
        return "synthetic"
    open_facts = [f for f in FACTS if facts[f] is None]
    if open_facts:
        raise ValueError(f"not checked: {open_facts}")
    if facts["donor_or_relative_in_panel"]:
        return "source_assembly"
    if facts["uses_tested_reads"] or facts["uses_tested_method"]:
        return "shared_molecules"
    return "independent_phased" if facts["measures"] == "phased_sequence" else "independent_dosage"


def intersect(a, b):
    out = [[max(s, t), min(e, f)] for s, e in a for t, f in b]
    return sorted(i for i in out if i[0] < i[1])


def subtract(a, b):
    for t, f in b:
        a = [i for s, e in a for i in ([s, min(e, t)], [max(s, f), e]) if i[0] < i[1]]
    return sorted(a)


def callable_mask(windows, excluded, copies, independent_total):
    """({gene: intervals where an unlisted change is known to be absent}, reason).

    windows: {gene: [start, end]}. excluded: intervals left out for everyone. copies: every copy found in the donor,
    both haplotypes, as {"gene": key or None, "callable": [[start, end]] in that gene's coordinates}.
    independent_total: number of copies by a measurement the assembly did not contribute to, or None.
    A change is absent from a gene only if every copy of it was read, so one unread copy closes the whole interval, and
    a copy without a name or a missing copy closes every gene. A gene with no copy is open: nothing can lie on it.
    """
    empty = {g: [] for g in windows}
    if independent_total is None:
        return empty, "copy_number_not_checked"
    if independent_total != len(copies):
        return empty, "copy_number_disagrees"
    if any(c["gene"] not in windows for c in copies):
        return empty, "copy_without_a_gene"
    out = {}
    for g, w in windows.items():
        out[g] = subtract([list(w)], excluded)
        for c in copies:
            if c["gene"] == g:
                out[g] = intersect(out[g], c["callable"])
    return out, "complete"


def settle(votes):
    """{"value", "copy_key", "resolution", "reason"} from two reviewers, or three where the first two differ.

    votes: [{"reviewer", "presence", "copy_key", "adequate"}]. A vote on inadequate evidence counts as cannot_tell.
    """
    if len(votes) not in (2, 3) or len({v["reviewer"] for v in votes}) != len(votes):
        raise ValueError("two or three different reviewers are needed")
    for v in votes:
        if v["presence"] not in PRESENCE or (v["copy_key"] is not None and v["presence"] != "present"):
            raise ValueError("bad vote")

    def top(xs):
        x, n = Counter(xs).most_common(1)[0]
        return x if n >= 2 else None

    def result(value, copy, resolution, reason):
        return {"value": value, "copy_key": copy, "resolution": resolution, "reason": reason}
    seen = [(v["presence"], v["copy_key"]) if v["adequate"] else ("cannot_tell", None) for v in votes]
    if len(votes) == 2 and seen[0] != seen[1]:
        return result(None, None, "unresolved", "third_reviewer_needed")
    presence = top([p for p, _ in seen])
    if presence in (None, "cannot_tell"):
        return result(None, None, "unresolved", "reviewers_differ" if presence is None else "evidence_inadequate")
    if presence == "absent":
        return result("absent", None, "resolved", "agreed")
    copy = top([c for p, c in seen if p == "present"])
    return result("present", copy, "resolved" if copy else "partial", "agreed" if copy else "copy_not_settled")


def check_reference(rows, masks):
    """Return the rows if none claims more than its evidence, else raise. masks: score.py's mask rows."""
    intervals = {(m["specimen_key"], m["endpoint"], m["callable_mask_id"]): m["intervals"] for m in masks}
    for r in schema.validate_table("reference", rows):
        kind = schema.ENDPOINTS[r["endpoint"]][1]
        if r["evidence"] == "independent_dosage" and kind not in ("counts", "dosage"):
            raise ValueError(f"{r['unit_key']}: a dosage assay cannot support {r['endpoint']}")
        if r["endpoint"] == "smn.gene_cn" and r["value"] is not None and r["uncertainty"] not in COUNTED_BY:
            raise ValueError(f"{r['unit_key']}: say how SMN1 was counted, one of {COUNTED_BY}")
        if r["value"] == "absent":
            v = r["variant"]
            where = intervals.get((r["specimen_key"], r["endpoint"], r["callable_mask_id"]), [])
            if v is None or not any(c == v["contig"] and s <= v["start"] and v["end"] <= e for c, s, e in where):
                raise ValueError(f"{r['unit_key']}: called absent outside its callable mask")
    return rows
