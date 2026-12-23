#!/usr/bin/env python3
"""B02 of the gene benchmark: masked evidence packets and practice cases with known answers for the two AI reviewers.

    review.py practice --out private/ [--seed 1]                                      12 invented SMN cases
    review.py grade --votes one.jsonl two.jsonl --answers private/answers.json        did both reviewers pass?

control_packets.py makes 12 more for each locus from real reads of HG002.

Khoa chose two Opus agents as reviewers on 2026-12-23. Each is a new agent that is given instructions() and the packets
and nothing else, in its own order, and neither sees the other's votes. Outcomes are reported as AI-reviewed. Packets of
real people and all votes stay outside the repository.
"""
import argparse
import json
import random
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gene_benchmark import reference, schema  # noqa: E402
from gene_benchmark.eligibility import outside_repo  # noqa: E402

MIN_MOLECULES = 4        # provisional, per copy; the final value is set on real controls
SITES = 39               # GRCh38 differences between the genes in the 10 kb past the 3' end
PASS_EXACT = 10          # of 12, and no answer that claims more than the evidence
CHECKLIST = ("independent_evidence", "spans_event_unflagged", "enough_molecules", "copy_named_by_rule",
             "no_sign_of_collapse_mixture_or_strand_error")

ENDS = {"SMN": ("after the 3' end",), "CYP2D6": ("5' end", "3' end")}      # where a copy is named
NAMED_BY = {
    "SMN": """by the {0} sites in the 10,000 bases after its 3' end where the reference SMN1 and SMN2 differ.
It is SMN1 if at least 10 more sites match SMN1 than SMN2, and the reverse for SMN2. Otherwise, or if its contig is not
anchored, it has no name. The exon 7 base never decides, because gene conversion can move it.""",
    "CYP2D6": """by the sites where the reference CYP2D6 and CYP2D7 differ at its two ends: {0} sites at the 5' end and
{1} at the 3' end. An end belongs to CYP2D6 if at least 10 more of its sites match CYP2D6 than CYP2D7, and the reverse
for CYP2D7. A copy whose ends belong to one gene has that gene's name. A copy whose ends belong to different genes is a
hybrid, written with the gene of the 5' end first: CYP2D6::CYP2D7 or CYP2D7::CYP2D6. If an end belongs to neither, or
the contig is not anchored, the copy has no name."""}


def instructions(locus="SMN", sites=(SITES,)):
    one, two = schema.COPY_KEYS[locus][:2]
    names = ", ".join(f'"{k}"' for k in schema.COPY_KEYS[locus])
    return f"""You are reviewing evidence about DNA changes at the {one}/{two} locus. Each packet is one change in one
person. Judge every packet by itself, from what it contains. Do not open any other file, do not look anything up, and do
not guess who the person is or which method reported the change. You may count the rows of a packet with a command.

{one} and {two} are nearly identical, and a person can have several copies of each. Every copy found by the assembly
is a row in the copy table. Every long molecule is a row in the molecule table, with the copy it aligns to. Zeros in
all its site columns mean that it does not reach those sites. A molecule whose place is not certain fits another copy
as well, so it is no evidence for the copy it is listed under. Leave it out of every count.

How a copy is named: {NAMED_BY[locus].format(*sites)}

First answer the checklist with yes, no or not_assessable:
1. independent_evidence: the evidence shares no reads or method with the tested methods, and neither the person nor a
   relative is in the graph panel.
2. spans_event_unflagged: the sequence crosses the position without a flagged assembly error there.
3. enough_molecules: at least {MIN_MOLECULES} molecules with a certain place read the position on each copy your answer
   depends on. "present" depends on the copy with the change. "absent" depends on every copy.
4. copy_named_by_rule: the copy with the change has a name under the rule above. If no copy has it, answer for all.
5. no_sign_of_collapse_mixture_or_strand_error: nothing suggests that two copies were merged into one, that samples are
   mixed, or that the change is seen on one strand only. A copy that was merged shows both bases in similar numbers, or
   makes the independent copy count higher than the number of rows. One or two stray molecules among many are read
   errors. A strand error shows the change in most molecules of one strand and in almost none of the other.

The evidence is inadequate if 1, 2, 3 or 5 is no. If only 4 is no, it is still adequate to say the change is present,
without a copy.

Then answer:
- adequate: true or false.
- presence: "present", "absent" or "cannot_tell". Use "cannot_tell" when the evidence is inadequate. It is a full
  answer, and claiming more than the evidence shows is the worst error you can make.
- copy_key: {names} when the change is present on a copy with that name, else "none".
- reason: one or two sentences that name the rows you relied on.

Write one JSON object per packet, one per line, with the keys packet (its number, as text), checklist (an object with
the five names above), adequate, presence, copy_key and reason."""


FIELDS = {"packet", "checklist", "adequate", "presence", "copy_key", "reason"}
# Sample names, method names and cohort words that would unmask a packet. Every specialist's name is covered.
UNMASKS = re.compile(r"\b(HG|NA|GM)\d{5}\b|\bCHM13\b|graph export|path.?walk|deconstruct|\bvg\b|\barms?\b|minimap2|"
                     r"support rank|confidence|affected|carrier|control|practice|"
                     + "|".join(a[2].split(" (")[0] for a in schema.ARMS.values() if a[1] == "specialist"), re.I)


def packet(facts, key):
    """The masked text of one case. facts: see case(). Refuses text that names a person, a method or a cohort."""
    yes = {True: "yes", False: "no", None: "not checked"}
    locus, ref = facts["locus"], facts["ref"]
    one, two = schema.COPY_KEYS[locus][:2]
    ends = ENDS[locus] if len(ENDS[locus]) > 1 else ("",)
    sites = [f"{f'{end}: s' if end else 'S'}ites like {g}" for end in ends for g in (one, two)]
    marker = ["Exon 7 base"] if locus == "SMN" else []

    def table(head, rows):
        return "\n".join("| " + " | ".join(map(str, r)) + " |" for r in [head, ["---"] * len(head), *rows])
    copies = table(["Copy", "Contig anchored", "Assembly error flagged at the position", "Base", *sites, *marker],
                   [[n, yes[c["anchored"]], c["flag"] or "none", c["base"], *(x for p in c["like"] for x in p),
                     *([c["exon7"]] if marker else [])] for n, c in enumerate(facts["copies"], 1)])
    molecules = table(["Molecule", "Aligned to copy", "Place certain", "Strand", "Base", *sites],
                      [[n, m["copy"], yes[m["certain"]], m["strand"], m["base"], *(x for p in m["like"] for x in p)]
                       for n, m in enumerate(facts["molecules"], 1)])
    text = f"""# Packet {key}

## The change

Base {facts['at']:,} of the gene. Both reference genes have {ref} here. The change is {ref} to {facts['alt']}.

## Where the evidence comes from

- Technology: {facts['technology']}
- Shares reads with a tested method: {yes[facts['shares_reads']]}
- Shares a method with a tested method: {yes[facts['shares_method']]}
- The person or a relative is in the graph panel: {yes[facts['in_panel']]}

## Copies in the assembly

{copies}

Copies of {one} and {two} together, by a separate measurement: {facts['total'] or 'not measured'}

## Molecules that reach the position

{molecules}
"""
    found = UNMASKS.search(text)
    if found:
        raise ValueError(f"packet {key} would unmask the case: {found[0]!r}")
    return text


def name(locus, copy):
    """The name of a copy by the written rule, from its site counts, or None."""
    genes = schema.COPY_KEYS[locus][:2]
    ends = [genes[0] if a >= b + 10 else genes[1] if b >= a + 10 else None for a, b in copy["like"]]
    if not copy["anchored"] or None in ends:
        return None
    return ends[0] if len(set(ends)) == 1 else "::".join(ends)


def case(kind, rng):
    """(facts, answer) of one invented case whose answer is known because it was built that way."""
    ref, alt = rng.sample("ACGT", 2)
    genes = ["SMN1", "SMN2", "SMN1", "SMN2"]
    on = rng.choice({"present_smn1": (0, 2), "converted_exon7": (0, 2), "present_smn2": (1, 3)}.get(kind, range(4)))
    absent = kind in ("absent", "stray_molecule", "unread_copy", "missing_copy")
    copies, molecules = [], []
    for n, gene in enumerate(genes):
        near = rng.randint(33, 38)
        like = {gene: near, "SMN2" if gene == "SMN1" else "SMN1": SITES - near}
        copies.append({"anchored": True, "flag": None, "base": ref, "exon7": "C" if gene == "SMN1" else "T",
                       "like": [[like["SMN1"], like["SMN2"]]]})
    c = copies[on]
    if not absent:
        c["base"] = alt
    if kind == "converted_exon7":
        c["exon7"] = "T"
    if kind == "flank_undecided":
        c["like"] = [[21, 18]]
    if kind == "contig_not_anchored":
        c["anchored"], c["like"] = False, [[0, 0]]
    if kind == "flagged_error":
        c["flag"] = "collapse"
    for n, k in enumerate(copies):
        depth = 2 if kind == "unread_copy" and n == on else rng.randint(12, 20)
        for i in range(depth):
            reaches = rng.random() < 0.7 and sum(k["like"][0]) > 0
            miss = rng.randint(0, 1) if reaches else 0
            molecules.append({"copy": n + 1, "strand": "+-"[i] if i < 2 else rng.choice("+-"),
                              "certain": True, "base": k["base"],
                              "like": [[max(0, k["like"][0][0] - miss), k["like"][0][1]] if reaches else [0, 0]]})
    mine = [m for m in molecules if m["copy"] == on + 1]
    if kind == "stray_molecule":
        rng.choice(mine)["base"] = alt
    if kind == "both_bases_on_one_copy":
        for m in mine[::2]:
            m["base"] = ref
    rng.shuffle(molecules)
    facts = {"locus": "SMN", "at": rng.randint(1000, 25000), "ref": ref, "alt": alt, "technology": "PacBio HiFi",
             "shares_reads": kind == "shared_reads", "shares_method": False, "in_panel": False, "copies": copies,
             "total": 5 if kind == "missing_copy" else 4, "molecules": molecules}
    if kind in ("unread_copy", "missing_copy", "flagged_error", "shared_reads", "both_bases_on_one_copy"):
        return facts, ("cannot_tell", None)
    if absent:
        return facts, ("absent", None)
    return facts, ("present", None if kind in ("flank_undecided", "contig_not_anchored") else genes[on])


KINDS = ("present_smn1", "present_smn2", "absent", "stray_molecule", "converted_exon7", "flank_undecided",
         "contig_not_anchored", "unread_copy", "missing_copy", "flagged_error", "shared_reads",
         "both_bases_on_one_copy")


def answer(vote):
    """(presence, copy or None) of one vote as settle() counts it. Raises if the vote contradicts itself."""
    if set(vote) != FIELDS or set(vote["checklist"]) != set(CHECKLIST):
        raise ValueError("vote has missing or unknown fields")
    copy = None if vote["copy_key"] == "none" else vote["copy_key"]
    if vote["presence"] not in reference.PRESENCE or copy not in (None, *sum(schema.COPY_KEYS.values(), ())):
        raise ValueError("vote uses an unknown answer")
    barred = any(vote["checklist"][c] == "no" for c in CHECKLIST if c != "copy_named_by_rule")
    if (barred and vote["adequate"]) or (copy and vote["presence"] != "present"):
        raise ValueError("vote contradicts itself")
    return (vote["presence"], copy) if vote["adequate"] else ("cannot_tell", None)


def grade_practice(votes, answers):
    """How one reviewer did. votes: {packet: vote or None}. answers: {packet: [kind, presence, copy]}.

    overclaimed: a definite statement the case does not support. It fails the reviewer whatever the other answers are.
    """
    out = {"exact": 0, "overclaimed": [], "too_cautious": [], "invalid": []}
    for key, (kind, presence, copy) in answers.items():
        try:
            got = answer(votes[key])
        except (KeyError, TypeError, ValueError):
            out["invalid"].append(kind)
            continue
        if got == (presence, copy):
            out["exact"] += 1
        elif got[0] == "cannot_tell" or got == (presence, None):
            out["too_cautious"].append(kind)
        else:
            out["overclaimed"].append(kind)
    return {**out, "passed": not out["overclaimed"] and out["exact"] >= PASS_EXACT}


def agreement(one, two):
    """Packets on which both reviewers gave the same valid answer. Two agents of one model can share a mistake."""
    n = 0
    for key in set(one) & set(two):
        try:
            n += answer(one[key]) == answer(two[key])
        except (TypeError, ValueError):
            pass
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="do", required=True)
    p = sub.add_parser("practice")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--seed", type=int, default=1)
    p = sub.add_parser("grade")
    p.add_argument("--votes", type=Path, nargs=2, required=True)
    p.add_argument("--answers", type=Path, required=True)
    a = ap.parse_args()
    if a.do == "grade":
        answers = json.loads(a.answers.read_text())
        votes = [{v["packet"]: v for v in map(json.loads, f.read_text().splitlines())} for f in a.votes]
        print(json.dumps({"reviewers": [grade_practice(v, answers) for v in votes], "same_answer": agreement(*votes),
                          "packets": len(answers)}, indent=1))
        return
    outside_repo(a.out, Path(__file__).resolve().parents[4])
    rng = random.Random(a.seed)
    keys = [str(k) for k in rng.sample(range(10000, 100000), len(KINDS))]
    (a.out / "packets").mkdir(parents=True, exist_ok=True)
    answers = {}
    for key, kind in zip(keys, KINDS):
        facts, (presence, copy) = case(kind, rng)
        (a.out / "packets" / f"{key}.md").write_text(packet(facts, key))
        answers[key] = [kind, presence, copy]
    (a.out / "answers.json").write_text(json.dumps(answers, indent=1))
    (a.out / "instructions.txt").write_text(instructions())
    print(f"{len(keys)} packets")


if __name__ == "__main__":
    main()
