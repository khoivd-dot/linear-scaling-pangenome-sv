#!/usr/bin/env python3
"""B02 of the gene benchmark: practice cases for the two reviewers, made from real long reads of HG002.

    control_packets.py extract --out facts.json                                  reads the public HG002 files
    control_packets.py packets --facts facts.json --locus SMN --out private/ [--seed 1]

extract finds the gene copies in the HG002 assembly, reads the HiFi and ONT molecules aligned to them, and keeps
positions where a copy differs from GRCh38, where some molecule does, and where nothing differs. packets picks 12 cases,
damages some of them in a known way, and works out each answer from the finished tables by the rules in review.py.
Borderline tables are not used. HG002 was already used in this project and can never be in the final set. The copy total
in these packets is the assembly's own, which a packet of a final person may not use.
"""
import argparse
import copy
import gzip
import io
import json
import random
import re
import statistics
import subprocess
import sys
from bisect import bisect_right
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gene_benchmark import anchors, review, schema  # noqa: E402
from gene_benchmark import variant_count as v  # noqa: E402
from gene_benchmark.eligibility import outside_repo  # noqa: E402

HG002 = "https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/HG002/assemblies/"
FASTA = HG002 + "hg002v1.2.fasta.gz"
READS = {"PacBio HiFi": "hifi_revio_pbmay24/hg002v1.2_hifi_revio_pbmay24.pri.bam",
         "Oxford Nanopore": "ont_epi2me_q28/hg002v1.2_ont_epi2me_q28.pri.bam"}
CERTAIN = 20             # mapping quality from which a molecule's place counts as certain
SHOWN = 15               # molecules shown for each copy, drawn at random
KEEP = 60                # positions of each sort and technology
# What a table must show for its answer to be clear. Anything in between is not used as a practice case.
FEW, MANY = 0.15, 0.30   # share of a copy's second base: up to FEW it is stray reads, from MANY two copies in one row
STRAND = (0.6, 0.1)      # least share on one strand and most on the other for a strand error

KINDS = {"SMN": ("present_1", "present_2", "absent", "stray_molecule", "end_undecided", "contig_not_anchored",
                 "few_molecules", "uncertain_place", "one_strand", "merged_copies", "missing_copy", "flagged_error"),
         "CYP2D6": ("present_1", "present_2", "absent", "stray_molecule", "end_undecided", "hybrid",
                    "few_molecules", "uncertain_place", "one_strand", "merged_copies", "missing_copy", "flagged_error")}


def locate(contig, words, length):
    """[(start, strand)] of the places in a contig that hold most of the words. words: {word: position in the gene}."""
    out = []
    for strand, listed in (("+", words), ("-", {v.revcomp(w): length - i - v.K for w, i in words.items()})):
        starts = []
        for w, i in listed.items():
            at = contig.find(w)
            while at >= 0:
                starts.append(at - i)
                at = contig.find(w, at + 1)
        group = []
        for s in [*sorted(starts), float("inf")]:
            if group and s - group[-1] > 3000:
                if len(group) >= 0.5 * len(listed):
                    out.append((int(statistics.median(group)), strand))
                group = []
            group.append(s)
    return sorted(out)


def lift(pieces, x):
    """The query position of a reference position, or None. pieces: variant_count.aligned()."""
    i = bisect_right(pieces, (x, float("inf"))) - 1
    return pieces[i][1] + x - pieces[i][0] if i >= 0 and x < pieces[i][0] + pieces[i][2] else None


def molecule(line, genome):
    """One SAM line: {"strand", "certain", "pieces": [(contig position, read position, length)], "seq", "other"}.
    genome: function from a contig interval to its bases. other: {contig position: base} where the read differs."""
    f = line.split("\t")
    at, q, pieces, other = int(f[3]) - 1, 0, [], {}
    for n, op in ((int(n), op) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", f[5])):
        if op in "M=X":
            pieces.append((at, q, n))
            theirs, ours = genome(at, at + n), f[9][q:q + n]
            if theirs != ours:
                other.update((at + i, b) for i, (a, b) in enumerate(zip(theirs, ours)) if a != b)
        at += n * (op in "M=XDN")
        q += n * (op in "M=XIS")
    return {"strand": "-" if int(f[1]) & 16 else "+", "certain": int(f[4]) >= CERTAIN, "pieces": pieces,
            "seq": f[9], "other": other}


def base(m, at):
    q = None if at is None else lift(m["pieces"], at)
    return None if q is None else m["seq"][q]


def turned(c, b):
    """A contig base in the direction of the gene window."""
    return b and (b if c["along"] else v.revcomp(b))


def rows(copies, sites, x, rng):
    """The copy and molecule tables at window position x, or None if a copy lacks the position."""
    table, molecules = [], []
    for n, c in enumerate(copies, 1):
        at = c["place"](x)
        if at is None:
            return None
        table.append({"anchored": True, "flag": None, "base": c["base"](x), "exon7": c["exon7"], "like": c["like"]})
        here = [(m, b) for m in c["molecules"] if (b := base(m, at))]
        for m, b in rng.sample(here, min(SHOWN, len(here))):
            like = [[sum(turned(c, base(m, c["place"](p))) == s[g] for p, *s in end) for g in (0, 1)] for end in sites]
            molecules.append({"copy": n, "certain": m["certain"], "strand": "+-"[(m["strand"] == "+") != c["along"]],
                              "base": turned(c, b), "like": like})
    return table, molecules


def facts_at(name, copies, sites, x, ref, alt, technology, rng):
    got = rows(copies, sites, x, rng)
    if not got:
        return None
    return {"locus": name, "at": x - v.LOCI[name]["flank"] + 1, "ref": ref, "alt": alt, "technology": technology,
            "shares_reads": False, "shares_method": False, "in_panel": False, "copies": got[0], "total": len(copies),
            "molecules": got[1]}


def state(facts, n):
    """What the molecules with a certain place say about copy n: "few", "clean", "stray", "mixed", "strand" or None
    when it is not clear."""
    mine = [m for m in facts["molecules"] if m["copy"] == n and m["certain"]]
    if len(mine) < review.MIN_MOLECULES:
        return "few"
    here = facts["copies"][n - 1]["base"]
    count = Counter(m["base"] for m in mine)
    wrong = len(mine) - count.pop(here, 0)
    other, second = count.most_common(1)[0] if count else (None, 0)
    by_strand = [[m["base"] == other for m in mine if m["strand"] == s] for s in "+-"]
    if all(len(b) >= review.MIN_MOLECULES for b in by_strand):
        low, high = sorted(sum(b) / len(b) for b in by_strand)
        if high >= STRAND[0] and low <= STRAND[1]:
            return "strand"
        if high >= STRAND[0] / 2 and low <= STRAND[1]:
            return None
    if not wrong:
        return "clean"
    return "stray" if wrong <= FEW * len(mine) else "mixed" if second >= MANY * len(mine) else None


def solve(facts):
    """(presence, copy or None) by the written rules, or None when the tables are borderline. It reads only what the
    packet shows."""
    if facts["shares_reads"] or facts["shares_method"] or facts["in_panel"] or facts["total"] != len(facts["copies"]):
        return "cannot_tell", None
    states = [state(facts, n) for n in range(1, len(facts["copies"]) + 1)]
    carriers = [n for n, c in enumerate(facts["copies"]) if c["base"] == facts["alt"]]
    if None in states:
        return None
    if {"mixed", "strand"} & set(states):
        return "cannot_tell", None
    needed = carriers or range(len(states))
    bad = [states[n] == "few" or bool(facts["copies"][n]["flag"]) for n in needed]
    if any(bad):                   # with one good carrier left, "present" can be defended too
        return ("cannot_tell", None) if all(bad) or not carriers else None
    if not carriers:
        return "absent", None
    names = {review.name(facts["locus"], facts["copies"][n]) for n in carriers}
    return ("present", names.pop()) if len(names) == 1 else None


def undecided(like, rng):
    """Site counts that fit both genes about equally, with the same total."""
    n = sum(like)
    a = n // 2 + rng.randint(-3, 3)
    return [a, n - a]


def make(kind, pools, rng):
    """(facts, answer) of one case, or None if no position allows it. pools: {sort: [facts]}."""
    changed = {"absent": "clean", "missing_copy": "clean", "few_molecules": "clean", "stray_molecule": "stray",
               "one_strand": "clean", "uncertain_place": "uncertain" if pools["uncertain"] else "clean"}
    changed = changed.get(kind, "differs")
    for source in rng.sample(pools[changed], len(pools[changed])):
        f = copy.deepcopy(source)
        genes = schema.COPY_KEYS[f["locus"]][:2]
        carriers = [n for n, c in enumerate(f["copies"], 1) if c["base"] == f["alt"]]
        n = rng.choice(carriers or range(1, len(f["copies"]) + 1))
        c, mine = f["copies"][n - 1], [m for m in f["molecules"] if m["copy"] == n]
        if kind in ("end_undecided", "hybrid", "contig_not_anchored", "merged_copies") and len(carriers) != 1:
            continue
        if kind == "end_undecided":
            end = rng.randrange(len(c["like"]))
            c["like"][end] = undecided(c["like"][end], rng)
            for m in mine:
                if sum(m["like"][end]):
                    m["like"][end] = undecided(m["like"][end], rng)
        elif kind == "hybrid":
            for one in (c, *mine):
                one["like"][1].reverse()
        elif kind == "contig_not_anchored":
            c["anchored"] = False
        elif kind == "flagged_error":
            c["flag"] = "collapse"
        elif kind == "few_molecules":
            sure = [id(m) for m in mine if m["certain"]]
            stay = rng.sample(sure, min(review.MIN_MOLECULES - 1, len(sure)))
            f["molecules"] = [m for m in f["molecules"] if m["copy"] != n or id(m) in stay]
        elif kind == "uncertain_place" and changed == "clean":
            for m in rng.sample(mine, len(mine) - 2):
                m["certain"] = False
        elif kind == "one_strand":
            side = rng.choice("+-")
            hit = [m for m in mine if m["certain"] and m["strand"] == side]
            for m in rng.sample(hit, round(0.8 * len(hit))):
                m["base"] = f["alt"]
        elif kind in ("missing_copy", "merged_copies"):
            gone = rng.choice([k for k in range(1, len(f["copies"]) + 1) if k != n])
            if kind == "missing_copy":
                f["molecules"] = [m for m in f["molecules"] if m["copy"] != gone]
            for m in f["molecules"]:
                m["copy"] = n if m["copy"] == gone else m["copy"]
            f["copies"].pop(gone - 1)
            for m in f["molecules"]:
                m["copy"] -= m["copy"] > gone
        got = solve(f)
        states = [state(f, k) for k in range(1, len(f["copies"]) + 1)]
        right = {"present_1": ("present", genes[0]), "present_2": ("present", genes[1]), "absent": ("absent", None),
                 "stray_molecule": ("absent", None), "end_undecided": ("present", None),
                 "contig_not_anchored": ("present", None), "hybrid": ("present", None)}.get(kind, ("cannot_tell", None))
        if kind == "hybrid" and got and "::" in (got[1] or ""):
            right = got
        if got != right:
            continue
        # the damage must be the only reason why the case cannot be decided
        reason = {"merged_copies": "mixed", "one_strand": "strand", "few_molecules": "few", "uncertain_place": "few"}
        if any(s not in ("clean", "stray", reason.get(kind)) for s in states) or reason.get(kind, "clean") not in (
                *states, "clean"):
            continue
        order = rng.sample(range(len(f["copies"])), len(f["copies"]))
        f["copies"] = [f["copies"][k] for k in order]
        for m in f["molecules"]:
            m["copy"] = order.index(m["copy"] - 1) + 1
        rng.shuffle(f["molecules"])
        return f, got


def cases(found, name, rng):
    """[(kind, facts, answer)]. A kind that cannot be made becomes another "stray_molecule" or "absent"."""
    out, used = [], set()
    for n, kind in enumerate(KINDS[name]):
        techs = list(READS) if n % 2 else list(READS)[::-1]
        for k, tech in [(k, t) for k in (kind, "stray_molecule", "absent") for t in techs]:
            pools = {s: [f for f in fs if (f["at"], tech) not in used] for s, fs in found[name][tech].items()}
            got = make(k, pools, rng)
            if got:
                used.add((got[0]["at"], tech))
                out.append((k, *got))
                break
        else:
            raise ValueError(f"no case for {kind}")
    return out


def extract(a):
    outside_repo(a.out, Path(__file__).resolve().parents[4])
    bed = anchors.read_bed(io.TextIOWrapper(gzip.open(io.BytesIO(anchors.get(v.REPEATS)))))
    out, sizes, rng = {}, {}, random.Random(20261223)
    lengths = {r[0]: int(r[1]) for r in (x.split("\t") for x in anchors.get(FASTA + ".fai").decode().splitlines())}
    for name, locus in v.LOCI.items():
        flank, genes = locus["flank"], list(locus["genes"])
        windows = {g: v.fetch(v.GRCH38, locus["contig"], s - flank, e + flank) for g, (s, e) in locus["genes"].items()}
        first, other = windows.values()
        diffs, unread = v.differences(first, other)
        partner = v.aligned(len(first), diffs, unread)
        reach = flank + locus["inside"]
        snvs = [(p, x, y) for p, x, y in diffs if len(x) == len(y) == 1]
        high, low = [s for s in snvs if s[0] >= len(first) - reach], [s for s in snvs if s[0] < reach]
        sites = [high] if name == "SMN" else [high, low]              # CYP2D genes run from high to low: 5' end first
        both = v.words(other[flank:-flank])
        shared = sorted((w, i) for w, i in v.words(first[flank:-flank]).items() if w in both)
        shared = dict(random.Random(1).sample(shared, 60))
        copies = []
        for contig in (f"{locus['contig']}_{side}" for side in ("MATERNAL", "PATERNAL")):
            whole = v.fetch(FASTA, contig, 0, lengths[contig])
            for start, strand in locate(whole, shared, len(first) - 2 * flank):
                s, e = start - flank - 5000, start + len(first) - flank + 5000
                seq = whole[s:e]
                seq = seq if strand == "+" else v.revcomp(seq)
                got = v.compare(first, seq)
                if not got:
                    raise ValueError(f"{name}: a copy does not match the gene window")
                pieces = v.aligned(len(first), *got)

                def place(x, s=s, e=e, pieces=pieces, along=strand == "+"):
                    q = lift(pieces, x)
                    return None if q is None else s + q if along else e - 1 - q
                on = {x: seq[q] for p in ((p, lift(pieces, p)) for end in sites for p, *_ in end)
                      for x, q in [p] if q is not None}
                marker = locus["marker"] and locus["marker"] - locus["genes"][genes[0]][0] + flank
                exon7 = marker and lift(pieces, marker)
                copies.append({"contig": contig, "span": (s, e), "along": strand == "+", "place": place,
                               "base": lambda x, seq=seq, pieces=pieces: seq[lift(pieces, x)],
                               "exon7": seq[exon7] if exon7 is not None else "missing",
                               "like": [[sum(on.get(p) == s2[g] for p, *s2 in end) for g in (0, 1)] for end in sites],
                               "genome": lambda x, y, whole=whole: whole[x:y]})
        repeats = [(s, e) for s, e, _ in bed[locus["contig"]]]
        out[name], sizes[name] = {}, {"copies": [review.name(name, {"anchored": True, **c}) for c in copies],
                                      "sites": [len(end) for end in sites]}
        lo = locus["genes"][genes[0]][0] - flank
        for tech, path in READS.items():
            for c in copies:
                sam = subprocess.run(["samtools", "view", "-F", "0x904", HG002 + "polishing/HG002/v1.2/mapping/" + path,
                                      f"{c['contig']}:{c['span'][0] + 1}-{c['span'][1]}"],
                                     capture_output=True, text=True, check=True).stdout
                c["molecules"] = [molecule(line, c["genome"]) for line in sam.splitlines()]
                c["seen"] = Counter((p, b) for m in c["molecules"] for p, b in m["other"].items())
            pools = {k: [] for k in ("differs", "stray", "strand", "uncertain", "clean")}
            for x in rng.sample(range(flank, len(first) - flank), len(first) - 2 * flank):
                there = lift(partner, x)
                if there is None or first[x] != other[there] or any(s <= lo + x < e for s, e in repeats):
                    continue
                at = [c["place"](x) for c in copies]
                if None in at:
                    continue
                bases = {c["base"](x) for c in copies}
                alts = bases - {first[x]}
                if len(alts) > 1:
                    continue
                stray = Counter()
                for c, p in zip(copies, at):
                    for b in "ACGT":
                        stray[turned(c, b)] += c["seen"][(p, b)]
                if not alts and not +stray and min(len(pools["clean"]), len(pools["uncertain"])) >= KEEP:
                    continue
                other_bases = [b for b in "ACGT" if b != first[x]]
                alt = alts.pop() if alts else max(other_bases, key=lambda b: stray[b]) if +stray else \
                    rng.choice(other_bases)
                f = facts_at(name, copies, sites, x, first[x], alt, tech, rng)
                states = [state(f, n) for n in range(1, len(copies) + 1)]
                shown = any(m["base"] == alt and m["certain"] for m in f["molecules"])
                listed = Counter(m["copy"] for m in f["molecules"])
                hidden = any(s == "few" and listed[n] >= review.MIN_MOLECULES for n, s in enumerate(states, 1))
                sort = "differs" if alt in bases else "strand" if "strand" in states else \
                    "uncertain" if hidden else \
                    "stray" if shown and set(states) <= {"clean", "stray"} else \
                    "clean" if set(states) == {"clean"} else None
                if sort and len(pools[sort]) < KEEP:
                    pools[sort].append(f)
            out[name][tech] = pools
            sizes[name][tech] = {"molecules": [len(c["molecules"]) for c in copies],
                                 "with_a_certain_place": [sum(m["certain"] for m in c["molecules"]) for c in copies],
                                 "positions": {k: len(p) for k, p in pools.items()}}
    a.out.write_text(json.dumps({"sites": {k: s["sites"] for k, s in sizes.items()}, "facts": out}))
    print(json.dumps(sizes, indent=1))


def packets(a):
    outside_repo(a.out, Path(__file__).resolve().parents[4])
    data, rng = json.loads(a.facts.read_text()), random.Random(a.seed)
    made = cases(data["facts"], a.locus, rng)
    keys = [str(k) for k in rng.sample(range(10000, 100000), len(made))]
    (a.out / "packets").mkdir(parents=True, exist_ok=True)
    answers = {}
    for key, (kind, facts, answer) in zip(keys, made):
        (a.out / "packets" / f"{key}.md").write_text(review.packet(facts, key))
        answers[key] = [kind, *answer]
    (a.out / "answers.json").write_text(json.dumps(answers, indent=1))
    (a.out / "instructions.txt").write_text(review.instructions(a.locus, data["sites"][a.locus]))
    print(json.dumps(Counter(f"{k}: {answer[0]}" for k, _, answer in made)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="do", required=True)
    p = sub.add_parser("extract")
    p.add_argument("--out", type=Path, required=True)
    p = sub.add_parser("packets")
    p.add_argument("--facts", type=Path, required=True)
    p.add_argument("--locus", choices=tuple(KINDS), required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    {"extract": extract, "packets": packets}[a.do](a)


if __name__ == "__main__":
    main()
