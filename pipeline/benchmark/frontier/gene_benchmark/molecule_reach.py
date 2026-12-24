#!/usr/bin/env python3
"""How long must one molecule be to say which of two genes a variant lies on, and what does a panel add? (B07). No reads.

    molecule_reach.py IN.fa GENES.tsv OUT.json --exports EXPORTS.json [--keep A_KEEP.json] [--kb 10 20 30 40 60 100]
                      [--mix N50:SPREAD:DEPTH ...] [--errors 0.01 0.05] [--depth 15] [--molecules 3] [--sets 10]

IN.fa is the graph's input; its assembled gene copies stand for people. Every copy is written as differences from the first
gene of GENES.tsv with the 10 kb after its 3' end, and named by the reference's rule from all of that stretch. Invented
molecules lie at random on each copy, --depth deep per copy, --sets times per person: --kb of one length, --mix lognormal
with that N50 in kb and that standard deviation of the logarithm. At each place where copies differ, a molecule shows the
copy's own allele, and with the error rate something else: another known allele in one case of three, else nothing known.
Other errors do not matter here. Errors in real long reads cluster in repeats; that is not modelled.

flank     the molecule names its gene from the part of the 10 kb that it covers, with the margin of the reference's rule.
          The name is right when it is that of the whole flank, so this does not test the rule itself
panel     a molecule that the flank does not name gets the gene of the panel copy it fits best over all it covers, when the
          best copy of the other gene has at least `margin` more differences. The copies of the same person are left out. A
          panel copy is used where it is known at 90% of the places or more. One panel per arm, with the arm's own names,
          and one of the assemblies themselves: the best panel that any graph or aligner could give
linked    an upper limit for phasing or assembly: molecules without errors, at every place. From the variant on, the person's
          copies are followed along the differences between them. The variant is placed when no gap as long as a molecule
          lets the path change to a copy of the other gene before the flank has named it

A variant is a difference under 50 bases of a copy from GRCh38's sequence of its own gene, inside the gene. It counts as
"right" when at least --molecules molecules over it have the right name, and as "wrong" when as many have the wrong one.
"in the panel" also asks that a panel copy of another person has it. Shares are means over people. OUT.json names nobody.
"""
import argparse
import collections
import heapq
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from gene_benchmark import arms, copy_evidence as ce, export_causes, schema, variant_count  # noqa: E402
from pathwalk_call import revcomp  # noqa: E402

MARGINS, KNOWN = (1, 3, 5), 0.9
UNKNOWN, NOTHING = -1, -2   # codes beside the numbers of the alleles at a place
PAIRS = (("B", "A"), ("B", "A-keep"), ("B", "C"), ("A", None), ("B", None), ("C", None), ("assemblies", None))
Copy = collections.namedtuple("Copy", "person gene alleles gaps")   # alleles {place: (GRCh38 bases, bases)}, gaps: unread places


def profile(frame, seq):
    diffs, unread = variant_count.differences(frame, seq)
    return {p: (a, b) for p, a, b in diffs}, [(a, max(b, a + 1)) for a, b, _ in unread]


class Sites:
    """Every place where a copy differs from the frame. rows: one line per copy, the number of its allele at each place."""

    def __init__(self, copies):
        self.at = np.array(sorted({p for c in copies for p in c.alleles}))
        self.names = [{("", ""): 0} for _ in self.at]   # {allele: number}; 0 is the frame's own
        self.rows = np.zeros((len(copies), len(self.at)), dtype=np.int16)
        for r, c in zip(self.rows, copies):
            for i in np.searchsorted(self.at, sorted(c.alleles)):
                r[i] = self.names[i].setdefault(c.alleles[self.at[i]], len(self.names[i]))
            for a, b in c.gaps:
                r[slice(*np.searchsorted(self.at, (a, b)))] = UNKNOWN
        self.number = {id(c): i for i, c in enumerate(copies)}
        self.many = np.array([len(x) for x in self.names])

    def row(self, c):
        return self.rows[self.number[id(c)]]


def read(row, many, error, rng):
    """What a molecule shows where the copy has the alleles `row`. many: how many alleles are known at each place."""
    miss = rng.random(len(row)) < error
    other = np.where((rng.random(len(row)) < 1 / 3) & (many > 1), (row + 1 + rng.integers(0, np.maximum(many - 1, 1))) % many, NOTHING)
    return np.where(row == UNKNOWN, NOTHING, np.where(miss, other, row))


def molecules(length, spread, depth, size, rng):
    """[(start, end)] of one copy's molecules that touch the gene. length: fixed when spread is 0, otherwise the N50 of
    lognormal lengths whose logarithm has that standard deviation."""
    mu, top = math.log(length) - spread ** 2, length * math.exp(3 * spread)
    n = rng.poisson(depth / math.exp(mu + spread ** 2 / 2) * (size + top))
    long = np.minimum(np.exp(rng.normal(mu, spread, n)), top) if spread else np.full(n, float(length))
    start = rng.uniform(-top, size, n)
    return [(int(a), int(a + b)) for a, b in zip(start, long) if a + b > 0]


def by_panels(shown, panel, groups):
    """{panel: [(least differences to a copy of the first gene, to one of the second) or None]}. panel: the panel copies'
    alleles where the molecule lies. groups: {title: (lines of the first gene, lines of the second)}"""
    known = panel != UNKNOWN
    differ, use = ((panel != shown) & known).sum(1), known.sum(1) >= KNOWN * len(shown)
    out = {}
    for title, two in groups.items():
        best = [differ[g][use[g]] for g in two]
        out[title] = tuple(int(x.min()) for x in best) if len(shown) and all(map(len, best)) else None
    return out


def linked(sites, copies, c, p, length, named_at):
    """Whether the path of copy c from place p reaches the flank without a possible change to a copy of the other gene."""
    todo, done, tie = [(p, 0, c)], set(), 1
    while todo:
        at, _, x = heapq.heappop(todo)
        if id(x) in done or at >= named_at[id(x)]:
            continue
        done.add(id(x))
        for y in copies:
            if y is x:
                continue
            last = at
            u, v = sites.row(x), sites.row(y)
            differ = sites.at[(sites.at > at) & (u != v) & (u != UNKNOWN) & (v != UNKNOWN)]
            for q in [*differ, math.inf]:
                if last >= named_at[id(x)]:
                    break
                if q - last >= length:   # no molecule holds both places, so from `last` on it may be y
                    if y.gene != c.gene:
                        return False
                    heapq.heappush(todo, (last, tie, y)); tie += 1
                    break
                last = q
    return True


def panel_copies(R, genes, export, covered, frame, flank):
    out = []
    for h, x in sorted(export.items()):
        spans = None if covered is None else covered.get(h, [])
        for g in genes:
            if ce.known_calls(g.start, g.end, x, spans)[1] == [[g.start, g.end]]:
                continue
            name = ce.name_copy(R, genes, x, spans, g, flank)
            seq, unknown = ce.spell(R, g.start, g.end + flank, *ce.known_calls(g.start, g.end + flank, x, spans))
            if name:
                alleles, gaps = profile(frame, "".join("N" if any(a <= i < b for a, b in unknown) else s for i, s in enumerate(seq))
                                        if unknown else seq)
                out.append(Copy(h[0], name, {p: v for p, v in alleles.items() if "N" not in v[1]},
                                gaps + [(p, p + max(1, len(v[0]))) for p, v in alleles.items() if "N" in v[1]]))
    return out


def assembled(R, H, genes, frame, flank):
    """([Copy], copies found, copies left out because they do not reach the end of the flank or have no name)"""
    name, seqs, out, found = export_causes.Namer(R, genes), [R[g.start:g.end] for g in genes], [], 0
    for (person, _), contigs in sorted(H.items()):
        for q in contigs.values():
            for s, e, strand in export_causes.gene_copies(q, seqs):
                found += 1
                tail = name.tail(q, (s, e, strand))[:flank]
                gene = ce.name_by_flank(R, genes, tail, flank) if len(tail) == flank else None
                around = q[max(0, s - 2000):e + flank + 2000] if strand == 1 else revcomp(q[max(0, s - flank - 2000):e + 2000])
                fit = variant_count.compare(frame, around)
                if gene and fit:
                    out.append(Copy(person, gene, {p: (a, b) for p, a, b in fit[0]}, [(a, max(b, a + 1)) for a, b, _ in fit[1]]))
    return out, found


def simulate(sites, people, variants, panels, votes, names, size, end, length, spread, error, depth, need, sets, rng):
    """One kind of read set, `sets` times for every person. Returns the block of OUT.json."""
    places = np.array(sorted(votes))
    vote = np.array([votes[i] for i in places])
    ways = ["flank", *((t, m) for t in panels for m in MARGINS)]
    title = lambda w: w if w == "flank" else f"panel of {w[0]}, margin {w[1]}"  # noqa: E731
    short = {w: collections.Counter() for w in ways[1:]}
    part = collections.defaultdict(collections.Counter)      # by telling places covered
    placed = {p: {w: [] for w in ways} for p in {c.person for c in people}}   # per person: arrays (set, change) of right, wrong
    for c in people:
        row, sign = sites.row(c), 1 if c.gene == names[0] else -1
        spots = np.array(variants[id(c)], dtype=int)
        groups = {t: tuple(np.array([sites.number[id(x)] for x in p if x.person != c.person and x.gene == n], dtype=int) for n in names)
                  for t, p in panels.items()}
        right, wrong = ({w: np.zeros((sets, len(spots)), dtype=int) for w in ways} for _ in range(2))
        for k in range(sets):
            for a, b in molecules(length, spread, depth, size, rng):
                lo, hi = np.searchsorted(sites.at, (max(0, a), min(end, b)))
                shown = read(row[lo:hi], sites.many[lo:hi], error, rng)
                mine = (places >= lo) & (places < hi)
                x = shown[places[mine] - lo]
                n = sign * int((x == vote[mine, 0]).sum() - (x == vote[mine, 1]).sum())   # above zero: for the right gene
                if mine.any():
                    t = part[int(mine.sum())]
                    t["molecules"] += 1
                    for m in (*MARGINS, variant_count.MARGIN):
                        t[f"right, margin {m}"] += n >= m; t[f"wrong, margin {m}"] += -n >= m
                over = (spots >= a) & (spots < b)
                said = {"flank": (n >= variant_count.MARGIN) - (-n >= variant_count.MARGIN)}
                if not said["flank"]:
                    best = by_panels(shown, sites.rows[:, lo:hi], groups)
                for t, m in ways[1:]:
                    if said["flank"]:
                        said[t, m] = said["flank"]
                        continue
                    d = 0 if best[t] is None else sign * (best[t][1] - best[t][0])
                    said[t, m] = int(d >= m) - int(-d >= m)
                    short[t, m]["right" if d >= m else "wrong" if -d >= m else "none"] += 1
                for w, g in said.items():
                    if g:
                        (right if g > 0 else wrong)[w][k] += over
        for w in ways:
            placed[c.person][w].append((right[w] >= need, wrong[w] >= need))
    who = sorted(p for p, w in placed.items() if sum(x[0].shape[1] for x in w["flank"]))
    has = {}   # does the panel, without this person's copies, hold the change?
    for t, p in panels.items():
        for person in who:
            other = sites.rows[[sites.number[id(x)] for x in p if x.person != person]]
            has[t, person] = np.concatenate([(other[:, np.searchsorted(sites.at, variants[id(c)])] ==
                                              sites.row(c)[np.searchsorted(sites.at, variants[id(c)])]).any(0) if variants[id(c)] else np.zeros(0, bool)
                                             for c in people if c.person == person])
    got = {(p, w): [np.concatenate([x[i] for x in placed[p][w]], axis=1) for i in (0, 1)] for p in who for w in ways}
    mean = lambda f: round(float(np.mean([f(p) for p in who])), 4)  # noqa: E731
    out = {"ways": {}, "pairs": {}}
    for w in ways:
        number = [float(got[p, w][0].sum(1).mean()) for p in who]
        out["ways"][title(w)] = {"right": mean(lambda p: got[p, w][0].mean()), "wrong": mean(lambda p: got[p, w][1].mean()),
                                 "right_changes_per_person_quartiles": [round(float(x), 1) for x in np.percentile(number, (25, 50, 75))]}
        if w != "flank":
            out["ways"][title(w)]["right_and_in_the_panel"] = mean(lambda p: (got[p, w][0] & has[w[0], p]).mean())
    for x, y in PAIRS:
        if x not in panels or y and y not in panels:
            continue
        for m in MARGINS:
            u, v = (x, m), (y, m) if y else "flank"
            f = lambda p, a, b: (got[p, a][0] & ~got[p, b][0]).mean()  # noqa: E731
            r = out["pairs"][f"{x} against {y or 'no panel'}, margin {m}"] = {
                "only_first": mean(lambda p: f(p, u, v)), "only_second": mean(lambda p: f(p, v, u))}
            if y:   # an arm that reports only the changes its panel has
                f = lambda p, a, b: (got[p, a][0] & has[a[0], p] & ~(got[p, b][0] & has[b[0], p])).mean()  # noqa: E731
                r.update(only_first_in_the_panel=mean(lambda p: f(p, u, v)), only_second_in_the_panel=mean(lambda p: f(p, v, u)))
    out["molecules_the_flank_does_not_name"] = {title(w): {k: round(m / sum(n.values()), 4) for k, m in sorted(n.items())} for w, n in short.items()}
    out["names_by_telling_places_covered"] = {str(n): dict(part[n]) for n in sorted(part)}
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for x in ("source", "genes", "out", "--keep"):
        ap.add_argument(x)
    ap.add_argument("--exports", required=True)
    ap.add_argument("--kb", type=float, nargs="*", default=[10, 20, 30, 40, 60, 100])
    ap.add_argument("--mix", nargs="*", default=["15:0.2:15", "30:0.7:15", "60:0.7:15", "100:0.7:15"])
    ap.add_argument("--errors", type=float, nargs="+", default=[0.01, 0.05])
    ap.add_argument("--depth", type=float, default=15); ap.add_argument("--molecules", type=int, default=3); ap.add_argument("--sets", type=int, default=10)
    a = ap.parse_args(argv)
    chrom, start, R, H = arms.split_source(arms.read_fasta(a.source))
    genes = arms.read_genes(a.genes, chrom, start, len(R))
    flank = ce.NAMED_BY_FLANK.get(ce.locus_of(genes), 0)
    if len(genes) != 2 or not flank or {g.strand for g in genes} != {"+"}:
        raise SystemExit("FATAL: two genes on the + strand that are named by what follows them are needed")
    names, size = [g.name for g in genes], genes[0].end - genes[0].start
    frame = R[genes[0].start:genes[0].end + flank]
    people, found = assembled(R, H, genes, frame, flank)
    panels = {"assemblies": people}
    for path, title in ((a.exports, "{}"), (a.keep, "{}-keep")):
        if path:
            bad, _, ex, cov = arms.matched(a.source, path)
            if bad:
                raise SystemExit(f"FATAL: the arms are not matched: {bad}")
            panels.update({title.format(arm): panel_copies(R, genes, ex[arm], cov[arm], frame, flank) for arm in ex})
    grch38 = [Copy(None, g.name, *profile(frame, R[g.start:g.end + flank])) for g in genes]
    sites = Sites([*grch38, *people, *(c for t, p in panels.items() if t != "assemblies" for c in p)])
    own = {g.gene: sites.row(g) for g in grch38}
    x, y = (own[n] for n in names)
    votes = {int(i): (x[i], y[i]) for i in np.flatnonzero((sites.at >= size) & (x != y) & (x != UNKNOWN) & (y != UNKNOWN))}
    named_at, variants = {}, {}
    for c in people:
        row, n = sites.row(c), 0
        for i in sorted(votes):   # where the flank, read from the gene on, has named the copy
            n += int(row[i] == votes[i][0]) - int(row[i] == votes[i][1])
            if abs(n) >= variant_count.MARGIN:
                break
        named_at[id(c)] = int(sites.at[i])
        mine, normal = c.alleles, next(g for g in grch38 if g.gene == c.gene).alleles
        variants[id(c)] = [int(p) for p in sites.at[(sites.at < size) & (row != own[c.gene]) & (row != UNKNOWN) & (own[c.gene] != UNKNOWN)]
                           if max(len(s) for v in (mine.get(p), normal.get(p)) if v for s in v) < 50]
    of = collections.defaultdict(list)
    for c in people:
        of[c.person].append(c)
    res = {"schema_version": schema.SCHEMA_VERSION, "reads_used": False, "assembled_copies": found, "people": len(of),
           "copies_used": dict(collections.Counter(c.gene for c in people)), "places_that_tell_the_genes_apart": len(votes),
           "variants": {n: sum(len(variants[id(c)]) for c in people if c.gene == n) for n in names},
           "variants_per_person": sorted(sum(len(variants[id(c)]) for c in v) for v in of.values()),
           "bases_after_the_gene_until_it_is_named": sorted(named_at[id(c)] - size for c in people),
           "panel_copies": {t: dict(collections.Counter(c.gene for c in p)) for t, p in panels.items()},
           "molecules_needed": a.molecules, "sets_per_person": a.sets, "linked": {}, "read_sets": {}}
    kinds = [(f"{kb:g} kb", kb, 0, a.depth) for kb in a.kb]
    for x in a.mix:
        n50, spread, depth = map(float, x.split(":"))
        kinds.append((f"N50 {n50:g} kb, spread {spread:g}, depth {depth:g}", n50, spread, depth))
    for title, kb, spread, depth in kinds:
        length = int(kb * 1000)
        if not spread:
            link = [np.mean(v) for x in of.values() for v in [[linked(sites, x, c, p, length, named_at) for c in x for p in variants[id(c)]]] if v]
            res["linked"][title] = round(float(np.mean(link)), 4)
        for error in a.errors:
            res["read_sets"][f"{title}, errors {error:g}"] = simulate(
                sites, people, variants, panels, votes, names, size, len(frame), length, spread, error, depth, a.molecules, a.sets, np.random.default_rng(1))
    with open(a.out, "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
