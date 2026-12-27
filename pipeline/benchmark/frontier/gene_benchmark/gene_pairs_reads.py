#!/usr/bin/env python3
"""Genes with near-identical copies, from long reads alone: each molecule named by the sequence beside its gene.

    gene_pairs_reads.py prepare --out DIR GENE ...                        (one JSON and one FASTA per gene and copy)
    gene_pairs_reads.py name --locus DIR/GENE.json --out DIR COPY.sam ... (minimap2 on each copy's window)
    gene_pairs_reads.py table --locus DIR/GENE.json --named DIR --out FILE.tsv COPY.vcf ... [unknown.vcf]
    gene_pairs_reads.py compare --loci DIR --twelve ids.txt --assemblies private/ --out private/ledger.jsonl DIR ...

The rules are in docs/frontier/FRONTIER_GENE_PAIRS.md. The molecules come from smn_long_reads.py `keep`, the reference
from gene_pairs.py `count`. Files are named after the copy they belong to. Every copy is written in the direction of
the disease gene, and a position counts from the start of its copied part. All but `prepare` is about people and
belongs outside the repository; `compare` prints totals. With --new-people it adds the verdicts of
gene_pairs_new_people.py. DIR may then hold a file `failed`: a person whose reading failed twice.
"""
import argparse
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gene_benchmark import gene_pairs as g, gene_pairs_new_people as new, match, reference  # noqa: E402
from gene_benchmark import smn_long_reads as smn, variant_count as v  # noqa: E402
from gene_benchmark.eligibility import outside_repo  # noqa: E402

NEAR = g.NEAR
LEAD = 20          # points, about SMN's 10 fewer differences. A molecule often covers only a part of the 10 kb


def prepare(a):
    a.out.mkdir(parents=True, exist_ok=True)
    bed = g.repeats_of(a.genes)
    for x in a.genes:
        ref = g.reference(x)
        genes = {c: v.revcomp(s["left"]) + body + s["right"] for c, (body, s) in ref.items()}
        side = g.grch38(ref)["named_by"]
        (a.out / f"{x}.json").write_text(json.dumps({"side": side, "windows": genes, "repeats": bed[x]}))
        for c, seq in genes.items():
            g.write_fasta(a.out / f"{c}.fa", {c: seq})


def side_score(x, own, size, side):
    """gene_pairs.score() of one molecule beside a copy: matches minus differences of its alignments in register.

    x: the alignment that covers the copy. own: all alignments of that molecule to that window, in one direction.
    size: length of the copied part, which lies at NEAR in the window.
    """
    lo, hi = (NEAR + size, 2 * NEAR + size) if side == "right" else (0, NEAR)

    def off(y):
        """Where the molecule would start in the window, taken at the end of y that lies next to the side."""
        steps = [(t, q) for op, t, q, _ in y.walk() if op == "="]
        t, q = steps[-1] if side == "right" else steps[0]
        return t - q
    total = 0
    for y in own:
        if y is x or abs(off(y) - off(x)) <= g.SHIFT:
            for op, t, _, n in y.walk():
                if op in "=X":
                    total += max(0, min(t + n, hi) - max(t, lo)) * (1 if op == "=" else -1)
                elif op in "ID":
                    total -= lo <= t < hi
    return total


def name_parts(found, sizes, side):
    """[(copy or None, {copy: alignment})]: every part of a molecule that covers a copy, with its name.

    found: {copy: alignments of all molecules to that copy's window}. A molecule can hold several copies, and each
    of them is one part. Alignments to different windows belong to one part if they share half of its bases there.
    """
    by = defaultdict(list)
    for copy, xs in found.items():
        for x in xs:
            by[x.name, x.flag & 16, copy].append(x)
    parts = defaultdict(list)
    for (name, strand, copy), own in by.items():
        for x in own:
            on = x.stretch(NEAR, NEAR + sizes[copy])
            if on and on[1] > on[0]:
                parts[name, strand].append((side_score(x, own, sizes[copy], side), on, copy, x))
    out = []
    for todo in parts.values():
        todo.sort(key=lambda p: (-p[0], p[1], p[2]))
        while todo:
            (s, t), scores, best, rest = todo[0][1], dict.fromkeys(sizes, 0), {}, []
            for p in todo:
                (a, b), copy = p[1], p[2]
                if 2 * (min(b, t) - max(a, s)) < min(b - a, t - s):
                    rest.append(p)
                elif copy not in best:
                    scores[copy], best[copy] = p[0], p[3]
            gene = g.winner(scores, LEAD)
            out.append((gene, best))
            todo = rest
    return out


def name(a):
    """COPY.sam and unknown.sam (on the disease gene's window, where the molecule has a place there)."""
    locus = json.loads(a.locus.read_text())
    genes = locus["windows"]
    first, count, seen = next(iter(genes)), Counter(), Counter()
    found = {p.stem: [x for x in smn.alignments([p]) if smn.fits(x)] for p in a.sam}
    if set(found) != set(genes):
        raise ValueError("one SAM file for each copy, named after it")
    head = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:{}\tLN:{}\n@RG\tID:1\tSM:person\n"
    out = {c: [head.format(c, len(s))] for c, s in genes.items()} | {"unknown": [head.format(first, len(genes[first]))]}
    for gene, best in name_parts(found, {c: len(s) - 2 * NEAR for c, s in genes.items()}, locus["side"]):
        count[gene or ("unknown" if first in best else "unknown_without_a_place")] += 1
        x = best.get(gene or first)
        if x:
            f = list(x.fields)
            seen[f[0]] += 1
            f[0], f[1], f[4] = f"{f[0]}/{seen[f[0]]}", str(int(f[1]) & 16), "60"
            out[gene or "unknown"].append("\t".join([*f[:11], "RG:Z:1"]) + "\n")
    a.out.mkdir(parents=True, exist_ok=True)
    for c, lines in out.items():
        (a.out / f"{c}.sam").write_text("".join(lines))
    print(json.dumps({"parts_named": dict(count), "molecules_with_several_copies": sum(n > 1 for n in seen.values())}))


def table(a):
    genes = json.loads(a.locus.read_text())["windows"]
    rows = []
    for path in a.vcf:
        gene = path.stem
        seq = genes[next(iter(genes)) if gene == "unknown" else gene]
        with open(path) as f:
            rows += smn.gene_rows(gene, seq, -NEAR, NEAR, len(seq) - NEAR, f,
                                  list(smn.alignments([a.named / f"{gene}.sam"])))
    smn.write_table(a.out, rows)


def windows(genes):
    """{copy: match.Window} of the copied parts, each under its own name as contig. genes: {copy: sequence}."""
    first, out = next(iter(genes)), {}
    for c, seq in genes.items():
        size = len(genes[first])
        blocks = [[q, r, n] for r, q, n in v.aligned(size, *v.differences(genes[first], seq))]
        out[c] = match.Window({"copy_key": c, "contig": c, "start": 0, "strand": "+", "sequence": seq,
                               "blocks": blocks})
    return out


def truth(copies, wins, repeats):
    """(reference rows, mask) for match.py, from every copy one person has. copies: gene_pairs.describe() of each."""
    mask = {c: reference.subtract([[0, len(w.seq)]], repeats[c]) for c, w in wins.items()}
    found = defaultdict(set)
    for n, c in enumerate(copies):
        w = wins[c["gene"]]
        closed = [(s - 1, e + 1) for s, e, _ in c["unread"]]
        for at, ref, alt in c["all"]:
            # a difference that touches an end shows where the search ended, not what the person carries
            if max(len(ref), len(alt)) >= v.SMALL or len(ref) != len(alt) and (at == 0 or at + len(ref) == len(w.seq)):
                closed.append((at - 1, at + len(ref) + 1))
        for at, ref, alt in c["all"]:
            if max(len(ref), len(alt)) < v.SMALL:
                here = [(s, e) for s, e in repeats[c["gene"]] if s < at + max(1, len(ref)) and at < e]
                why = "out_of_scope" if here else "unresolved" if any(
                    s < at + max(1, len(ref)) and at < e for s, e in closed) else "resolved"
                found[c["gene"], *match.shifts(w.seq, match.trim(w, change(c["gene"], at, ref, alt)))[0]].add((why, n))
        mask[c["gene"]] = reference.subtract(mask[c["gene"]], closed)
    rows = []
    for n, ((gene, at, ref, alt), carriers) in enumerate(sorted(found.items())):
        kinds = {why for why, _ in carriers}
        kind = next(k for k in ("out_of_scope", "resolved", "unresolved") if k in kinds)
        rows.append({"unit_key": f"{gene}.{n:04d}", "endpoint": "small_variant", "resolution": kind,
                     "value": "present" if kind == "resolved" else None, "variant": change(gene, at, ref, alt),
                     "copy_key": gene, "dose": None, "haplotypes": None, "phase_set": None})
    return rows, [[c, s, e] for c, spans in mask.items() for s, e in spans]


def change(gene, at, ref, alt):
    return {"build": "GRCh38", "contig": gene, "start": at, "end": at + len(ref), "ref": ref, "alt": alt, "strand": "+"}


def whole(rows, x):
    """Every copy one person has at a locus, or None if a haplotype is not complete or a copy has no name."""
    haps = [r["loci"][x] for r in rows if "loci" in r]
    copies = [c for h in haps for c in h["copies"]]
    # a man has one X chromosome
    fine = ("complete", "no_copy_found") if g.LOCI[x][0] == "chrX" else ("complete",)
    return copies if len(haps) == 2 and copies and all(h["why"] in fine for h in haps) and all(
        c["gene"] for c in copies) else None


def on_one(rows, claimed, gene):
    """(right, wrong, checkable) for one gene and person. Right and checkable: changes the gene carries. Wrong: wrong
    claims made on the gene, whichever gene carries the change. rows: match.py's with "gene". claimed: {call: gene}.
    A call without a gene name counts here too, because its molecules are placed on the disease gene."""
    mine = [r["class"] for r in rows if r["gene"] == gene]
    wrong = sum(r["class"] in smn.WRONG_CLAIM and claimed[r["prediction_keys"][0]] in (gene, None) for r in rows)
    return mine.count("correct_copy"), wrong, sum(map(smn.in_reference, mine))


def assemblies(folder, donors):
    """{donor: rows of gene_pairs.py `count`}"""
    out = defaultdict(list)
    for f in sorted(folder.glob("*.json")):
        r = json.loads(f.read_text())
        if r["donor"] in donors:
            out[r["donor"]].append(r)
    return out


def shown(names, copies):
    """Whether the named molecules show the same genes as the reference. A gene is shown by smn.SUPPORT of them."""
    return {g for g, n in names.items() if not g.startswith("unknown") and n >= smn.SUPPORT} == {
        c["gene"] for c in copies}


def carried(rows, wins):
    """The changes that can be checked, as (gene, place, bases), each in its first spelling."""
    return {(r["copy_key"], *match.shifts(wins[r["copy_key"]].seq, match.trim(wins[r["copy_key"]], r["variant"]))[0])
            for r in rows if r["resolution"] == "resolved"}


def found_on(got, rows, gene):
    """The changes that the gene carries and match.py found, with a gene name or without."""
    mine = {r["unit_key"] for r in rows if r["copy_key"] == gene}
    return {k for r in got if r["class"] in ("correct_copy", "unassigned") for k in r["truth_keys"]} & mine


def compare(a):
    """For each gene the numbers of smn_long_reads.gate(), over the people whose copies are all known, and those of the
    disease gene alone. DIR: what the reading left for one person, with person.txt and LOCUS/calls.tsv. One row per
    change goes to --out. --before: an earlier count of the assemblies, to show what a repair of it changed."""
    outside_repo(a.out, Path(__file__).resolve().parents[4])
    twelve, out = set(a.twelve.read_text().split()), {}
    known, before = assemblies(a.assemblies, twelve), a.before and assemblies(a.before, twelve)
    with open(a.out, "w") as ledger:
        for f in sorted(a.loci.glob("*.json")):
            x, locus = f.stem, json.loads(f.read_text())
            wins = windows({c: s[NEAR:-NEAR] for c, s in locus["windows"].items()})
            first, judged, alone, named, people, classes = next(iter(wins)), [], [], [], [], Counter()
            n = Counter(people_without_a_complete_reference=0, people_whose_molecules_show_other_genes=0,
                        dropped_calls=0, changes_of_the_disease_gene_lost_with_them=0)
            if before:
                n.update(dict.fromkeys(("people_whose_molecules_showed_other_genes_before", "reference_changes_added",
                                        "reference_changes_removed", "added_on_a_gene_the_person_lacked_before"), 0))
            for d in a.dir:
                who = (d / "person.txt").read_text().strip()
                copies = whole(known[who], x)
                if copies is None:
                    n["people_without_a_complete_reference"] += 1
                    continue
                failed = a.new_people and (d / "failed").exists()
                if not failed and not (d / x / "calls.tsv").exists():
                    raise ValueError(f"{d.name}: no calls at {x}")
                rows, mask = truth(copies, wins, locus["repeats"])
                names = {} if failed else json.loads((d / x / "name.json").read_text())["parts_named"]
                agrees = failed or shown(names, copies)
                n["people_whose_molecules_show_other_genes"] += not agrees
                old = whole(before[who], x) if before else None
                if old is not None:
                    n["people_whose_molecules_showed_other_genes_before"] += not shown(names, old)
                    was, now = carried(truth(old, wins, locus["repeats"])[0], wins), carried(rows, wins)
                    n["reference_changes_added"] += len(now - was)
                    n["reference_changes_removed"] += len(was - now)
                    n["added_on_a_gene_the_person_lacked_before"] += sum(
                        c[0] not in {o["gene"] for o in old} for c in now - was)
                table = []
                if not failed:
                    with open(d / x / "calls.tsv") as t:
                        table = list(csv.DictReader(t, delimiter="\t"))
                calls = smn.as_predictions(table, wins, together=True)
                more = smn.as_predictions(table, wins)
                gene = {r[k]: r["copy_key"] for k, rs in (("unit_key", rows), ("prediction_key", calls)) for r in rs}
                got = match.match_window(wins, rows, calls, mask)
                n["dropped_calls"] += len(more) - len(calls)
                n["changes_of_the_disease_gene_lost_with_them"] += len(
                    found_on(match.match_window(wins, rows, more, mask), rows, first) - found_on(got, rows, first))
                for r in got:
                    r["gene"] = gene[(r["truth_keys"] or r["prediction_keys"])[0]]
                    ledger.write(json.dumps({"dir": d.name, "locus": x, **r}) + "\n")
                    classes[("disease gene" if r["gene"] == first else "other or no name", r["class"])] += 1
                judged.append(([r["class"] for r in got], [[None, c["gene"]] for c in copies]))
                claimed = {r["prediction_key"]: r["copy_key"] for r in calls}
                alone.append(on_one(got, claimed, first))
                named.append(on_one(got, {k: c or "none" for k, c in claimed.items()}, first))
                place = {r["prediction_key"]: (r["copy_key"], *match.shifts(w.seq, match.trim(w, r["variant"]))[0])
                         for r in calls for w in [wins[r["copy_key"] or first]]}
                people.append({
                    "rows": got, "claimed": claimed, "changes": carried(rows, wins), "failed": failed, "agrees": agrees,
                    "wrong": [tuple(place[k] for k in sorted(r["prediction_keys"])) for r in got
                              if r["class"] in smn.WRONG_CLAIM],
                    "unnamed": sum(c is None for c in claimed.values()), "dropped": len(more) - len(calls),
                    "second": [c.get("far") for c in copies if c["gene"] == first],
                    "converted": {c["gene"] for c in copies if c.get("tract", 0) >= g.TRACT}})
            out[x] = {**n, "classes": {k: {c: m for (j, c), m in sorted(classes.items()) if j == k}
                                       for k in ("disease gene", "other or no name")}}
            if judged:
                out[x]["all"] = smn.gate(judged)
                out[x]["disease_gene"] = smn.verdict(*zip(*alone))
                out[x]["disease_gene_calls_with_a_gene_name_only"] = smn.verdict(*zip(*named))
            if a.new_people:
                out[x] = {"people_without_a_complete_reference": new.few(n["people_without_a_complete_reference"]),
                          **new.report(people, first)}
    print(json.dumps(out, indent=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="what", required=True)
    for what, options, rest in (("prepare", ("out",), "genes"), ("name", ("locus", "out"), "sam"),
                                ("table", ("locus", "named", "out"), "vcf"),
                                ("compare", ("loci", "twelve", "assemblies", "out"), "dir")):
        p = sub.add_parser(what)
        for o in options:
            p.add_argument(f"--{o}", type=Path, required=True)
        if what == "compare":
            p.add_argument("--before", type=Path)
            p.add_argument("--new-people", action="store_true")
        p.add_argument(rest, nargs="+", **({"choices": sorted(g.LOCI)} if rest == "genes" else {"type": Path}))
    a = ap.parse_args()
    globals()[a.what](a)


if __name__ == "__main__":
    main()
