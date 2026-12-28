#!/usr/bin/env python3
"""Is a change that two methods report on the same gene copy more reliable than a change of one method?
Rules: docs/frontier/FRONTIER_DUPLICATED_REGIONS_AGREEMENT.md.

    region_agree.py count WORK REGION SEGDUPS.bed GENES.gtf.gz REGION_SCREEN.json OUT FIRST SECOND... [--limits A,B] [--second-limits C,D ...] [--without GENE,GENE] [--person P]
        WORK is the folder of region_calls.py. One file OUT.SECOND.tsv for each second method, and one list of limits for each. The files have
        counts for every person and gene, so they stay private.
    region_agree.py verdict OUT.json FIRST SECOND COUNTS.tsv... [--control CONTROL.json]
        Totals and the answer of the parts of the rule. Names nobody. CONTROL.json: the same for two panels with one program, for part 4.
"""
import argparse
import csv
import json
import math
import os
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE), HERE]
import region_calls as rc  # noqa: E402
import region_genes as rg  # noqa: E402
from gene_benchmark import match  # noqa: E402
from region_score import t_quantile  # noqa: E402

LIMITS = "0,10,20,30,50,100,200,500,1000,2000,5000,10000"
USUAL, LESS_WRONG, KEEPS = 10, 2 / 3, 0.9   # path-walk's usual limit; the shares in parts 1 and 2 of the rule
GROUPS = ("same change, same copy", "same change, copy differs or open", "contradicted", "no answer")
place = lambda r: (r["copy_key"], r["variant"]["start"], r["variant"]["ref"], r["variant"]["alt"])  # noqa: E731


def read(d, path, least, cache):
    """(two sequences' changes, sequences whose copy is open, stretches without an answer, bubbles, changes in their own spelling).
    cache: {changes of a sequence: their spelling}. Spelling is the slow step, and most sequences are the same at several limits."""
    if not os.path.exists(path):   # a failed run answers nothing anywhere
        return ([], []), [], [(0, len(d.R))], [], set()
    haps, silent, spans, loose = rg.answers(path, d.start, least)
    for x in map(tuple, [*haps, *loose]):
        if x not in cache:
            own = set()
            cache[x] = rc.spell(d.R, x, Counter(), own=own), own
    return *([cache[tuple(x)][0] for x in y] for y in (haps, loose)), silent, spans, set().union(*(cache[tuple(x)][1] for x in (*haps, *loose)))


def calls_of(d, wins, answer):
    """(rows whose copy is named, rows whose copy is open, rows in their own spelling as places)."""
    haps, loose, _, spans, own = answer
    bubble = lambda s, n: next((f"b{a}" for a, b in spans if a <= s < b), f"alone{n}")  # noqa: E731
    named = rg.rows(d, haps, wins, "prediction_key", bubble)
    open_ = [x | {"prediction_key": "open" + x["prediction_key"], "copy_key": None, "dose": None} for x in rg.rows(d, loose, wins, "prediction_key", bubble)]
    return named, open_, {place(r) for r in rg.rows(d, [own], wins, "prediction_key", bubble)}


def wrong(d, wins, truth, calls, mask):
    """{place of a finding in the gene: whether it is wrong}, as region_genes.tally counts them."""
    inside = lambda v: any(a <= v["start"] and v["end"] <= b for _, a, b in mask)  # noqa: E731
    refs = {r["unit_key"]: r for r in truth if inside(r["variant"])}
    used = {k for x in match.match_window(wins, list(refs.values()), calls, mask) if x["class"] in ("correct_copy", "over_placed")
            and x["truth_keys"] and refs[x["truth_keys"][0]]["copy_key"] == "gene" for k in x["prediction_keys"]}
    return {place(r): r["prediction_key"] not in used for r in calls if r["copy_key"] == "gene" and inside(r["variant"])}


def judge(d, wins, truth, named, open_, own, mask, silent, name, n):
    """Adds one answer's counts to n under its name and returns its findings."""
    t = rg.tally(d, wins, truth, named + open_, mask, silent, set())
    found = wrong(d, wins, truth, named + open_, mask)
    if (len(found), sum(found.values())) != (t["findings"], t["wrong findings"]):
        raise SystemExit("FATAL: the findings differ from those of the gene table")
    n["changes"] = t["changes"]
    for k in ("right copy", "right copy and genotype", "wrong copy", "missed", "cannot tell", "findings", "wrong findings"):
        n[f"{name}|{k}"] = t[k]
    n[f"{name}|own findings"], n[f"{name}|own wrong"] = len(own & set(found)), sum(found[p] for p in own & set(found))
    return found


def agree(first, second):
    """The rows of the first answer that the second one has on the same copy. The number of chromosomes stays open where it differs."""
    dose = {place(r): r["dose"] for r in second}
    return [r if dose[place(r)] == r["dose"] else r | {"dose": None} for r in first if place(r) in dose]


def groups(d, wins, first, named, open_, silent):
    """{place of a finding of the first method in the gene: its group}."""
    in_gene = lambda r: match.item(r, "prediction_key", match.locate(r["variant"], wins), wins, False)["image"].get("gene")  # noqa: E731
    same, elsewhere, out = {place(r) for r in named}, {in_gene(r) for r in named + open_} - {None}, {}
    for r in first:
        if r["copy_key"] != "gene":
            continue
        a, b = r["variant"]["start"] - d.start, r["variant"]["end"] - d.start
        out[place(r)] = GROUPS[0 if place(r) in same else 1 if in_gene(r) in elsewhere else 3 if any(s <= a and b <= e for s, e in silent) else 2]
    return out


def count(d, genes, arms, limits, cache, aligner=rg.align_all):
    """[(gene, person, Counter)]. arms: the two methods; limits: for each of them, 0 first."""
    wins = {g: rg.copies(d.chrom, d.start, d.R, *span, aligner) for g, span in genes.items()}
    out = []
    for person in d.people:
        haps, bed = rc.truth_of(d, person)
        answers = {(a, least): read(d, os.path.join(d.work, "geno", f"{person}_{a}.vcf"), least, cache) for a, ls in zip(arms, limits) for least in ls}
        for g, w in wins.items():
            n, truth = Counter(), rg.rows(d, haps, w, "unit_key", lambda s, n: "t")
            rows = {k: calls_of(d, w, x) for k, x in answers.items()}
            found = {(a, least): judge(d, w, truth, *rows[a, least], bed, answers[a, least][2], f"{a}@{least:g}", n) for a, least in answers}
            (one, _, own), (two, open_, own2) = (rows[a, 0] for a in arms)
            silent = [answers[a, 0][2] for a in arms]
            both = agree(one, two)
            kept = {place(r) for r in both}
            disputed = [(r["variant"]["start"] - d.start, r["variant"]["end"] - d.start) for r in one + two + open_ if place(r) not in kept]
            judge(d, w, truth, both, [], own | own2, bed, silent[0] + silent[1] + disputed, "both", n)
            n["both|same number of chromosomes"] = sum(r["dose"] is not None and place(r) in found[arms[0], 0] for r in both)
            for p, group in groups(d, w, one, two, open_, silent[1]).items():
                if p in found[arms[0], 0]:
                    kind = "single bases" if len(p[2]) == len(p[3]) == 1 else "insertions and deletions"
                    n[f"{group}|{kind}|findings"] += 1
                    n[f"{group}|{kind}|wrong findings"] += found[arms[0], 0][p]
            alone = {p: bad for p, bad in found[arms[1], 0].items() if p not in kept}
            n["only the second|findings"], n["only the second|wrong findings"] = len(alone), sum(alone.values())
            out.append((g, person, n))
    return out


def at(rows, right):
    """(the counts of one method where it finds `right` changes, the one or two places in rows they come from): two neighbouring limits mixed in
    proportion. rows: loosest limit first. A method that finds more at its strictest limit is taken there, and one that never finds as many without a limit."""
    if rows[0]["right copy"] <= right:
        return dict(rows[0]), [0]
    i = max(i for i, x in enumerate(rows) if x["right copy"] >= right)
    if i + 1 == len(rows):
        return dict(rows[i]), [i]
    a, b = rows[i], rows[i + 1]
    part = (right - b["right copy"]) / (a["right copy"] - b["right copy"])
    return {k: part * a[k] + (1 - part) * b[k] for k in a}, [i, i + 1] if part < 1 else [i]


def share(x, own=True):
    """Share of the findings that are wrong; own=False leaves out the changes that kept their own spelling."""
    a, b = (x["wrong findings"], x["findings"]) if own else (x["wrong findings"] - x["own wrong"], x["findings"] - x["own findings"])
    return a / b if b else float("nan")


def answer(total, arms, limits):
    """What part 1 compares, from one Counter of totals: (both, {method: its counts at the same number of right changes, and the limits used})."""
    keys = ("right copy", "findings", "wrong findings", "own findings", "own wrong")
    of = lambda name: {k: total[f"{name}|{k}"] for k in keys}  # noqa: E731
    both = of("both")
    got = {a: at([of(f"{a}@{x:g}") for x in ls], both["right copy"]) for a, ls in zip(arms, limits)}
    return both, {a: x for a, (x, _) in got.items()}, {a: [ls[i] for i in got[a][1]] for a, ls in zip(arms, limits)}


def jackknife(parts, value):
    """95% interval of value(total) with every part left out in turn."""
    total, m = sum(parts, Counter()), len(parts)
    got = [value(total - p) for p in parts]
    mean = sum(got) / m
    half = t_quantile(0.975, m - 1) * math.sqrt((m - 1) / m * sum((x - mean) ** 2 for x in got))
    return [round(value(total) - half, 4), round(value(total) + half, 4)]


def verdict(rows, arms, control=None):
    """rows: (region, gene, person, key, number). control: the verdict on two panels with one program."""
    by = {"people": defaultdict(Counter), "regions": defaultdict(Counter)}
    genes = defaultdict(set)
    for region, gene, person, key, n in rows:
        by["people"][person][key] += n
        by["regions"][region][key] += n
        genes[region].add(gene)
    total = sum(by["people"].values(), Counter())
    limits = [sorted({float(k.split("@")[1].split("|")[0]) for k in total if k.startswith(a + "@")}) for a in arms]
    if any(x[0] != 0 for x in limits) or USUAL not in limits[0]:
        raise SystemExit("FATAL: the limits 0 and, for the first method, 10 are needed")
    both, alone, used = answer(total, arms, limits)
    best, best_own = (min(arms, key=lambda a: share(alone[a], own)) for own in (True, False))
    usual = total[f"{arms[0]}@{USUAL}|right copy"]

    def gain(t):
        b, x, _ = answer(t, arms, limits)
        return share(x[best]) - share(b)
    interval = {k: jackknife(list(v.values()), gain) for k, v in by.items()}
    parts = {"1. a third fewer wrong findings": share(both) <= LESS_WRONG * share(alone[best]),
             "1. the same without own spelling": share(both, False) <= LESS_WRONG * share(alone[best_own], False),
             "2. nine tenths of the changes kept": both["right copy"] >= KEEPS * usual,
             "3. interval over people above zero": interval["people"][0] > 0,
             "3. interval over regions above zero": interval["regions"][0] > 0}
    if control:
        parts["4. the control neither passes nor has as few wrong findings"] = not control["worth_a_test"] and control["wrong_share"]["both"] > round(share(both), 4)
    of = lambda t, name: {"right copy": round(t[f"{name}|right copy"] / t["changes"], 4),  # noqa: E731
                          "wrong findings": round(share({k: t[f"{name}|{k}"] for k in ("findings", "wrong findings")}), 4) if t[f"{name}|findings"] else None}
    return {"methods": arms, "people": len(by["people"]), "regions": len(by["regions"]), "genes": sum(map(len, genes.values())), "worth_a_test": all(parts.values()), "parts": parts,
            "limits_at_the_same_number_of_right_changes": used, "right_changes": {"both": both["right copy"], **{a: round(x["right copy"], 1) for a, x in alone.items()}},
            "wrong_share": {"both": round(share(both), 4), **{a: round(share(x), 4) for a, x in alone.items()}},
            "wrong_share_without_own_spelling": {"both": round(share(both, False), 4), **{a: round(share(x, False), 4) for a, x in alone.items()}},
            "better_method_minus_both": {"method": best, "difference": round(gain(total), 4), "intervals": interval},
            "by_region": {r: {"genes": len(genes[r]), "changes": t["changes"], "both": of(t, "both"), **{a: of(t, f"{a}@0") for a in arms}} for r, t in sorted(by["regions"].items())},
            "totals": dict(sorted(total.items()))}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("count")
    for x in ("work", "region", "segdups", "gtf", "screen", "out", "first"):
        p.add_argument(x)
    p.add_argument("second", nargs="+"); p.add_argument("--limits", default=LIMITS); p.add_argument("--second-limits", nargs="+", default=[LIMITS]); p.add_argument("--without", default=""); p.add_argument("--person")
    p = sub.add_parser("verdict")
    p.add_argument("out"); p.add_argument("first"); p.add_argument("second"); p.add_argument("counts", nargs="+"); p.add_argument("--control")
    a = ap.parse_args(argv)
    if a.cmd == "verdict":
        rows = [(*r[:4], int(r[4])) for path in a.counts for r in csv.reader(open(path), delimiter="\t")]
        control = json.load(open(a.control)) if a.control else None
        with open(a.out, "w") as fh:
            json.dump(verdict(rows, [a.first, a.second], control), fh, indent=1)
        return
    from region_screen import read_genes
    d = rc.load(a.work, a.segdups, "truth/r")
    d = d._replace(people=[p for p in d.people if a.person in (None, p)])
    wanted = {g for r in json.load(open(a.screen))["regions"] if r["region"] == a.region for g, _ in r["genes"]} - set(a.without.split(","))
    genes = {g: (s - d.start, e - d.start) for c, s, e, g in read_genes(a.gtf) if g in wanted and c == d.chrom and s >= d.start and e <= d.start + len(d.R)}
    numbers, cache = lambda x: [float(y) for y in x.split(",")], {}  # noqa: E731
    if len(a.second) != len(a.second_limits):
        raise SystemExit("FATAL: one list of limits for each second method is needed")
    for second, limits in zip(a.second, a.second_limits):
        with open(f"{a.out}.{second}.tsv", "w") as fh:
            for g, person, n in count(d, genes, [a.first, second], [numbers(a.limits), numbers(limits)], cache):
                fh.writelines(f"{a.region}\t{g}\t{person}\t{k}\t{v}\n" for k, v in n.items())


if __name__ == "__main__":
    main()
