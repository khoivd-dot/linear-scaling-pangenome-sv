#!/usr/bin/env python3
"""The gene table of the duplicated-regions study (docs/frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md): each change under
50 bases that a person carries in a gene is found on the right copy, on a wrong copy, missed, or the arm cannot tell.

    region_genes.py table WORK REGION SEGDUPS.bed GENES.gtf.gz REGION_SCREEN.json OUT.json [--arms A,B] [--least N] [--truth truth/r]
        WORK is the folder of region_calls.py. --least: a bubble with a genotype quality (GQ) under N gives no answer.
        OUT.json holds totals over people and names nobody.
    region_genes.py limit OUT.json...
        Tables of the development regions with several --least: for every arm the lowest limit that the rule allows.

The other copies of a gene are the places of the window that its own sequence aligns to. Copies outside the window cannot be
seen, so the table gives the share of the gene that has a copy inside. Changes are compared by gene_benchmark/match.py.
"""
import argparse
import json
import os
import random
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "region_screen")]
import realistic  # noqa: E402
import region_calls as rc  # noqa: E402
from gene_benchmark import match  # noqa: E402
from heldout import read_vcf, trim  # noqa: E402

COPY_LEAST = 1_000                       # bases of a gene that have to align for a place to be called a copy
WRONG_MOST, ANSWERS_LEAST = 0.05, 60     # the rule for the quality limit
PEOPLE_LEAST, DRAWS, SEED = 20, 2_000, 42
CLASSES = ("right copy", "wrong copy", "missed", "cannot tell")   # they add up to the changes
BESIDE = ("right copy and genotype", "missed, in the panel", "missed, not in the panel", "missed, too crowded to compare",
          "found on any copy", "findings", "wrong findings")


def align_all(R, seq):
    import mappy
    return [h for h in mappy.Aligner(seq=R, preset="asm20", best_n=50).map(seq) if h.mlen >= COPY_LEAST]


def copies(chrom, start, R, a, b, aligner=align_all):
    """The gene R[a:b] and its other copies in the window, as match.py's windows, all placed in the gene's own frame."""
    row = lambda key, s, e, strand, blocks: {"copy_key": key, "contig": chrom, "start": start + s, "strand": strand,  # noqa: E731
                                             "sequence": R[s:e], "blocks": blocks}
    out, taken = {"gene": match.Window(row("gene", a, b, "+", [[0, 0, b - a]]))}, [(a, b)]
    for h in sorted(aligner(R, R[a:b]), key=lambda h: -h.mlen):
        if any(h.r_st < e and s < h.r_en for s, e in taken):
            continue
        blocks, r, q = [], 0, h.q_st if h.strand > 0 else h.q_en
        for n, op in h.cigar:
            if op in (0, 7, 8):
                blocks.append([r, q if h.strand > 0 else q - n, n])
            r += n if op in (0, 2, 3, 7, 8) else 0
            q += h.strand * n if op in (0, 1, 7, 8) else 0
        key = f"copy{len(out)}"
        out[key] = match.Window(row(key, h.r_st, h.r_en, "+" if h.strand > 0 else "-", blocks))
        taken.append((h.r_st, h.r_en))
    return out


def leftmost(R, variants):
    """{(start, end, bases)} with insertions and deletions at their leftmost place, as in rows()."""
    out = set()
    for r in variants:
        s, e, b = trim(*r)
        s, ref, b = match.shifts(R, (s, R[s:e], b))[0]
        out.add((s, s + len(ref), b))
    return out


def answers(path, start, least):
    """(two sequences' edits with the bubble each lies in, bubbles without an answer), as region_calls.chosen."""
    haps, silent, spans = ([], []), [], []
    with open(path) as fh:
        for f in (line.rstrip("\n").split("\t") for line in fh if line[0] != "#"):
            s, e = int(f[1]) - 1 - start, int(f[1]) - 1 - start + len(f[3])
            spans.append((s, e))
            x = dict(zip(f[8].split(":"), f[9].split(":")))
            g = x["GT"].replace("|", "/").split("/")
            if len(g) != 2 or "." in g or least and float(x["GQ"]) < least:
                silent.append((s, e))
                continue
            for hap, k in zip(haps, map(int, g)):
                if k:
                    hap.append((s, e, f[4].split(",")[k - 1].upper()))
    return haps, silent, spans


def rows(d, haps, wins, key, phase):
    """The changes under 50 bases of two sequences that lie in one of the windows, as rows for match.py. One change written at
    two equivalent places is one row."""
    found = defaultdict(set)
    for h, hap in zip("12", haps):
        for r in hap:
            s, e, b = trim(*r)
            v = {"contig": d.chrom, "start": d.start + s, "end": d.start + e, "ref": d.R[s:e], "alt": b}
            copy = match.locate(v, wins)
            if copy and max(e - s, len(b)) < match.SV_MIN:
                w = wins[copy]
                found[copy, match.shifts(w.seq, match.trim(w, v))[0]].add(h)
    out = []
    for n, ((copy, (s, ref, alt)), on) in enumerate(sorted(found.items())):
        s += wins[copy].start
        out.append({key: f"{key}{n}", "endpoint": "small", "resolution": "resolved", "value": "present", "status": "called",
                    "variant": {"contig": d.chrom, "start": s, "end": s + len(ref), "ref": ref, "alt": alt},
                    "copy_key": copy, "dose": len(on), "haplotypes": sorted(on), "phase_set": phase(s - d.start, n)})
    return out


def tally(d, wins, truth, calls, mask, silent, panel):
    """Counter for one person, gene and arm."""
    inside = lambda v: any(a <= v["start"] and v["end"] <= b for _, a, b in mask)  # noqa: E731
    refs = {r["unit_key"]: r for r in truth if inside(r["variant"])}
    preds = {r["prediction_key"]: r for r in calls}
    n, used = Counter(), set()
    for x in match.match_window(wins, list(refs.values()), calls, mask):
        if not x["truth_keys"] or refs[x["truth_keys"][0]]["copy_key"] != "gene":
            continue
        v = refs[x["truth_keys"][0]]["variant"]
        cls, a, b = x["class"], v["start"] - d.start, v["end"] - d.start
        n["changes"] += 1
        if cls in ("correct_copy", "over_placed"):
            used |= set(x["prediction_keys"])
        if cls == "correct_copy":
            n["right copy"] += 1
            n["right copy and genotype"] += x["dosage_supported"] is True
        elif cls in ("wrong_copy", "over_placed"):
            n["wrong copy"] += 1
        elif not cls.startswith("missed") or cls == "missed.unphased" or any(s <= a and b <= e for s, e in silent):
            n["cannot tell"] += 1
        else:
            n["missed"] += 1
            n["missed, in the panel" if (a, b, v["alt"]) in panel else "missed, not in the panel"] += 1
            n["missed, too crowded to compare"] += cls == "missed.search_limit"
        n["found on any copy"] += cls in match.FOUND
    mine = {k for k, r in preds.items() if r["copy_key"] == "gene" and inside(r["variant"])}
    n["findings"], n["wrong findings"] = len(mine), len(mine - used)
    return n


def interval(people):
    """95% interval of the share on the right copy, by drawing people again."""
    rnd, got = random.Random(SEED), []
    for _ in range(DRAWS):
        x = [rnd.choice(people) for _ in people]
        got.append(sum(a["right copy"] for a in x) / sum(a["changes"] for a in x))
    got.sort()
    return [round(got[int(DRAWS * q)], 3) for q in (0.025, 0.975)]


def table(d, region, genes, arms, least=0):
    """genes: {name: (start, end) on the window}."""
    wins = {g: copies(d.chrom, d.start, d.R, *span) for g, span in genes.items()}
    count, called = defaultdict(list), Counter()
    for arm in arms:
        panel_vcf, panel = os.path.join(d.work, "panels", arm + ".vcf"), set()
        haps = defaultdict(list)
        for _, p, ref, alts, gts in read_vcf(panel_vcf):
            for who, g in gts.items():
                for h, k in enumerate(g):
                    if k:
                        haps[who, h].append((p - d.start, p - d.start + len(ref), alts[k - 1]))
        for edits in haps.values():
            panel |= leftmost(d.R, rc.spell(d.R, edits, Counter()))
        for person in d.people:
            truth, bed = rc.truth_of(d, person)
            path = os.path.join(d.work, "geno", f"{person}_{arm}.vcf")
            called[arm] += os.path.exists(path)
            # a failed run answers nothing anywhere
            edits, silent, spans = answers(path, d.start, least) if os.path.exists(path) else (([], []), [(0, len(d.R))], [])
            said = [rc.spell(d.R, x, Counter()) for x in edits]
            bubble = lambda s, n: next((f"b{a}" for a, b in spans if a <= s < b), f"alone{n}")  # noqa: E731, B023
            for g, w in wins.items():
                count[g, arm].append(tally(d, w, rows(d, truth, w, "unit_key", lambda s, n: "t"),
                                           rows(d, said, w, "prediction_key", bubble), bed, silent, panel))
    out = {}
    for g, w in wins.items():
        a, b = genes[g]
        shared = {q for key, x in w.items() if key != "gene" for q in x.from_frame}
        out[g] = {"bases": b - a, "copies_in_the_window": len(w) - 1, "share_with_a_copy_in_the_window": round(len(shared) / (b - a), 3),
                  "arms": {}}
        for arm in arms:
            total = sum(count[g, arm], Counter())
            carriers = [x for x in count[g, arm] if x["changes"]]
            x = {k: total[k] for k in ("changes", *CLASSES, *BESIDE)}
            if not shared:
                x["wrong copy"] = None   # it cannot be seen, which is not the same as none
            x["people_with_a_change"] = len(carriers)
            if len(carriers) >= PEOPLE_LEAST:
                x["interval_of_the_share_on_the_right_copy"] = interval(carriers)
            out[g]["arms"][arm] = x
    return {"region": region, "people": len(d.people), "least_genotype_quality": least, "runs": dict(called), "genes": out}


def limit(tables):
    """{arm: lowest limit at which at most 5% of its findings in genes are wrong, of at least 60; None if there is none}."""
    got = defaultdict(Counter)
    for t in tables:
        for g in t["genes"].values():
            for arm, x in g["arms"].items():
                got[arm, t["least_genotype_quality"]].update({k: x.get(k, 0) for k in ("findings", "wrong findings")})
    out = {arm: None for arm, _ in got}
    for (arm, least), n in sorted(got.items(), reverse=True):
        if n["findings"] >= ANSWERS_LEAST and n["wrong findings"] <= WRONG_MOST * n["findings"]:
            out[arm] = least
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("table")
    for x in ("work", "region", "segdups", "gtf", "screen", "out"):
        p.add_argument(x)
    p.add_argument("--truth", default="truth/r"); p.add_argument("--arms", default=",".join(rc.ARMS)); p.add_argument("--least", type=float, default=0)
    p = sub.add_parser("limit")
    p.add_argument("tables", nargs="+")
    a = ap.parse_args(argv)
    if a.cmd == "limit":
        print(json.dumps(limit([json.load(open(x)) for x in a.tables])))
        return
    from region_screen import read_genes
    d = rc.load(a.work, a.segdups, a.truth)
    wanted = {g for r in json.load(open(a.screen))["regions"] if r["region"] == a.region for g, _ in r["genes"]}
    genes = {g: (s - d.start, e - d.start) for c, s, e, g in read_genes(a.gtf)
             if g in wanted and c == d.chrom and d.start <= s and e <= d.start + len(d.R)}
    out = table(d, a.region, genes, a.arms.split(","), a.least)
    out["genes_not_in_the_window"] = sorted(wanted - set(genes))
    with open(a.out, "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
