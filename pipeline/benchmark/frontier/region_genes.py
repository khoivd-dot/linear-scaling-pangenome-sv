#!/usr/bin/env python3
"""The gene table of the duplicated-regions study (docs/frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md): each change under
50 bases that a person carries in a gene is found on the right copy, on a wrong copy, missed, or the arm cannot tell.

    region_genes.py table WORK REGION SEGDUPS.bed GENES.gtf.gz REGION_SCREEN.json OUT.json [--arms A,B] [--least N] [--truth truth/r]
                          [--people PEOPLE.tsv] [--without GENE,GENE] [--within BASES.bed] [--part 0.9]
        WORK is the folder of region_calls.py. --least: a bubble with a genotype quality (GQ) under N gives no answer.
        OUT.json holds totals over people and names nobody. PEOPLE.tsv has the same counts for each person, for compare, and stays private.
        --without: genes that the arms do not cover. They get no counts, and are not "missed". --within: only changes on these bases count.
        --part: a gene that reaches out of the window counts, with its bases inside, if they are at least this share of it.
    region_genes.py limit OUT.json...
        Tables of the development regions with several --least: for every arm the lowest limit that the rule allows.
    region_genes.py compare LIMITS.json RANDOM.txt REGION_PEOPLE.json TOOLS OUT.json PEOPLE.tsv...
        RANDOM.txt: the random regions of the study (region_people.py study --only-random).
        Every arm over all its genes, without a limit and with its own from LIMITS.json, for the random regions and for those with a
        disease gene. For an arm that is not a panel: its difference from path-walk on the genes that both cover, with an interval at 5% divided
        by TOOLS, the number of tools that ran.

The other copies of a gene are the places of the window that its own sequence aligns to. Copies outside the window cannot be
seen, so the table gives the share of the gene that has a copy inside. Changes are compared by gene_benchmark/match.py.
"""
import argparse
import csv
import json
import os
import random
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "region_screen")]
import realistic  # noqa: E402
import region_calls as rc  # noqa: E402
import region_score  # noqa: E402
from gene_benchmark import match  # noqa: E402
from heldout import read_vcf, trim  # noqa: E402

COPY_LEAST = 1_000                       # bases of a gene that have to align for a place to be called a copy
ALL_CHAINS = 0x800000                    # minimap2 -P: without it a copy that scores under 80% of the gene itself is dropped
WRONG_MOST, ANSWERS_LEAST = 0.05, 60     # the rule for the quality limit
PEOPLE_LEAST, DRAWS, SEED = 20, 2_000, 42
CLASSES = ("right copy", "wrong copy", "missed", "cannot tell")   # they add up to the changes
BESIDE = ("right copy and genotype", "missed, in the panel", "missed, not in the panel", "missed, too crowded to compare",
          "found on any copy", "findings", "wrong findings")
BY_COPY = {"parascopy"}   # tools with one line for each copy: GT and GQ for the copy, PGT and PGQ for all copies together
COUNTS = ("changes", *CLASSES, *BESIDE)
KEYS = ("region", "gene", "arm", "least", "person")


def align_all(R, seq):
    import mappy
    return [h for h in mappy.Aligner(seq=R, preset="asm20", extra_flags=ALL_CHAINS).map(seq) if h.mlen >= COPY_LEAST]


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
    """(two sequences' edits, stretches without an answer, all stretches, sequences whose copy is open). 1/. reports its one allele, and what
    that lacks has no answer. Without a genotype, PGT and PGQ can name any number of sequences that lie on some copy (ctyper)."""
    haps, silent, spans, loose = ([], []), [], [], defaultdict(list)
    with open(path) as fh:
        for f in (line.rstrip("\n").split("\t") for line in fh if line[0] != "#"):
            s, e = int(f[1]) - 1 - start, int(f[1]) - 1 - start + len(f[3])
            spans.append((s, e))
            x = dict(zip(f[8].split(":"), f[9].split(":")))
            g, into = x["GT"].replace("|", "/").split("/"), haps
            if len(g) != 2 or g == [".", "."] or least and float(x["GQ"]) < least:
                g = x.get("PGT", ".").replace("|", "/").split("/")
                if "." in g or least and float(x["PGQ"]) < least:
                    silent.append((s, e))
                    continue
                into = [loose[i] for i in range(len(g))]
            if "." in g:
                silent.append((s, e))
            for hap, k in zip(into, g):
                if k not in "0.":
                    hap.append((s, e, f[4].split(",")[int(k) - 1].upper()))
    return haps, silent, spans, list(loose.values())


def by_copy(path, start, least):
    """(changes as (REF and ALT edit, copies with it or None where the copy is open, line), stretches without an answer) of a tool
    with a line for each copy. A person can have one or three copies, so GT holds any number of alleles. Quality 0 is
    Parascopy's sign that its own filter rejects the line, which is no answer."""
    said, silent = [], []
    with open(path) as fh:
        for n, f in enumerate(line.rstrip("\n").split("\t") for line in fh if line[0] != "#"):
            s, ref, alts = int(f[1]) - 1 - start, f[3].upper(), f[4].upper().split(",")
            x = dict(zip(f[8].split(":"), f[9].split(":")))
            for gt, gq in ("GT", "GQ"), ("PGT", "PGQ"):
                g, q = x.get(gt, ".").replace("|", "/").split("/"), x.get(gq, ".")
                if "." not in g and (not least if q == "." else float(q) >= least and float(q) > 0):
                    for k in {int(k) for k in g} - {0}:
                        alt, many = alts[k - 1], g.count(str(k)) if gt == "GT" else None
                        # neighbouring changed bases in one record are single changes, as in the truth
                        parts = [(s + i, a, b) for i, (a, b) in enumerate(zip(ref, alt)) if a != b] if len(ref) == len(alt) else [(s, ref, alt)]
                        said += [(v, many, f"line{n}.{k}") for v in parts]
                    break
            else:
                silent.append((s, s + len(ref)))
    return said, silent


def rows_by_copy(d, said, wins):
    """by_copy's changes as rows for match.py. Nothing is known about phase between lines."""
    out = []
    for (at, ref, alt), many, line in said:
        s, e, b = trim(at, ref, alt)
        v = {"contig": d.chrom, "start": d.start + s, "end": d.start + e, "ref": d.R[s:e], "alt": b}
        copy = match.locate(v, wins)
        if copy and max(e - s, len(b)) < match.SV_MIN:
            out.append({"prediction_key": f"prediction_key{len(out)}", "endpoint": "small", "resolution": "resolved", "value": "present",
                        "status": "called", "variant": v, "copy_key": copy if many else None, "dose": many, "haplotypes": ["1"], "phase_set": line})
    return out


def rows(d, haps, wins, key, phase):
    """The changes under 50 bases of two sequences that lie in one of the windows, as rows for match.py. One change written at
    two equivalent places is one row."""
    found = defaultdict(set)
    for h, hap in enumerate(haps, 1):
        for r in hap:
            s, e, b = trim(*r)
            v = {"contig": d.chrom, "start": d.start + s, "end": d.start + e, "ref": d.R[s:e], "alt": b}
            copy = match.locate(v, wins)
            if copy and max(e - s, len(b)) < match.SV_MIN:
                w = wins[copy]
                found[copy, match.shifts(w.seq, match.trim(w, v))[0]].add(str(h))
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


def table(d, region, genes, arms, least=0, each=None, within=None):
    """genes: {name: (start, end) on the window}. each: a list that takes one row for every person, gene and arm. within: stretches as in a BED."""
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
            bed = bed if within is None else rc.realistic.intersect(bed, within)
            path = os.path.join(d.work, "geno", f"{person}_{arm}.vcf")
            called[arm] += os.path.exists(path)
            # a failed run answers nothing anywhere
            said, silent, spans, loose = ([], []), [(0, len(d.R))], [], []
            if os.path.exists(path):
                if arm in BY_COPY:
                    lines, silent = by_copy(path, d.start, least)
                else:
                    edits, silent, spans, loose = answers(path, d.start, least)
                    said, loose = ([rc.spell(d.R, x, Counter()) for x in y] for y in (edits, loose))
            bubble = lambda s, n: next((f"b{a}" for a, b in spans if a <= s < b), f"alone{n}")  # noqa: E731, B023
            for g, w in wins.items():
                calls = rows_by_copy(d, lines, w) if arm in BY_COPY and os.path.exists(path) else rows(d, said, w, "prediction_key", bubble)
                calls += [x | {"prediction_key": "open" + x["prediction_key"], "copy_key": None, "dose": None} for x in rows(d, loose, w, "prediction_key", bubble)]
                count[g, arm].append(tally(d, w, rows(d, truth, w, "unit_key", lambda s, n: "t"), calls, bed, silent, panel))
                if each is not None:
                    each.append((region, g, arm, least, person, *(count[g, arm][-1][k] for k in COUNTS)))
    out = {}
    for g, w in wins.items():
        a, b = genes[g]
        shared = {q for key, x in w.items() if key != "gene" for q in x.from_frame}
        out[g] = {"bases": b - a, "copies_in_the_window": len(w) - 1, "share_with_a_copy_in_the_window": round(len(shared) / (b - a), 3),
                  "arms": {}}
        for arm in arms:
            total = sum(count[g, arm], Counter())
            carriers = [x for x in count[g, arm] if x["changes"]]
            x = {k: total[k] for k in COUNTS}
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


def shares(people):
    n = sum(people, Counter())
    out = {k: round(n[k] / n["changes"], 4) for k in (*CLASSES, "right copy and genotype", "found on any copy")}
    return out | {"wrong share of the findings": round(n["wrong findings"] / n["findings"], 4) if n["findings"] else None}


def difference(mine, other, level):
    """Share on the right copy, mine minus other, over the same people, with an interval that draws people again."""
    share = lambda x: sum(a["right copy"] for a in x) / sum(a["changes"] for a in x)  # noqa: E731
    out = {"difference": round(share(mine) - share(other), 4)}
    if len(mine) >= PEOPLE_LEAST:
        rnd, got = random.Random(SEED), []
        for _ in range(5 * DRAWS):
            x = rnd.choices(range(len(mine)), k=len(mine))
            got.append(share([mine[i] for i in x]) - share([other[i] for i in x]))
        got.sort()
        out |= {"level": round(level, 4), "interval": [round(got[int(len(got) * q)], 4) for q in (level / 2, 1 - level / 2)]}
    return out


def compare(rows, limits, sets, tools):
    """rows: those of table's each. sets: {name: regions}."""
    data = defaultdict(lambda: defaultdict(dict))   # arm, limit -> gene -> person -> counts
    for r in rows:
        at = data[r["arm"], float(r["least"])][r["region"], r["gene"]]
        if r["person"] in at:
            raise SystemExit(f"FATAL: two rows for one person at {r['gene']}, {r['arm']}, limit {r['least']}")
        at[r["person"]] = Counter({k: int(r[k]) for k in COUNTS})
    arms, first, out = sorted({a for a, _ in data}), region_score.FIRST, {}
    scored = {g for (a, _), genes in data.items() if a == first for g in genes}   # a tool may have run in a region that was left out
    for a in {first, *arms}:
        for least in {0.0, float(limits[a] or 0)}:
            if (a, least) not in data:
                raise SystemExit(f"FATAL: no counts for {a} with limit {least:g}")
    for name, regions in sets.items():
        for how in ("without a limit", "with each method's own limit"):
            got = {a: {g: p for g, p in data[a, 0.0 if how == "without a limit" else float(limits[a] or 0)].items() if g in scored and g[0] in regions}
                   for a in arms}
            all_have = set.intersection(*map(set, got.values()))

            def people(a, genes):
                n = defaultdict(Counter)
                for g in genes:
                    for p, c in got[a][g].items():
                        n[p] += c
                return n
            here = out.setdefault(name, {})[how] = {"genes_that_all_cover": len(all_have), "arms": {}}
            for a in arms:
                if not sum(people(a, got[a]).values(), Counter())["changes"]:
                    continue
                x = here["arms"][a] = {"limit": None if how == "without a limit" else limits[a], "genes": len(got[a]), **shares(people(a, got[a]).values())}
                if sum(people(a, all_have).values(), Counter())["changes"]:
                    x["on_the_genes_that_all_cover"] = shares(people(a, all_have).values())
                if a in rc.ARMS or not set(got[a]) & set(got[first]):
                    continue
                both = set(got[a]) & set(got[first])
                mine, other = people(a, both), people(first, both)
                if {p: c["changes"] for p, c in mine.items()} != {p: c["changes"] for p, c in other.items()}:
                    raise SystemExit(f"FATAL: {a} and {first} were counted on different changes")
                who = sorted(p for p in mine if mine[p]["changes"])
                x["against_path_walk"] = {"genes": len(both), "people": len(who),
                                          **difference([mine[p] for p in who], [other[p] for p in who], region_score.ALPHA / tools)}
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("table")
    for x in ("work", "region", "segdups", "gtf", "screen", "out"):
        p.add_argument(x)
    p.add_argument("--truth", default="truth/r"); p.add_argument("--arms", default=",".join(rc.ARMS)); p.add_argument("--least", type=float, default=0)
    p.add_argument("--people"); p.add_argument("--without", default=""); p.add_argument("--within"); p.add_argument("--part", type=float, default=1)
    p = sub.add_parser("limit")
    p.add_argument("tables", nargs="+")
    p = sub.add_parser("compare")
    p.add_argument("limits"); p.add_argument("random"); p.add_argument("drawn"); p.add_argument("tools", type=int); p.add_argument("out"); p.add_argument("people", nargs="+")
    a = ap.parse_args(argv)
    if a.cmd == "limit":
        print(json.dumps(limit([json.load(open(x)) for x in a.tables])))
        return
    if a.cmd == "compare":
        read = lambda path: json.load(open(path))  # noqa: E731
        sets = {"random regions": set(open(a.random).read().split()),
                "regions with a disease gene": {r for k, v in read(a.drawn)["use"].items() if k.startswith("draw_disease,") for r in v}}
        found = [r for path in a.people for r in csv.DictReader(open(path), delimiter="\t")]
        with open(a.out, "w") as fh:
            json.dump({"tools": a.tools, "sets": compare(found, read(a.limits), sets, a.tools)}, fh, indent=1)
        return
    from region_screen import read_genes
    d = rc.load(a.work, a.segdups, a.truth)
    wanted = {g for r in json.load(open(a.screen))["regions"] if r["region"] == a.region for g, _ in r["genes"]}
    genes, part = {}, {}
    for c, s, e, g in read_genes(a.gtf):
        x, y = max(s, d.start), min(e, d.start + len(d.R))
        if g in wanted and c == d.chrom and y - x >= a.part * (e - s):
            genes[g] = x - d.start, y - d.start
            part |= {g: round((y - x) / (e - s), 3)} if y - x < e - s else {}
    skip, each = set(filter(None, a.without.split(","))) & set(genes), []
    out = table(d, a.region, {g: x for g, x in genes.items() if g not in skip}, a.arms.split(","), a.least, each,
                rc.realistic.read_bed(a.within, d.chrom) if a.within else None)
    out["genes_not_covered"] = sorted(skip)
    for g in set(part) & set(out["genes"]):
        out["genes"][g]["share_of_the_gene_in_the_window"] = part[g]
    if a.people:
        with open(a.people, "w") as fh:
            fh.writelines("\t".join(map(str, r)) + "\n" for r in [(*KEYS, *COUNTS), *each])
    out["genes_not_in_the_window"] = sorted(wanted - set(genes))
    with open(a.out, "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
