#!/usr/bin/env python3
"""Gene benchmark B06/B09: measure on development data what the open scoring rules need.

    calibrate.py constants REF.fa CHROM OUT.json --person TRUTH_PREFIX SEGDUPS_OR_- ARM=CALLS.vcf [ARM=CALLS.vcf ...]
                                                 [--person ...]
        Match real calls of development people again under other matching constants (GRID) and count what changes.
        TRUTH_PREFIX_1.vcf/.bed and _2.vcf/.bed are the two haplotype truths of tier3/truth_calls.py.
    calibrate.py families DONORS.json OUT.json [--events K ...] [--shrink X] [--margin M] [--studies N] [--reps N]
        Draw studies of 5 to 60 families from real development donors and report how often score.py's interval
        contains the true mean, and how often its lower end clears the margin.
        DONORS.json: [{"family": ..., "a": [correct, events], "b": [correct, events]}, ...]

How each number turns into a rule is fixed in docs/frontier/FRONTIER_GENE_SCORING.md, "How the open rules are chosen".
Outputs are totals over people and name nobody. Development people only: neither command may see a final case.
"""
import argparse
import collections
import json
import os
import random
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import realistic  # noqa: E402
from gene_benchmark import match, score  # noqa: E402

GRID = {"CLUSTER_GAP": (10, 20, 50, 100, 200), "MAX_ITEMS": (6, 8, 10, 12), "JOIN_GAP": (0, 10, 30, 50)}
FAMILIES = (5, 8, 10, 12, 15, 20, 25, 30, 40, 60)
WINDOW, EDGE = 10_000, 1_000   # bp; windows are cut only where no record lies within EDGE


# ---- real calls as schema-like rows ----

def small(seq, pos, ref, alt):
    """(0-based start, ref, alt) placed leftmost, or None for no change and for SVs."""
    s, r, a = match.trim(match.Window({"copy_key": "", "contig": "", "start": pos - 1, "strand": "+", "sequence": ref,
                                       "blocks": []}), {"contig": "", "start": pos - 1, "ref": ref, "alt": alt})
    if not (r or a) or max(len(r), len(a)) >= match.SV_MIN:
        return None
    match.must(seq[pos - 1:pos - 1 + len(ref)] == ref, f"reference allele mismatch at {pos}")
    return match.shifts(seq, (s + pos - 1, r, a))[0]


def row(chrom, change, haps, dose, key, name):
    s, r, a = change
    return {key: name, "endpoint": "small", "copy_key": chrom, "resolution": "resolved", "value": "present",
            "status": "called", "dose": dose, "haplotypes": haps, "phase_set": "one",
            "variant": {"contig": chrom, "start": s, "end": s + len(r), "ref": r, "alt": a}}


def read_truth(prefix, chrom, seq, mask):
    """Truth rows inside the callable mask, and how many records repeat a change on one haplotype."""
    seen, repeats = collections.defaultdict(list), 0
    for h in (1, 2):
        for line in open(f"{prefix}_{h}.vcf"):
            f = line.rstrip("\n").split("\t")
            if line.startswith("#") or f[0] != chrom:
                continue
            c = small(seq, int(f[1]), f[3].upper(), f[4].upper())
            if c is None:
                continue
            lo, hi = match.span(seq, c)
            if any(s <= lo and hi <= e for _, s, e in mask):
                repeats += h in seen[c]
                seen[c] = sorted({*seen[c], h})
    return [row(chrom, c, h, len(h), "unit_key", f"u{i}") for i, (c, h) in enumerate(sorted(seen.items()))], repeats


def read_calls(path, chrom, seq):
    out = []
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if line.startswith("#") or f[0] != chrom:
            continue
        gt = f[9].split(":")[0]
        alleles = gt.replace("|", "/").split("/")
        for i, alt in enumerate(f[4].upper().split(","), 1):
            on = [h for h, a in enumerate(alleles, 1) if a == str(i)]
            c = small(seq, int(f[1]), f[3].upper(), alt) if on else None
            if c:
                haps = ["*"] if len(on) == len(alleles) else on if "|" in gt else None
                out.append(row(chrom, c, haps, len(on), "prediction_key", f"p{len(out)}"))
    return out


def cut(rows, size):
    """[start, end) windows that together hold every row, cut only in empty stretches."""
    out = []
    for s, e in sorted((r["variant"]["start"], r["variant"]["end"]) for r in rows):
        if out and (s <= out[-1][1] + 2 * EDGE or e - out[-1][0] <= WINDOW):
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [(max(0, s - EDGE), min(size, e + EDGE)) for s, e in out]


# ---- matching constants ----

def matched(chrom, seq, truth, calls, mask, sd):
    """Counts of one person and arm under match.py's present constants, in and outside segmental duplications."""
    n = collections.Counter()
    spans = cut(truth + calls, len(seq))
    put = {"unit_key": collections.defaultdict(list), "prediction_key": collections.defaultdict(list)}
    for r in truth + calls:
        k = next(i for i, (a, b) in enumerate(spans) if a <= r["variant"]["start"] and r["variant"]["end"] <= b)
        put["unit_key" if "unit_key" in r else "prediction_key"][k].append(r)
    at = {r.get("unit_key") or r["prediction_key"]: r["variant"]["start"] for r in truth + calls}
    for k, (a, b) in enumerate(spans):
        w = match.Window({"copy_key": chrom, "contig": chrom, "start": a, "strand": "+", "sequence": seq[a:b],
                          "blocks": [[0, 0, b - a]]})
        for m in match.match_window({chrom: w}, put["unit_key"][k], put["prediction_key"][k], mask):
            place = "sd" if realistic.inside(chrom, at[(m["truth_keys"] or m["prediction_keys"])[0]], sd) else "other"
            n[place, m["class"]] += 1
    return n


def constants(ref_fa, chrom, people):
    """People: [(truth prefix, segdup BED or None, {arm: calls VCF})]. One constant is changed at a time."""
    seq = dict(realistic.read_fasta(ref_fa))[chrom]
    data, repeats = [], 0
    for prefix, segdups, arms in people:
        mask = realistic.intersect(*(realistic.read_bed(f"{prefix}_{h}.bed", chrom) for h in (1, 2)))
        truth, again = read_truth(prefix, chrom, seq, mask)
        repeats += again
        sd = realistic.read_bed(segdups, chrom) if segdups else []
        data.append((truth, mask, sd, {a: read_calls(p, chrom, seq) for a, p in arms.items()}))
    base = {k: getattr(match, k) for k in GRID}
    out = {"people": len(people), "truth_units": sum(len(t) for t, *_ in data),
           "truth_records_repeated_on_a_haplotype": repeats, "base": base, "settings": []}
    for name, value in [(None, None)] + [(k, v) for k, vs in GRID.items() for v in vs if v != base[k]]:
        if name:
            setattr(match, name, value)
        try:
            begun, arms = time.time(), collections.defaultdict(collections.Counter)
            for truth, mask, sd, calls in data:
                for a, rows in calls.items():
                    arms[a] += matched(chrom, seq, truth, rows, mask, sd)
        finally:
            for k, v in base.items():
                setattr(match, k, v)
        table = {a: {p: {c: v for (q, c), v in sorted(n.items()) if q == p} for p in ("sd", "other")}
                 for a, n in sorted(arms.items())}
        out["settings"].append({**base, **({name: value} if name else {}), "changed": name,
                                "seconds": round(time.time() - begun, 1), "arms": table})
    out["choice"] = {k: choose(out, k) for k in GRID}
    return out


def tally(setting, test):
    return sum(v for arm in setting["arms"].values() for part in arm.values() for c, v in part.items() if test(c))


def choose(out, name):
    """The rule of FRONTIER_GENE_SCORING.md for one matching constant, or None if no tried value meets it."""
    rows = {s[name]: s for s in out["settings"] if s["changed"] in (None, name)}
    units = out["truth_units"] * max(1, len(out["settings"][0]["arms"]))
    if name == "CLUSTER_GAP":
        found = {v: tally(s, lambda c: c in match.FOUND) for v, s in rows.items()}
        return next(v for v in sorted(found) if found[v] >= max(found.values()) - 0.001 * units)
    if name == "MAX_ITEMS":
        return next((v for v in sorted(rows) if tally(rows[v], lambda c: c == "missed.search_limit") <= 0.005 * units), None)

    def ahead(s):   # which arm makes more false calls
        n = [sum(part.get("false_call", 0) for part in arm.values()) for _, arm in sorted(s["arms"].items())]
        return [(x > y) - (x < y) for i, x in enumerate(n) for y in n[i + 1:]]
    return out["base"][name] if len({tuple(ahead(s)) for s in rows.values()}) == 1 else None


# ---- number of families ----

def study(donors, n, events, shrink, rng):
    """One simulated study: n families drawn from real donors, each with K events (its own number if None)."""
    values = {}
    for i in range(n):
        d = rng.choice(donors)
        (x, m), (y, _) = d["a"], d["b"]
        p, q, k = x / m, x / m + shrink * (y - x) / m, events or m
        values[i] = (sum(rng.random() < q for _ in range(k)) - sum(rng.random() < p for _ in range(k))) / k
    return values


def families(donors, events=(None,), shrink=0.5, margin=0.01, studies=2000, reps=1000, seed=20261223, sizes=FAMILIES):
    match.must(all(d["a"][1] == d["b"][1] > 0 for d in donors), "both arms need the same events, at least one")
    match.must(len({d["family"] for d in donors}) == len(donors), "give one donor per family")
    true = shrink * sum((d["b"][0] - d["a"][0]) / d["a"][1] for d in donors) / len(donors)
    out, rng = {"donors": len(donors), "true_mean": true, "margin": margin, "shrink": shrink, "studies": studies,
                "reps": reps, "seed": seed, "cells": []}, random.Random(seed)
    for k in events:
        for n in sizes:
            hold = clear = 0
            for i in range(studies):
                r = score.cluster_mean(study(donors, n, k, shrink, rng), range(n), seed + i, reps, 0.05, 1, bound=1)
                hold += r["low"] <= true <= r["high"]
                clear += r["low"] > margin
            out["cells"].append({"events": k, "families": n, "coverage": hold / studies, "power": clear / studies})
    out["choice"] = {str(k): next((n for n in sizes if all(
        c["coverage"] >= 0.93 for c in out["cells"] if c["events"] == k and c["families"] >= n) and next(
        c["power"] for c in out["cells"] if c["events"] == k and c["families"] == n) >= 0.8), None) for k in events}
    return out


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("constants")
    c.add_argument("ref_fa"), c.add_argument("chrom"), c.add_argument("out")
    c.add_argument("--person", nargs="+", action="append", required=True)
    f = sub.add_parser("families")
    f.add_argument("donors"), f.add_argument("out")
    f.add_argument("--events", type=int, nargs="*", default=[])
    for name, kind, default in (("shrink", float, 0.5), ("margin", float, 0.01), ("studies", int, 2000), ("reps", int, 1000)):
        f.add_argument("--" + name, type=kind, default=default)
    a = p.parse_args(argv)
    if a.cmd == "constants":
        res = constants(a.ref_fa, a.chrom, [(x[0], None if x[1] == "-" else x[1], dict(y.split("=", 1) for y in x[2:]))
                                            for x in a.person])
    else:
        res = families(json.load(open(a.donors)), [None, *a.events], a.shrink, a.margin, a.studies, a.reps)
    with open(a.out, "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
