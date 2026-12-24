#!/usr/bin/env python3
"""Gene benchmark B06: small variants of a gene pair without saying which gene has them, and how much an arm could find.

    either_gene.py units REF_DIR OUT.json
    either_gene.py reach REF_DIR SOURCE.fa GENES.tsv OUT.json --build EXPORTS.json A_KEEP/exports.json [--build ...] [--jobs N]
    either_gene.py verdict REACH.json FAMILIES.json OUT.json

The rules are in docs/frontier/FRONTIER_GENE_SMN_DETECTION.md. The two genes are laid on each other. A change on both, or
on several copies, is one unit. A change that touches a base where GRCh38's two genes differ, or that has no place on both
genes, is left out for the reference and for every arm. Gene names in calls are ignored.

REF_DIR holds person_reference.py's windows_SMN, reference_SMN, masks_SMN and cohort (.jsonl). units writes the sorted
numbers of units per person and nothing else. reach also needs copies_SMN.jsonl ({"specimen_key", "sequence"}, one row
per assembled gene copy with its surroundings). It cuts the copies into read pairs without errors, runs the normal
readout on them for every arm, build and rule, and writes means over people. No real read is used, and no k-mer is
checked against the rest of the genome, in any arm. Both help an arm find more than it would find in real reads.
"""
import argparse
import collections
import concurrent.futures
import functools
import itertools
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from gene_benchmark import arms, copy_evidence, match, schema, score  # noqa: E402
from gene_benchmark.locus_pilot import FIXED, K, MOLECULES  # noqa: E402

READ, FRAGMENT, STEP = 150, 450, 20       # two reads of 150 bases from every 20th base: each copy is read 15 times
PAIRS = (("B", "A"), ("B", "A-keep"), ("B", "C"), ("D", "A"), ("A-keep", "A"))
LEAST_GAIN, LEAST_PEOPLE = 0.05, 5


def differing(wins):
    """{gene: its bases that differ from the other gene in GRCh38 or have no partner there}"""
    out = {}
    for x, y in (tuple(wins.values()), tuple(wins.values())[::-1]):
        at = {p: y.from_frame.get(x.to_frame.get(p)) for p in range(len(x.seq))}
        out[x.copy] = {p for p, q in at.items() if q is None or x.seq[p] != y.seq[q]}
    return out


def shared(wins, differ, v):
    """A variant as (start, ref, alt) on the first gene, or None when it is left out."""
    x, first = wins[match.locate(v, wins)], next(iter(wins.values()))
    e = match.trim(x, v)
    if any(p in differ[x.copy] for p in range(*match.span(x.seq, e))):
        return None
    if any(match.transfer(e, x, y) is None for y in wins.values()):
        return None
    return match.shifts(first.seq, match.transfer(e, x, first))[0]


def left_out(wins, differ, reference):
    return sum(r["value"] == "present" and shared(wins, differ, r["variant"]) is None for r in reference)


def written(first, row, change):
    """The row with its change on the first gene and no gene named."""
    s, ref, alt = change
    return dict(row, copy_key=None, copy_level="none", dose=None,
                variant=dict(row["variant"], contig=first.contig, start=first.start + s, end=first.start + s + len(ref),
                             ref=ref, alt=alt, strand="+"))


def units(wins, differ, reference):
    """One person's reference rows, joined over the genes. A change that is out of scope on one gene is so on both."""
    first, by = next(iter(wins.values())), collections.defaultdict(list)
    for r in reference:
        change = shared(wins, differ, r["variant"])
        if change:
            by[change].append(r)
    out = []
    for change, rs in sorted(by.items()):
        r = next((r for state in ("out_of_scope", "resolved", "partial", "unresolved") for r in rs if r["resolution"] == state))
        labels = sorted({h for x in rs if x["resolution"] == r["resolution"] for h in x["haplotypes"] or ()})
        out.append(written(first, dict(r, haplotypes=labels or None), change))
    return out


def open_on_both(wins, intervals):
    """The mask on the first gene, where the person's mask is open on both."""
    first, spans = next(iter(wins.values())), []
    both = set.intersection(*({w.to_frame[p - w.start] for c, a, z in intervals if c == w.contig
                               for p in range(max(a, w.start), min(z, w.end)) if p - w.start in w.to_frame}
                              for w in wins.values()))
    for p in sorted(first.from_frame[q] for q in both if q in first.from_frame):
        if spans and spans[-1][2] == first.start + p:
            spans[-1][2] += 1
        else:
            spans.append([first.contig, first.start + p, first.start + p + 1])
    return spans


def compare(wins, differ, reference, intervals, calls):
    """(units found, all units, claims by class, claims left out) of one person and arm. reference: units()."""
    first, said, left = next(iter(wins.values())), {}, 0
    for r in calls:
        if r["value"] == "present" and r["endpoint"] == reference_endpoint(r["locus"]):
            change = shared(wins, differ, r["variant"])
            left += change is None
            if change:   # the same change called on both genes is one claim
                said.setdefault(change, dict(written(first, r, change), prediction_key=repr(change), resolution="partial"))
    rows = match.match_window({first.copy: first}, reference, list(said.values()), intervals)
    truth = {r["unit_key"] for r in reference if r["value"] == "present"}
    found = {t for r in rows if r["class"] in match.FOUND for t in r["truth_keys"]}
    return found, truth, collections.Counter(r["class"] for r in rows if not r["truth_keys"]), left


def reference_endpoint(locus):
    return f"{locus.lower()}.small_variant"


def read_pairs(copies):
    """Error-free read pairs of one person's gene copies."""
    for i, s in enumerate(copies):
        for a in range(0, len(s) - FRAGMENT + 1, STEP):
            yield copy_evidence.Molecule(f"{i}.{a}", (s[a:a + READ], s[a + FRAGMENT - READ:a + FRAGMENT]))


def jsonl(path):
    with open(path) as fh:
        return [json.loads(x) for x in fh if x.strip()]


def people(ref_dir):
    """(windows, {person: (reference rows, mask)})"""
    part = {k: jsonl(os.path.join(ref_dir, f"{k}.jsonl")) for k in ("windows_SMN", "reference_SMN", "masks_SMN", "cohort")}
    (wins,), e = score.load_windows(part["windows_SMN"]).values(), reference_endpoint("SMN")
    out = {c["specimen_key"]: ([r for r in part["reference_SMN"] if (r["specimen_key"], r["endpoint"]) == (c["specimen_key"], e)],
                               [i for m in part["masks_SMN"] if (m["specimen_key"], m["endpoint"]) == (c["specimen_key"], e)
                                for i in m["intervals"]]) for c in part["cohort"]}
    return wins, out


def exports(source, build):
    """{arm: (export, covered)} of one graph build. build: the four arms' exports.json and that of A-keep."""
    out = {}
    for path, name in zip(build, (lambda a: a, lambda a: {"A": "A-keep"}[a])):
        bad, _, ex, cov = arms.matched(source, path)
        if bad:
            raise SystemExit(f"FATAL: the arms are not matched: {bad}")
        out.update({name(a): (ex[a], cov[a]) for a in ex})
    return out


def one_panel(job, source, genes_tsv, ref_dir):
    """{(build, arm, rule): {person: (found, truth, claims, left out)}} for one build, arm and k."""
    b, build, arm, k = job
    chrom, start, R, _ = arms.split_source(arms.read_fasta(source))
    genes, (ex, cov) = arms.read_genes(genes_tsv, chrom, start, len(R)), exports(source, build)[arm]
    wins, who = people(ref_dir)
    differ, copies = differing(wins), collections.defaultdict(list)
    for r in jsonl(os.path.join(ref_dir, "copies_SMN.jsonl")):
        copies[r["specimen_key"]].append(r["sequence"].upper())
    match.must(set(copies) == set(who), "every person needs gene copies, and every copy a person")
    # Left out of the normal call: controls and convertible bases, which only serve copy numbers and gene names.
    given = dict(name_flank=copy_evidence.NAMED_BY_FLANK.get(copy_evidence.locus_of(genes), 0))
    out, prepared = {}, None
    for m in MOLECULES:
        rule = copy_evidence.Rule(**FIXED, k=k, min_molecules=m)
        prepared = prepared or copy_evidence.prepare(R, genes, ex, rule, cov, **given)   # does not depend on min_molecules
        for s, (reference, mask) in who.items():
            row = dict(schema_version=schema.SCHEMA_VERSION, run_id="reach", specimen_key=s, arm=arm[0], replicate=b)
            calls = copy_evidence.readout(R, chrom, start, genes, ex, read_pairs(copies[s]), rule, row, cov, prepared=prepared, **given)[0]
            out.setdefault((b, arm, f"k{k}m{m}"), {})[s] = compare(wins, differ, units(wins, differ, reference), open_on_both(wins, mask), calls)
    return out


def summary(got):
    """Means over the people who have a unit. got: {(build, arm, rule): {person: compare()}}"""
    builds, rules = (sorted({x[i] for x in got}) for i in (0, 2))
    has = sorted(s for s, r in next(iter(got.values())).items() if r[1])
    match.must(has, "nobody has a unit")
    mean = lambda f: sum(map(f, has)) / len(has)  # noqa: E731
    res = {"people": len(next(iter(got.values()))), "people_with_a_unit": len(has), "builds": len(builds),
           "units": sum(len(next(iter(got.values()))[s][1]) for s in has), "arms": {}, "pairs": {}}
    for key, by in sorted(got.items()):
        b, arm, rule = key
        res["arms"].setdefault(arm, {}).setdefault(rule, {})[f"build{b}"] = {
            "found": mean(lambda s: len(by[s][0]) / len(by[s][1])), "units_found": sum(len(by[s][0]) for s in has),
            "other_claims": dict(sum((r[2] for r in by.values()), collections.Counter())), "claims_left_out": sum(r[3] for r in by.values())}
    for x, y in PAIRS:
        rows = {}
        for rule in rules:
            only = [[mean(lambda s: len(got[b, p, rule][s][0] - got[b, q, rule][s][0]) / len(got[b, p, rule][s][1])) for b in builds]
                    for p, q in ((x, y), (y, x))]
            rows[rule] = {"only_first": sum(only[0]) / len(builds), "only_second": sum(only[1]) / len(builds)}
        best = max(rows, key=lambda r: rows[r]["only_first"])
        res["pairs"][f"{x} against {y}"] = {"rules": rows, "best_rule": best, "largest_only_first": rows[best]["only_first"]}
    return res


def verdict(reach, families):
    """The written stop rule. families: calibrate.py families with the units per person."""
    largest = max(families["smallest_detectable_gain"], key=lambda x: x["families"])
    need = max(LEAST_GAIN, 1.0 if largest["gain"] is None else largest["gain"])   # None: above every gain that was tried
    most = {y: reach["pairs"][f"B against {y}"]["largest_only_first"] for y in ("A", "A-keep")}
    few = reach["people_with_a_unit"] < LEAST_PEOPLE
    return {"schema_version": schema.SCHEMA_VERSION, "families": largest["families"], "needed": need, "largest_only_B": most,
            "result": "too_few_people" if few else "possible" if min(most.values()) >= need - 1e-9 else "stop"}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    u = sub.add_parser("units"); u.add_argument("ref_dir"); u.add_argument("out")
    r = sub.add_parser("reach")
    for name in ("ref_dir", "source", "genes", "out"):
        r.add_argument(name)
    r.add_argument("--build", nargs=2, action="append", required=True)
    r.add_argument("--jobs", type=int)
    d = sub.add_parser("verdict")
    for name in ("reach", "families", "out"):
        d.add_argument(name)
    a = p.parse_args(argv)
    if a.cmd == "units":
        wins, who = people(a.ref_dir)
        differ = differing(wins)
        res = sorted(sum(r["value"] == "present" for r in units(wins, differ, ref)) for ref, _ in who.values())
    elif a.cmd == "verdict":
        with open(a.reach) as fh, open(a.families) as fh2:
            res = verdict(json.load(fh), json.load(fh2))
    else:
        names = ("A", "A-keep", "B", "C", "D")
        jobs = [(b, build, arm, k) for (b, build), arm, k in itertools.product(enumerate(a.build, 1), names, K)]
        jobs.sort(key=lambda j: j[2] != "A-keep")   # the export that was never read goes first, so a fault shows early
        got = {}
        with concurrent.futures.ProcessPoolExecutor(a.jobs) as pool:
            for part in pool.map(functools.partial(one_panel, source=a.source, genes_tsv=a.genes, ref_dir=a.ref_dir), jobs):
                got.update(part)
        wins, who = people(a.ref_dir)
        res = {"schema_version": schema.SCHEMA_VERSION, "real_reads_used": False, "reference_changes_left_out":
               sum(left_out(wins, differing(wins), ref) for ref, _ in who.values()), **summary(got)}
    with open(a.out, "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
