"""Totals of the SMN main run, by the rules of FRONTIER_SMN_LONG_READS_ALONE.md. Written before any of its calls was
compared with an assembly.

    smn_long_reads_result.py --people people.jsonl --windows windows_SMN.jsonl DIR...

DIR is what the machine left of one person: person.txt, exit, identity.json, keep.json, name.json, calls.tsv and the
readings at30, at15 and plain. The program prints totals over all people and nothing about one person.
"""
import argparse
import csv
import json
import random
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gene_benchmark import match, person_reference, score  # noqa: E402
from gene_benchmark.smn_long_reads import SMN, compare  # noqa: E402

SHARES = ("right gene", "wrong gene", "missed", "cannot tell")
CLASSES = {"correct_copy": "right gene", "wrong_copy": "wrong gene", "over_placed": "wrong gene",
           **dict.fromkeys(("missed.absent", "missed.no_record", "missed.unphased", "missed.conflict",
                            "missed.search_limit"), "missed"),
           **dict.fromkeys(("unassigned", "placement_unverified", "missed.no_call", "missed.unsupported",
                            "missed.failed"), "cannot tell")}
UNKNOWN = ("detected", "out_of_scope", "unresolved", "positive_unverified")     # the reference doesn't know the gene
READINGS = {".": "all molecules", "at30": "thinned to 30x", "at15": "thinned to 15x",
            "plain": "ordinary mapping, no names"}
ENOUGH, RUN = 20, 4      # people with a usable run for a result; equal bases in a row that make a run


def in_run(seq, change):
    """True if an insertion or deletion only makes a run of one base longer or shorter."""
    start, ref, alt = match.shifts(seq, change)[0]
    base = (ref + alt)[0]
    if set(ref + alt) != {base} or ref and alt:
        return False
    return seq[start:start + RUN] == base * RUN          # shifts() puts the change at the run's first base


def method_copies(d):
    """{gene: copies} from the reads alone: the depth over both genes, split by the names of the molecules."""
    total = json.loads((d / "keep.json").read_text())["copies_by_depth"]
    named = json.loads((d / "name.json").read_text())["parts_named"]
    n = {g: named.get(g, 0) for g in SMN["genes"]}
    return {g: round(total * n[g] / max(1, sum(n.values()))) for g in n}


def one_person(person, d, reading, windows):
    """Counts for one reading of one person. Without an answer the method can't tell any of the person's changes."""
    path = d / reading / "calls.tsv"
    answered = (d / "exit").read_text().strip() == "0" and path.exists()
    calls = list(csv.DictReader(open(path), delimiter="\t")) if answered else []
    wins = {w["copy_key"]: match.Window(w) for w in windows}
    truth = {r["unit_key"]: r for r in person_reference.rows("SMN", "person", person, windows, "result")[0]}
    has = Counter(c[1] for c in person["copies"])
    copies = method_copies(d) if answered and reading == "." else {}
    out = {"share": Counter(), "kind": Counter(), "genes": Counter(), "false": Counter(), "distinct": set(),
           "carriers": Counter(), "aside": Counter(), "answered": answered,
           "mask": sum(e - s for g in person["mask"].values() for s, e in g)}
    if copies:
        out["copies"] = [copies[g] == has[g] for g in SMN["genes"]]
    for r in compare(person, calls, windows):
        out["false"][r["kind"]] += r["class"] == "false_call"
        if r["truth_keys"] and r["class"] in UNKNOWN:
            out["aside"][r["class"]] += 1
        if not r["truth_keys"] or r["class"] in UNKNOWN:
            continue
        what = CLASSES[r["class"]] if answered else "cannot tell"  # any other class stops the program
        unit = truth[r["truth_keys"][0]]
        gene, kind = unit["copy_key"], r["kind"]
        change = match.trim(wins[gene], unit["variant"])
        if kind == "indel":
            kind += ", run of one base" if in_run(wins[gene].seq, change) else ", elsewhere"
        out["share"][what] += 1
        out["kind"][kind, what] += 1
        out["genes"]["3 or more copies of the gene" if has[gene] > 2 else "1 or 2 copies of the gene", what] += 1
        out["distinct"].add((gene, *match.shifts(wins[gene].seq, change)[0]))
        if copies and what == "right gene" and unit["dose"]:
            call = calls[int(r["prediction_keys"][0].split(".")[1])]
            carry = round(int(call["molecules"]) / int(call["molecules_here"]) * copies[gene])
            out["carriers"]["right" if max(1, carry) == unit["dose"] else "other"] += 1
    return out


def mean_share(people, what):
    """Mean over people with a checkable change, and its 95% interval by drawing people again, in percent."""
    x = [p["share"][what] / sum(p["share"].values()) for p in people if p["share"]]
    rng = random.Random(1)
    drawn = sorted(sum(rng.choices(x, k=len(x))) / len(x) for _ in range(10000))
    return [round(100 * v, 1) for v in (sum(x) / len(x), drawn[250], drawn[9749])]


def table(people, name):
    """{group: {share: count}} over all people."""
    n, out = sum((p[name] for p in people), Counter()), {}
    for (group, what), k in sorted(n.items()):
        out.setdefault(group, dict.fromkeys(SHARES, 0))[what] = k
    return out


def reading_totals(people):
    share = sum((p["share"] for p in people), Counter())
    false = sum((p["false"] for p in people), Counter())
    said = [p for p in people if p["answered"]]          # nobody else can have a false call
    clean = sum(p["share"]["right gene"] == sum(p["share"].values()) and not sum(p["false"].values())
                for p in people if p["share"])
    return {"changes": {s: share[s] for s in SHARES},
            "different_changes": len(set().union(*(p["distinct"] for p in people))),
            "mean_over_people_percent": {s: mean_share(people, s) for s in SHARES},
            "people_without_a_checkable_change": sum(not p["share"] for p in people),
            "false_calls": {k: false[k] for k in ("one base", "indel")},
            "people_with_an_answer": len(said),
            "false_calls_per_person_with_an_answer": round(sum(false.values()) / max(1, len(said)), 3),
            "false_calls_per_10_kb": round(sum(false.values()) / max(1, sum(p["mask"] for p in said)) * 1e4, 4),
            "people_with_every_change_right_and_no_false_call": clean,
            "by_kind": table(people, "kind"), "by_copies": table(people, "genes")}


def result(dirs, people, windows):
    """Everything that is published."""
    runs = [r for d in dirs for r in json.loads((d / "identity.json").read_text()).values()]
    who = {d: people[(d / "person.txt").read_text().strip()] for d in dirs}
    usable = [d for d in dirs if not (d / "no_usable_run").exists()]
    n = {x: [one_person(who[d], d, x, windows) for d in dirs] for x in READINGS}
    keep = [i for i, d in enumerate(dirs) if d in usable]
    main = [n["."][i] for i in keep]
    counted = [x for p in main for x in p.get("copies", [])]
    said = [p for p in main if p["answered"]]
    carriers = sum((p["carriers"] for p in main), Counter())
    absent, aside = Counter(), sum((p["aside"] for p in main), Counter())
    for d in usable:
        if (d / "name.json").exists():
            named = json.loads((d / "name.json").read_text())["parts_named"]
            lacks = set(SMN["genes"]) - {c[1] for c in who[d]["copies"]}
            absent.update({"wrong": sum(named.get(g, 0) for g in lacks),
                           "named": sum(named.get(g, 0) for g in SMN["genes"]) if lacks else 0})
    return {"people": len(dirs), "runs": len(runs), "runs_left_out": sum(not r["usable"] for r in runs),
            "people_without_a_usable_run": len(dirs) - len(usable),
            "people_with_a_run_but_no_answer": len(main) - len(said),
            "called": "result" if len(usable) >= ENOUGH else "pilot",
            "readings": {READINGS[x]: reading_totals([n[x][i] for i in keep]) for x in READINGS},
            "with_people_without_a_usable_run_as_cannot_tell": {s: mean_share(n["."], s) for s in SHARES},
            "gene_copy_numbers_that_agree_with_the_assembly": {"agree": sum(counted), "of": len(counted)},
            "changes_set_aside_because_the_reference_does_not_settle_them": {
                c: aside[c] if aside[c] > 4 else "fewer than 5" for c in UNKNOWN},
            "number_of_copies_with_the_change": {"right": carriers["right"], "other": carriers["other"]},
            "molecules_named_for_a_gene_the_person_lacks": dict(absent),
            "upper_limit_if_an_error_is_seen_in_nobody_percent": round(100 * score.exact_bounds(0, len(said))[1], 1)}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--people", type=Path, required=True)
    ap.add_argument("--windows", type=Path, required=True)
    ap.add_argument("dir", type=Path, nargs="+")
    a = ap.parse_args()
    people = {p["id"]: p for p in map(json.loads, open(a.people)) if p["locus"] == "SMN"}
    windows = [json.loads(line) for line in open(a.windows)]
    print(json.dumps(result(a.dir, people, windows), indent=1))


if __name__ == "__main__":
    main()
