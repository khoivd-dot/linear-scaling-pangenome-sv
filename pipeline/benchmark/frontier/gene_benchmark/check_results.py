#!/usr/bin/env python3
"""Gene benchmark B06: recheck a scored report without using the scorer's code.

    check_results.py BUNDLE.json REPORT.json LEDGER.jsonl

Reads the sealed inputs again, tests every ledger row against them with its own sequence code, recounts the
headline numbers with exact fractions and compares them with the report. Prints one line per problem and exits 1
if there is any. Nothing here imports match.py or score.py, so one bug cannot hide in both.
Not rechecked: bootstrap intervals, SV matches made under the tolerant rule, the choice between equal placements.
"""
import collections
import hashlib
import json
import sys
from fractions import Fraction

FOUND = {"correct_copy", "wrong_copy", "over_placed", "placement_unverified", "unassigned", "detected"}
ECHO = {"false_positive", "positive_unverified"}   # rows that repeat a claim another row already accounts for

PAIRS = ("smn.phase", "cyp2d6.structure", "cyp2d6.diplotype")   # two haplotypes in no order


def haplotype(win, variants):
    """The window's sequence with variants applied base by base, or None if two of them touch the same base."""
    cell, before = list(win["sequence"].upper()), [""] * (len(win["sequence"]) + 1)
    done = set()
    for v in variants:
        ref, alt, at = v["ref"], v["alt"], v["start"] - win["start"]
        while ref and alt and ref[0] == alt[0]:
            ref, alt, at = ref[1:], alt[1:], at + 1
        while ref and alt and ref[-1] == alt[-1]:
            ref, alt = ref[:-1], alt[:-1]
        touch = set(range(at, at + len(ref))) or {(at, "ins")}
        if touch & done or "".join(cell[at:at + len(ref)]) != ref:
            return None
        done |= touch
        for i in range(at, at + len(ref)):
            cell[i] = ""
        if ref:
            cell[at] = alt
        else:
            before[at] = alt
    return "".join(x for pair in zip(before, cell + [""]) for x in pair)


def window_of(bundle, v):
    for w in bundle["windows"]:
        if w["contig"] == v["contig"] and w["start"] <= v["start"] and v["end"] <= w["start"] + len(w["sequence"]):
            return w
    return None


def check(bundle, report, ledger):
    bad = []
    p, rep = bundle["protocol"], bundle["protocol"]["replicate"]
    body = json.dumps(bundle, sort_keys=True, separators=(",", ":")).encode()
    if hashlib.sha256(body).hexdigest() != report["bundle_sha256"]:
        bad.append("the report was made from other inputs (bundle digest differs)")
    who = {c["specimen_key"]: c for c in bundle["cohort"] if c["partition"] == p["partition"]}
    ref = {(r["endpoint"], r["specimen_key"], r["unit_key"]): r for r in bundle["reference"]}
    pred = {(r["endpoint"], r["arm"], r["specimen_key"], r["prediction_key"]): r for r in bundle["prediction"]
            if r["replicate"] == rep}
    status = {(r["endpoint"], r["arm"], r["specimen_key"]): r["status"] for r in bundle["execution"] if r["replicate"] == rep}
    event = {e for e in p["plan"] if e.endswith("variant") or e.endswith(".sv")}

    # every unit once per arm, every positive call once
    units, calls = collections.Counter(), collections.Counter()
    for r in ledger:
        cell = (r["endpoint"], r["arm"], r["specimen_key"])
        units.update((*cell, t) for t in r["truth_keys"])
        if r["class"] not in ECHO:
            calls.update({(*cell, k): 1 for k in r["prediction_keys"]})
    want = {(e, a, s, u) for e, s, u in ref if e in event for a in p["plan"][e]}
    if set(units) != want or set(units.values()) - {1}:
        bad.append(f"ledger does not hold each reference unit once per arm ({len(want ^ set(units))} differ)")
    made = {k for k, r in pred.items() if k[0] in event and r["value"] == "present"}
    inside = {k for k in made if window_of(bundle, pred[k]["variant"])}
    if inside != set(calls):
        bad.append(f"{len(inside ^ set(calls))} positive calls are missing from the ledger or unknown to the inputs")

    # each verdict against the sequences
    shared = collections.defaultdict(set)
    for r in ledger:
        if r["truth_keys"] and r["prediction_keys"]:
            shared[(r["endpoint"], r["arm"], r["specimen_key"], tuple(r["prediction_keys"]))] |= set(r["truth_keys"])
    over = {(r["endpoint"], r["arm"], r["specimen_key"]) for r in ledger if r["class"] == "false_call"}
    present = collections.defaultdict(list)
    for (e, a, s, _), x in pred.items():
        if x["value"] == "present" and e in event:
            present[(e, a, s)].append(x)
    for r in ledger:
        cell, cls = (r["endpoint"], r["arm"], r["specimen_key"]), r["class"]
        name = f"{r['endpoint']} {r['arm']} {r['event_group']}"
        if any((*cell, k) not in pred for k in r["prediction_keys"]):
            bad.append(f"{name}: names a prediction that is not in the inputs")
            continue
        ps = [pred[(*cell, k)] for k in r["prediction_keys"]]
        copies = {x["copy_key"] for x in ps}
        if not r["truth_keys"]:
            if cls == "false_call":
                for x in ps:
                    w = window_of(bundle, x["variant"])
                    twins = [t for (e, s, _), t in ref.items() if (e, s) == (cell[0], cell[2]) and t["value"] == "present"
                             and t["copy_key"] == x["copy_key"] and window_of(bundle, t["variant"]) is w]
                    if any(haplotype(w, [t["variant"]]) == haplotype(w, [x["variant"]]) for t in twins):
                        bad.append(f"{name}: called false but the reference has it")
            continue
        t = ref[(cell[0], cell[2], r["truth_keys"][0])]
        if status[cell] != "called" and cls.split(".")[-1] != status[cell] and t["value"]:
            bad.append(f"{name}: class {cls} from an arm that is {status[cell]}")
        if (t["value"] == "present") != (cls in FOUND or cls.startswith("missed.")):
            bad.append(f"{name}: class {cls} does not fit a reference value of {t['value']}")
            continue
        if t["value"] != "present":
            continue
        w = window_of(bundle, t["variant"])
        if cls in FOUND:
            fits = {"correct_copy": copies == {t["copy_key"]}, "over_placed": copies == {t["copy_key"]} and (cell in over or any(
                        "also_on_a_gene_without_position" in (x["qc_flags"] or ()) for x in ps)),
                    "wrong_copy": len(copies) == 1 and not copies & {None, t["copy_key"]},
                    "placement_unverified": len(copies) == 1 and not copies & {None, t["copy_key"]},
                    "unassigned": copies == {None}, "detected": t["copy_key"] is None}[cls]
            if not fits:
                bad.append(f"{name}: class {cls} does not fit claimed copies {sorted(map(str, copies))}")
            if r["equivalence_rule"] != "sv_tolerant" and all(window_of(bundle, x["variant"]) is w for x in ps):
                group = [ref[(cell[0], cell[2], u)]["variant"] for u in shared[(*cell, tuple(r["prediction_keys"]))]]
                one = {haplotype(w, [x["variant"]]) for x in ps}   # records merged as repeats spell the same thing
                got = one if len(one) == 1 else {haplotype(w, [x["variant"] for x in ps])}
                if got != {haplotype(w, group)}:
                    bad.append(f"{name}: matched records do not spell the reference haplotype")
        elif cls != "missed.conflict":
            target = haplotype(w, [t["variant"]])
            if any(x["copy_key"] == t["copy_key"] and window_of(bundle, x["variant"]) is w
                   and haplotype(w, [x["variant"]]) == target for x in present[cell]):
                bad.append(f"{name}: counted as missed but a call spells it on the right copy")

    # headline numbers
    def same(name, ours, theirs):
        if (ours is None) != (theirs is None) or ours is not None and abs(float(ours) - theirs) > 1e-12:
            bad.append(f"{name}: recount gives {ours if ours is None else float(ours)}, report says {theirs}")

    def frac(a, b):
        return Fraction(a, b) if b else None

    for e in p["plan"]:
        out = report["endpoints"][e]
        good = {}   # (arm, specimen, unit) -> correct
        for a in p["plan"][e]:
            if e in event:
                rows = [r for r in ledger if (r["endpoint"], r["arm"]) == (e, a)]
                pos = [r for r in rows if r["truth_keys"] and ref[(e, r["specimen_key"], r["truth_keys"][0])]["value"] == "present"]
                own = [r for r in pos if ref[(e, r["specimen_key"], r["truth_keys"][0])]["copy_key"]]
                n = collections.Counter(r["class"] for r in own)
                good.update({(a, r["specimen_key"], r["truth_keys"][0]): r["class"] == "correct_copy" for r in own})
                arm = out["arms"][a]
                same(f"{e} {a} detection", frac(sum(r["class"] in FOUND for r in pos), len(pos)), arm["detection"]["value"])
                same(f"{e} {a} copy-correct", frac(n["correct_copy"], len(own)), arm["copy_correct"]["value"])
                same(f"{e} {a} copy-correct, lenient", frac(n["correct_copy"] + n["over_placed"], len(own)),
                     arm["copy_correct_lenient"]["value"])
                same(f"{e} {a} wrong copy", frac(n["wrong_copy"], len(own)), arm["wrong_copy"]["value"])
                same(f"{e} {a} false calls", sum(r["class"] == "false_call" for r in rows), arm["false_calls"]["calls"])
                if collections.Counter(r["class"] for r in rows) != collections.Counter(arm["classes"]):
                    bad.append(f"{e} {a}: class counts differ from the ledger")
            else:
                pair = e in PAIRS
                for (f, s, _), t in ref.items():
                    if f == e and t["resolution"] == "resolved":
                        x = [r for k, r in pred.items() if k[:3] == (e, a, s) and r["status"] == "called"]
                        good[(a, s, None)] = len(x) == 1 and x[0]["resolution"] == "resolved" and (
                            x[0]["value"] in (t["value"], t["value"][::-1]) if pair else x[0]["value"] == t["value"])
                if "dosage" not in e:
                    mine = [v for (arm, _, _), v in good.items() if arm == a]
                    same(f"{e} {a} exact", frac(sum(mine), len(mine)), out["arms"][a]["exact"]["value"])
        if not set(p["contrast"]) <= set(p["plan"][e]) or "dosage" in e:
            continue
        x, y = p["contrast"]
        pairs = collections.Counter((v, good[(y, s, u)]) for (a, s, u), v in good.items() if a == x)
        table = out["contrast"]["paired"] if e in event else out["paired"]
        for k, label in (((True, True), "both_correct"), ((True, False), f"{x}_only"), ((False, True), f"{y}_only"),
                         ((False, False), "neither_correct")):
            same(f"{e} paired {label}", pairs[k], table.get(label, 0))
        if e in event:
            gain = []
            for s in who:
                units_ = [u for a, q, u in good if a == x and q == s]
                if units_:
                    gain.append(sum(Fraction(good[(x, s, u)] - good[(y, s, u)], len(units_)) for u in units_))
            same(f"{e} effect", sum(gain) / len(gain) if gain else None, out["contrast"]["effect"]["estimate"])
            same(f"{e} donors with an event", len(gain), out["contrast"]["effect"]["donors"])
    return bad


def main(argv=None):
    a = sys.argv[1:] if argv is None else argv
    if len(a) != 3:
        sys.exit(__doc__)
    bundle, report = (json.load(open(f)) for f in a[:2])
    bad = check(bundle, report, [json.loads(line) for line in open(a[2])])
    print("\n".join(bad) or "OK: ledger, counts and paired estimates agree with the sealed inputs")
    return bool(bad)


if __name__ == "__main__":
    sys.exit(main())
