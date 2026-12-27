#!/usr/bin/env python3
"""One file from the two that region_cut.py's step leads to (docs/frontier/FRONTIER_DUPLICATED_REGIONS_JOINED.md, which has the rules).

    region_joined.py join REF.fa UNCUT.vcf CUT.vcf ASIDE.vcf OUT.vcf
        UNCUT.vcf and CUT.vcf are PanGenie's genotypes of one person on the two panels of `region_cut.py compare`, ASIDE.vcf is its
        cutBASES.aside.vcf. OUT.vcf has CUT.vcf's genotypes without the small changes on a chromosome that lacks the stretch, and the
        calls set aside with the genotype of UNCUT.vcf. INFO says what was done: JOINED at a changed genotype, UNDER at one that
        contradicts a call and stays. A call set aside that is below the quality has the filter LowGQ and acts on nothing.
        REF.fa: the reference in the VCF's coordinates, or the window that region_calls.py reads.
    region_joined.py region WORK SEGDUPS.bed OUT.json --panel ARM=ASIDE.vcf... [--jobs N]
        All people of a region. ARM is cut10000 or mc_cut10000. Writes WORK/geno/PERSON_ARM_joined.vcf, the changed genotypes alone, for
        `region_calls.py score`. OUT.json: what the step did, what of it the truth confirms, and the changes of 1 kb and more. Totals only.
    region_joined.py verdict OUT.json --regions region_cut_regions.json --region REGION=OUT.json... --cut10000 TABLE.tsv...
                     --mc_cut10000 TABLE.tsv... --cut10000_joined TABLE.tsv... --mc_cut10000_joined TABLE.tsv... [--left-out REGION=REASON...]
        The rules' answer. The tables are those of `region_calls.py score`: the trial's for the two arms, and one more scoring run for each
        joined arm. A region where the step changes no genotype has no table of the joined arm and a difference of 0. Totals only.
"""
import argparse
import json
import os
import re
import statistics
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..")]
import realistic  # noqa: E402
import region_calls  # noqa: E402
import region_cut_score as rcs  # noqa: E402
import region_score  # noqa: E402
from gene_benchmark.match import one_to_one  # noqa: E402

UNCUT = {"cut10000": "pathwalk_exact", "mc_cut10000": "mc"}
JOINED = "_joined"
QUALITY = 10
LEAST = int(rcs.LEAST * region_calls.SV_RULE["pctsize"])
SIZES = ("1 to 10 kb", "over 10 kb")
HEADER = ('##FILTER=<ID=LowGQ,Description="Call set aside with a genotype quality below {q}: nothing under it was changed">\n'
          '##INFO=<ID=JOINED,Number=1,Type=Integer,Description="Genotype changed: number of chromosomes that lack this place">\n'
          '##INFO=<ID=UNDER,Number=1,Type=String,Description="Genotype kept under a call set aside: TWO (two different changes, one '
          'chromosome lacks the place) or LOW (the call is below the quality)">\n'
          '##INFO=<ID=ASIDE,Number=0,Type=Flag,Description="Call set aside, with the genotype of the uncut panel">\n')


# ---------------------------------------------------------------- the step
def rows(path):
    """(header lines, [fields]) of a genotype file of one person."""
    head, out = [], []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                head.append(line)
            else:
                out.append(line.rstrip("\n").split("\t"))
    return head, out


def sample(f):
    """{key: value} of the person's column."""
    return dict(zip(f[8].split(":"), f[9].split(":")))


def alleles(f):
    return [None if a == "." else int(a) for a in re.split(r"[|/]", sample(f)["GT"])]


def with_genotype(f, gt, info):
    f = list(f)
    keys, values = f[8].split(":"), f[9].split(":")
    values[keys.index("GT")] = gt
    f[9], f[7] = ":".join(values), info if f[7] in (".", "") else f"{f[7]};{info}"
    return f


def aside_events(R, start, aside):
    """[(the call's fields, its large changes)] of the calls that were set aside, in both spellings as in region_cut_score.py."""
    out = []
    for f in rows(aside)[1]:
        p, ref, alt = int(f[1]) - 1 - start, f[3].upper(), f[4].upper()
        if abs(len(ref) - len(alt)) >= LEAST:
            spelled = region_calls.spell(R, [(p, p + len(ref), alt)], Counter())
            out.append((f, region_calls.events(R, [[(p, ref, alt)], spelled], LEAST)))
    return out


def called(R, start, uncut, aside):
    """[(genotype quality, [[(number of the call in `aside`, event)] for each of the two chromosomes])] for every site of the uncut panel
    whose genotype has a call that was set aside. Each site is read by itself."""
    out = []
    for f in uncut:
        p, ref, alts, g = int(f[1]) - 1 - start, f[3].upper(), f[4].upper().split(","), alleles(f)
        if len(g) != 2 or None in g or not aside:
            continue
        found = {0: []}
        for k in set(g) - {0}:
            if max(len(ref), len(alts[k - 1])) < LEAST:
                found[k] = []
                continue
            here = region_calls.events(R, [region_calls.spell(R, [(p, p + len(ref), alts[k - 1])], Counter())], LEAST)
            found[k] = []
            for e in here:
                near = [(far, i) for i, (_, known) in enumerate(aside) for x in known for far in [region_calls.same_event(e, x)] if far is not None]
                if near:
                    found[k].append((min(near)[1], e))
        if any(found[k] for k in g):
            out.append((int(sample(f).get("GQ", 0)), [found[k] for k in g]))
    return out


def copies(sites, s, e):
    """How many chromosomes lack [s, e) by the one site that shows the most."""
    return max((sum(any(x.start <= s and e <= x.end for _, x in hap) for hap in haps) for _, haps in sites), default=0)


def change(start, cut, sites, least_quality=QUALITY):
    """The cut panel's records after the step, and what was done."""
    sure, weak = ([x for x in sites if (x[0] >= least_quality) == ok] for ok in (True, False))
    out, n = [], Counter()
    for f in cut:
        s, g = int(f[1]) - 1 - start, alleles(f)
        e, there = s + len(f[3]), [a for a in g if a]
        n_sure = copies(sure, s, e)
        if n_sure == 2:
            n["genotypes_removed"] += bool(there)   # 0/0 is no call either way
            f = with_genotype(f, "./.", "JOINED=2")
        elif n_sure == 1 and len(there) == 2 and there[0] == there[1]:
            n["genotypes_with_one_copy_less"] += 1
            f = with_genotype(f, f"0/{there[0]}", "JOINED=1")
        elif n_sure == 1 and len(there) == 2:
            n["genotypes_with_two_changes_kept"] += 1
            f = with_genotype(f, sample(f)["GT"], "UNDER=TWO")
        elif not n_sure and there and copies(weak, s, e):
            n["genotypes_kept_under_a_weak_call"] += 1
            f = with_genotype(f, sample(f)["GT"], "UNDER=LOW")
        out.append(f)
    return out, n


def added(aside, sites, least_quality=QUALITY):
    """The calls set aside as records, each with the genotype of the site that shows the most copies."""
    out = []
    for i, (f, _) in enumerate(aside):
        got = [(sum(any(j == i for j, _ in hap) for hap in haps), q) for q, haps in sites]
        n, q = max(got, default=(0, 0))
        if n:
            out.append(f[:5] + [".", "PASS" if q >= least_quality else "LowGQ", "ASIDE", "GT:GQ", f"{'0/1' if n == 1 else '1/1'}:{q}"])
    return out


def write(path, head, records, least_quality=QUALITY):
    with open(path, "w") as fh:
        fh.writelines(head[:-1] + [HEADER.format(q=least_quality), head[-1]])
        fh.writelines("\t".join(f) + "\n" for f in sorted(records, key=lambda f: int(f[1])))


def window(ref_fa, records):
    """(sequence, its start0): the window of region_calls.py, or the part of a reference in the VCF's coordinates that the records need."""
    from gene_benchmark.arms import read_fasta
    seqs = read_fasta(ref_fa)
    name = next(iter(seqs))
    m = re.fullmatch(r"GRCh38#0#[^:]+:(\d+)-\d+", name)
    if m:
        return seqs[name].upper(), int(m[1])
    if not records:
        return "", 0
    s = max(0, min(int(f[1]) - 1 for f in records) - 1000)
    return seqs[records[0][0]][s:max(int(f[1]) + len(f[3]) for f in records) + 1000].upper(), s


def join(ref_fa, uncut, cut, aside, out):
    (_, u), (head, c) = rows(uncut), rows(cut)
    R, start = window(ref_fa, u + c + rows(aside)[1])
    a = aside_events(R, start, aside)
    sites = called(R, start, u, a)
    records, n = change(start, c, sites)
    more = added(a, sites)
    write(out, head, records + more)
    return dict(n, calls_added=len(more))


# ---------------------------------------------------------------- one region, against the truth
def one_person(d, person, arm, aside):
    truth, bed = region_calls.truth_of(d, person)
    at = lambda a: os.path.join(d.work, "geno", f"{person}_{a}.vcf")  # noqa: E731
    if not os.path.exists(at(arm)):
        return None   # a run that failed has no calls, before and after
    head, cut = rows(at(arm))
    uncut = rows(at(UNCUT[arm]))[1] if os.path.exists(at(UNCUT[arm])) else []
    sites = called(d.R, d.start, uncut, aside)
    records, n = change(d.start, cut, sites)
    write(at(arm + JOINED), head, records)
    inside = lambda s, e: (realistic.inside(d.chrom, d.start + s, d.sd)  # noqa: E731
                           and any(a <= d.start + s and d.start + e <= b for _, a, b in bed))
    zone = lambda x: inside(x.start, x.end)  # noqa: E731
    # the calls set aside, once for every chromosome that has them
    true = region_calls.events(d.R, truth, LEAST)
    for ok, word in ((True, "used"), (False, "of_low_quality")):
        mine = [x for q, haps in sites if (q >= QUALITY) == ok for hap in haps for _, x in hap]
        hit = {j for _, j in one_to_one([(far, i, j) for i, x in enumerate(true) for j, y in enumerate(mine)
                                         for far in [region_calls.same_event(x, y)] if far is not None])}
        n[f"calls_{word}"] += len(mine)
        n[f"calls_{word}_that_can_be_judged"] += sum(map(zone, mine))
        n[f"calls_{word}_in_the_truth"] += sum(j in hit and zone(x) for j, x in enumerate(mine))
    # small changes that went, by exact match with the truth
    spelled = {a: [region_calls.spell(d.R, x, Counter()) for x in region_calls.chosen(at(a), d.start, Counter())] if os.path.exists(at(a)) else []
               for a in (UNCUT[arm], arm, arm + JOINED)}
    small = lambda haps: Counter(x for h in haps for x in h if max(len(x[1]), len(x[2])) < rcs.LEAST and inside(x[0], x[0] + len(x[1])))  # noqa: E731
    t, before, after = small(truth), small(spelled[arm]), small(spelled[arm + JOINED])
    right = sum((before & t).values()) - sum((after & t).values())
    n["small_calls_gone_right"] += right
    n["small_calls_gone_wrong"] += sum(before.values()) - sum(after.values()) - right
    # large changes: the cut panel with its second file, and the joined file
    ev = {a: region_calls.events(d.R, x, LEAST) for a, x in spelled.items()}
    n["calls_with_each_chromosome_read_whole"] += sum(any(region_calls.same_event(x, y) is not None for _, known in aside for y in known)
                                                      for x in ev[UNCUT[arm]])   # should be calls_used + calls_of_low_quality
    return n, true, ev, zone


def region(work, segdups, arms, jobs):
    d, out = region_calls.load(work, segdups, "truth/r"), {}
    for arm, path in arms.items():
        # the second file lies beside the calls set aside: what version B is counted with
        aside, second = aside_events(d.R, d.start, path), rcs.second_events(d.R, d.start, re.sub(r"\.aside\.vcf$", ".second.vcf", path), LEAST)
        known, total, large = [x for _, e in aside for x in e], Counter(), defaultdict(Counter)
        with ProcessPoolExecutor(jobs, mp_context=get_context("fork")) as pool:
            for got in pool.map(per_person, [d] * len(d.people), d.people, [arm] * len(d.people), [aside] * len(d.people),
                                [second] * len(d.people), [known] * len(d.people)):
                if got:
                    total.update(got[0])
                    for name, c in got[1].items():
                        large[name].update(c)
        keys = ("genotypes_removed", "genotypes_with_one_copy_less")
        out[arm] = {"genotypes_changed": sum(total[k] for k in keys), "done": dict(sorted(total.items())),
                    "large": {name: {size: {"all": c["truth", size, True] + c["truth", size, False], "matched": c["truth", size, True]}
                                     for size in SIZES} for name, c in large.items()}}
    return out


def per_person(d, person, arm, aside, second, known):
    got = one_person(d, person, arm, aside)
    if not got:
        return None
    n, true, ev, zone = got
    large = {"with the second file": rcs.with_second(ev[arm], ev[UNCUT[arm]], second),
             "joined": rcs.with_second(ev[arm + JOINED], ev[UNCUT[arm]], known)}
    return n, {name: rcs.matched(true, calls, zone) for name, calls in large.items()}


# ---------------------------------------------------------------- the rules
def judge(by):
    """Rule 1 on {region: {person: difference}}, from the numbers before they are rounded."""
    means, people = {r: statistics.mean(x.values()) for r, x in by.items()}, defaultdict(list)
    for r, x in by.items():
        for p, v in x.items():
            people[p].append(v - means[r])
    m, own = statistics.mean(means.values()), [statistics.mean(x) for x in people.values()]
    low, high = (m - statistics.mean(own) + e for e in (rcs.interval(own) if len(set(own)) > 1 else (own[0], own[0])))
    lost = sorted(r for r, v in means.items() if v < 0)
    return {"mean": round(m, 3), "interval_over_people": [round(low, 3), round(high, 3)], "by_region": {r: round(v, 2) for r, v in means.items()},
            "regions_that_lose": lost, "regions_that_lose_more_than_1_point": [r for r in lost if means[r] < -rcs.LOSS],
            "holds": m > 0 and low > 0 and all(v >= -rcs.LOSS for v in means.values())}


def verdict(listed, region_files, tables, left_out=None):
    must, left_out, done = region_score.must, left_out or {}, {}
    must(not set(region_files) & set(left_out) and set(region_files) | set(left_out) == set(listed), "every listed region needs its file or a reason")
    for r, path in region_files.items():
        with open(path) as fh:
            done[r] = json.load(fh)
    records = rcs.read(tables["cut10000"])[1]   # counted without any call, so they are the same in every table
    must(set(region_files) <= set(records), "a region has no table of cut10000")
    out = {"left_out": left_out, "arms": {}}
    for arm in UNCUT:
        name = arm + JOINED
        base, new = rcs.read(tables[arm])[0], rcs.read(tables[name])[0]
        first, strict, f, regions, small = {}, {}, {}, [], []
        for r in sorted(region_files):
            changed = done[r].get(arm, {}).get("genotypes_changed", 0)
            must((r in new) == bool(changed), f"{r}: a table of {name} is needed exactly where the step changes a genotype")
            must((r in base) == (arm in done[r]), f"{r}: a table of {arm} and a file of the step belong together")
            who = sorted(p for p, k in records[r].items() if k >= region_score.MIN_TRUTH)
            if len(who) < rcs.MIN_PEOPLE:
                small.append(r)
                continue
            regions.append(r)
            if not changed:   # or the cut panel is the uncut one there, so that there is nothing to join
                first[r] = strict[r] = dict.fromkeys(who, 0.0)
                f.update({r: {p: base[r][arm][p] for p in who}} if r in base else {})
                continue
            old = {p: base[r][arm][p] for p in who}
            f[r] = {p: new[r][name][p] for p in who}
            first[r] = rcs.differences(f[r], {p: new[r][arm][p] for p in who})
            less = {p: sum(old[p][:2]) - sum(f[r][p][:2]) for p in who}
            strict[r] = rcs.differences({p: (c[0], c[1] + max(0, less[p]), *c[2:]) for p, c in f[r].items()}, old)
        must(first, f"no region of {arm}")
        a, b = judge(first), judge(strict)
        total, large = Counter(), {}
        there = [r for r in regions if arm in done[r]]
        for r in there:
            total.update(done[r][arm]["done"])
            for kind, sizes in done[r][arm]["large"].items():
                for size, x in sizes.items():
                    large.setdefault(kind, {}).setdefault(size, Counter()).update(x)
        # the truth has as many on both sides, so the counts can be compared
        fewer = [s for s in SIZES if large["joined"][s]["matched"] < large["with the second file"][s]["matched"]]
        both = [x.pop("holds") for x in (a, b)]
        mean = lambda x: {r: round(statistics.mean(region_score.f1(*c) for c in v.values()), 2) for r, v in x.items()}  # noqa: E731
        out["arms"][name] = {"regions": len(regions), "fewer_than_5_people_who_count": small, "holds": all(both) and not fewer, "f1": mean(f),
                             "regions_with_a_changed_genotype": sorted(r for r in there if done[r][arm]["genotypes_changed"]),
                             "same_run": a, "with_records_gone_as_missed": b, "large_changes": large, "fewer_large_changes": fewer,
                             "done": dict(sorted(total.items())), "done_by_region": {r: done[r][arm]["done"] for r in there}}
    out["taken"] = out["arms"]["cut10000" + JOINED]["holds"]   # HPRC's panel is described only
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub, pair = ap.add_subparsers(dest="cmd", required=True), lambda x: x.split("=", 1)
    p = sub.add_parser("join")
    for x in ("ref", "uncut", "cut", "aside", "out"):
        p.add_argument(x)
    p = sub.add_parser("region"); p.add_argument("work"); p.add_argument("segdups"); p.add_argument("out")
    p.add_argument("--panel", nargs="+", required=True, type=pair); p.add_argument("--jobs", type=int, default=1)
    p = sub.add_parser("verdict"); p.add_argument("out"); p.add_argument("--regions", required=True)
    p.add_argument("--region", nargs="+", required=True, type=pair); p.add_argument("--left-out", nargs="+", default=[], type=pair)
    for a in UNCUT:
        p.add_argument("--" + a, nargs="+", required=True); p.add_argument("--" + a + JOINED, nargs="+", default=[])
    a = ap.parse_args(argv)
    if a.cmd == "join":
        print(json.dumps(join(a.ref, a.uncut, a.cut, a.aside, a.out)))
        return
    if a.cmd == "region":
        region_score.must({k for k, _ in a.panel} <= set(UNCUT), "a panel is cut10000 or mc_cut10000")
        got = region(a.work, a.segdups, dict(a.panel), a.jobs)
    else:
        with open(a.regions) as fh:
            listed = json.load(fh)["regions"]
        got = verdict(listed, dict(a.region), {x: getattr(a, x) for y in UNCUT for x in (y, y + JOINED)}, dict(a.left_out))
    with open(a.out, "w") as fh:
        json.dump(got, fh, indent=1)


if __name__ == "__main__":
    main()
