#!/usr/bin/env python3
"""The parts of region_genotypes.sh that shell cannot do, its totals, and the choice between path-walk's two versions.

    region_genotypes.py candidates WORK
        WORK/words/REGION.cand.fa, the sequences whose 31-base words can recruit a read, and REGION.window.fa. For a region with
        panels that is GRCh38's window and every allele of every panel with 30 bases on each side; for one of others.bed the
        window alone.
    region_genotypes.py summary WORK RESULTS OUT.json     totals over people, with time and processor time. Names nobody.
    region_genotypes.py choose OUT.json TABLE.tsv...
        The rule of docs/frontier/FRONTIER_DUPLICATED_REGIONS_GENOTYPES.md: --exact becomes the path-walk arm, unless the defaults
        are more than MARGIN points better on average and better in at least MOST regions. The tables are those of region_calls.py score, one
        for each region.
    region_genotypes.py forecast OUT.json SUMMARY.json PANELS.json REGIONS.json [--random N1 N2 N3]
        What the main test needs: SUMMARY from `summary`, PANELS and REGIONS are docs/results/region_panels_development.json and
        region_people.json. --random: random regions of each group, in place of all that REGIONS names. An estimate: what a region costs is taken to grow with its length.
"""
import argparse
import csv
import glob
import json
import os
import statistics
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..")]
import realistic  # noqa: E402
from region_people import study  # noqa: E402
from region_score import MIN_TRUTH, f1  # noqa: E402

ARMS = ("standard", "standard_keep", "pathwalk", "pathwalk_exact", "mc")
DEFAULT, EXACT = "pathwalk", "pathwalk_exact"
REGIONS, MARGIN, MOST = 3, 0.5, 2
# for the forecast: processors of the two development machines, dollars for a processor-hour with its disk, and the hours that the
# machine of the crossing check held for one person's two assemblies (4 processors, 43 minutes, 20 people)
MACHINE, PANEL_MACHINE, DOLLARS, CROSSING = 8, 4, 0.07, 4 * 43 / 60 / 20


def candidates(work):
    import pysam
    words = os.path.join(work, "words")
    for r in sorted(os.listdir(os.path.join(work, "regions"))):
        here = os.path.join(work, "regions", r)
        with open(os.path.join(here, "region.fa")) as fh:
            chrom, _, span = fh.readline().strip().split("#")[-1].partition(":")
        a, b = map(int, span.split("-"))
        realistic.FLANKED = (chrom, a, b)
        realistic.candidates(os.path.join(here, "ref.fa"), os.path.join(words, r + ".cand.fa"),
                             [p for arm in os.environ.get("ARMS", " ".join(ARMS)).split() for p in [os.path.join(here, "panels", arm + ".vcf")]
                              if os.path.exists(p)])
        with pysam.FastaFile(os.path.join(here, "ref.fa")) as fa, open(os.path.join(words, r + ".window.fa"), "w") as out:
            out.write(f">region\n{fa.fetch(chrom, a, b)}\n")
    with pysam.FastaFile(os.path.join(work, "genome.fa")) as fa, open(os.path.join(work, "others.bed")) as fh:
        for chrom, a, b, name in map(str.split, fh):
            for kind in ("cand", "window"):
                with open(os.path.join(words, f"{name}.{kind}.fa"), "w") as out:
                    out.write(f">region\n{fa.fetch(chrom, int(a), int(b)).upper()}\n")


def load(path):
    with open(path) as fh:
        return json.load(fh)


def spread(values):
    return {"mean": round(statistics.mean(values), 4), "lowest": min(values), "highest": max(values)} if values else None


def scores(here, arm):
    """Test 2's own score of one region and panel, over its people."""
    failed = len(glob.glob(os.path.join(here, "geno", f"*_{arm}.failed")))
    ve = [load(p) for p in sorted(glob.glob(os.path.join(here, "score", f"*_{arm}.vcfeval.json")))]
    tr = [load(p) for p in sorted(glob.glob(os.path.join(here, "score", f"*_{arm}.truvari.json")))]
    out = {"people": len(ve), "failed": failed, "vcfeval_errors": sum("error" in x for x in ve)}
    for zone in ("sd", "other", "total"):
        out[f"f1_{zone}"] = spread([x[zone]["f1"] for x in ve if x.get(zone, {}).get("f1") is not None])
    for zone in ("sd", "other"):
        got = [x["all"]["genotype"][zone] for x in tr if zone in (x["all"].get("genotype") or {})]
        n = sum(g["tp_comp"] for g in got)
        out[f"genotypes_{zone}"] = {"matched_records": n, "agree": sum(g["gt_match"] for g in got), "share": round(sum(g["gt_match"] for g in got) / n, 4) if n else None}
    out["truth_records_sd"] = spread([x["sd"]["tp_base"] + x["sd"]["fn"] for x in ve if "sd" in x])
    out["callable_duplicated_bases"] = spread([x["callable_bp"]["sd"] for x in ve])
    return out


def costs(path):
    """Steps NAME[.REGION][.PERSON]: {name: {region or "": {runs, mean seconds, mean processor seconds, most memory}}}."""
    got = defaultdict(lambda: defaultdict(list))
    with open(path) as fh:
        for step, *took in csv.reader(fh, delimiter="\t"):
            kind, *rest = step.split(".")
            got[kind][rest[0] if rest and (kind == "index" or len(rest) > 1) else ""].append(tuple(map(int, took)))
    return {k: {r: {"runs": len(v), "seconds": round(statistics.mean(x[0] for x in v)), "processor_seconds": round(statistics.mean(x[1] for x in v)),
                    "most_mb": max(x[2] for x in v)} for r, v in by.items()} for k, by in got.items()}


def summary(work, results):
    regions = sorted(os.listdir(os.path.join(work, "regions")))
    reads = [load(p) for p in glob.glob(os.path.join(results, "reads_*.json"))]
    shared = defaultdict(list)
    for p in glob.glob(os.path.join(results, "shared_*.tsv")):
        with open(p) as fh:
            for name, n in csv.reader(fh, delimiter="\t"):
                shared[name.removesuffix(".fq")].append(int(n))
    out = {"schema_version": "1", "people": len(reads), "regions": {r: {a: scores(os.path.join(work, "regions", r), a) for a in ARMS} for r in regions}}
    both = {}
    for a in ARMS:   # the check of the scoring rules: outside duplications, all regions together
        g = [out["regions"][r][a]["genotypes_other"] for r in regions]
        n = sum(x["matched_records"] for x in g)
        both[a] = round(sum(x["agree"] for x in g) / n, 4) if n else None
    out["genotypes_agree_outside_duplications"] = both
    out["reads"] = {"in_the_file": spread([x["reads_streamed"] for x in reads]), "kept_for_all_regions": spread([x["reads_recruited"] for x in reads]),
                    "by_region": {r: spread(v) for r, v in sorted(shared.items())}}
    out["words"] = {os.path.basename(p)[6:-5]: load(p) for p in sorted(glob.glob(os.path.join(results, "words_*.json")))}
    out["cost"] = costs(os.path.join(results, "steps.tsv"))
    return out


def choose(*tables):
    """The choice, from rows of region, person, arm, status, tp_truth, fn, tp_call, fp. A failed run counts as F1 0."""
    cells = defaultdict(lambda: defaultdict(dict))
    for table in tables:
        with open(table) as fh:
            rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["arm"] in (DEFAULT, EXACT)]
        for r in rows:
            n = [int(r[k]) for k in ("tp_truth", "fn", "tp_call", "fp")]
            if r["arm"] in cells[r["region"]][r["person"]]:
                raise SystemExit("region_genotypes: two rows for one person, region and arm")
            cells[r["region"]][r["person"]][r["arm"]] = (n[0] + n[1], f1(*n) if r["status"] == "called" else 0.0)
    mean, people = defaultdict(dict), {}
    for region, by in sorted(cells.items()):
        if any(len(x) != 2 or x[DEFAULT][0] != x[EXACT][0] for x in by.values()):
            raise SystemExit(f"region_genotypes: {region}: both versions need a row for every person, on the same truth records")
        used = [x for x in by.values() if x[EXACT][0] >= MIN_TRUTH]
        if not used:
            raise SystemExit(f"region_genotypes: {region}: nobody has {MIN_TRUTH} truth records")
        people[region] = len(used)
        for arm in (DEFAULT, EXACT):
            mean[region][arm] = statistics.mean(x[arm][1] for x in used)
    if len(mean) != REGIONS:
        raise SystemExit(f"region_genotypes: the rule is for {REGIONS} regions, the table has {len(mean)}")
    ahead = {r: x[DEFAULT] - x[EXACT] for r, x in mean.items()}
    total = statistics.mean(ahead.values())
    keep = total > MARGIN and sum(v > 0 for v in ahead.values()) >= MOST
    return {"arm": DEFAULT if keep else EXACT, "defaults_minus_exact": round(total, 3), "by_region": {r: round(v, 3) for r, v in ahead.items()},
            "f1": {r: {a: round(v, 2) for a, v in x.items()} for r, x in mean.items()}, "people": people}


def forecast(got, panels, people, sizes=(25, 50), random=None):
    """Processor-hours that machines have to be held for, busy or not, and dollars; busy hours beside them."""
    used = {r for v in people["use"].values() for r in v if r}
    if random:
        used = {r for r in used if r.replace(":", "_") in panels} | set(study(people, random))
    length = {}
    for r in used:
        a, b = map(int, people["regions"][r]["window"].split(":")[1].split("-"))
        length[r.replace(":", "_")] = (b - a) / 1e6
    dev = set(panels)
    dev_mb, rest_mb = (sum(length[r] for r in length if (r in dev) == want) for want in (True, False))
    fewer = (len(ARMS) - 1) / len(ARMS)   # one version of path-walk less
    take = lambda steps, held, busy: (sum(x[held] for x in steps), sum(x[busy] for x in steps))  # noqa: E731
    per_mb = lambda kind, k=1: [k * x / dev_mb for x in take([got["cost"][kind][r] for r in dev], "seconds", "processor_seconds")]  # noqa: E731
    parts = {}   # {part: (held, busy) in processor-hours}
    person = take([got["cost"][k][""] for k in ("fetch", "extract", "share")], "seconds", "processor_seconds")
    parts["person"] = person[0] * MACHINE / 3600 + CROSSING, person[1] / 3600 + CROSSING
    for name, kinds in (("person_and_regions", (("genotype", fewer), ("truth", 1), ("score", 1))), ("regions", (("index", fewer),))):
        x = [per_mb(k, f) for k, f in kinds]
        parts[name] = sum(v[0] for v in x) * rest_mb * MACHINE / 3600, sum(v[1] for v in x) * rest_mb / 3600
    built = take([x for r in dev for x in panels[r]["steps"].values()], "seconds", "cpu_seconds")
    parts["regions"] = parts["regions"][0] + built[0] / dev_mb * rest_mb * PANEL_MACHINE / 3600, parts["regions"][1] + built[1] / dev_mb * rest_mb / 3600
    out = {"regions": len(length) - len(dev), "megabases": round(rest_mb, 1), "processor_hours": {
        k: {"held": round(h, 2), "busy": round(b, 2)} for k, (h, b) in parts.items()}, "people": {}}
    for n in sizes:
        held, busy = (n * (parts["person"][i] + parts["person_and_regions"][i]) + parts["regions"][i] for i in (0, 1))
        out["people"][str(n)] = {"held": round(held), "busy": round(busy), "dollars": round(held * DOLLARS, 1)}
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for cmd, names in (("candidates", "work"), ("summary", "work results out"), ("choose", "out"), ("forecast", "out")):
        p = sub.add_parser(cmd)
        for n in names.split():
            p.add_argument(n)
        if cmd in ("choose", "forecast"):
            p.add_argument("tables", nargs="+")
        if cmd == "forecast":
            p.add_argument("--random", nargs="+", type=int)
    a = ap.parse_args(argv)
    if a.cmd == "candidates":
        candidates(a.work)
        return
    if a.cmd == "summary":
        got = summary(a.work, a.results)
    else:
        got = choose(*a.tables) if a.cmd == "choose" else forecast(*map(load, a.tables), random=a.random)
    with open(a.out, "w") as fh:
        json.dump(got, fh, indent=1)
    if a.cmd != "summary":
        print(json.dumps(got))


if __name__ == "__main__":
    main()
