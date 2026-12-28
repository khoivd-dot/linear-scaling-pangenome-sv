#!/usr/bin/env python3
"""Regions, panels and the two counts of the test on unused people and regions (docs/frontier/FRONTIER_DUPLICATED_REGIONS_NEW_TEST.md).

    region_new_test.py windows RESULTS_DIR OUT.json
        The windows of all regions of region_new_test_regions.json, spares too, as region_people.py wants them, and "from": the private folder
        of the crossing check (people2 for the first draw, people3 for the further regions) that holds the panel people's sequence.
    region_new_test.py regions RESULTS_DIR [--judged people.json] [--without REGION...]
        The regions of the test, longest first. A region of the two tested groups that does not pass (region_calls.py people) or whose panels
        could not be built twice (--without) gives its place to the next spare of its group, and to no other. Without a spare the group is
        smaller. The five hardest regions have no spares. Without --judged every region counts as passing.
    region_new_test.py panels REGION WORK OUT.json
        WORK is region_panels.sh's folder of one region. Adds the panels with the step (rare calls over 10 kb set aside, region_cut.py) as
        panels/cut10000 and panels/mc_cut10000 with .vcf, .alleles.tsv and .second, only where they differ from the panel without it. Stops if the uncut panel is not
        the one of region_panels.sh or if a change is lost. OUT.json: sizes, and the two counts that the page asks for. Totals only.
"""
import argparse
import json
import os
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, ".."), HERE]
import heldout  # noqa: E402
import region_cut  # noqa: E402
from pathwalk_call import merged  # noqa: E402

LONG = 10_000
ARMS = {"pathwalk_exact": ("D/D.vcf", "cut10000"), "mc": ("cactus.vcf", "mc_cut10000")}   # panel: its export, and its name with the step


def load(path):
    with open(path) as fh:
        return json.load(fh)


def place(text):
    chrom, _, span = text.partition(":")
    return (chrom, *map(int, span.split("-")))


def windows(results):
    draw = load(os.path.join(results, "region_new_test_regions.json"))
    names = [r for g in draw["tested"].values() for r in g["drawn"] + g["spares"]] + [r for g in draw["described_only"].values() for r in g]
    out = {"lists": {}, "windows": {}, "from": {}}
    for folder, name in (("people2", "region_people_all"), ("people3", "region_people_further")):
        at = load(os.path.join(results, name + ".json"))["regions"]
        for r in names:
            if at.get(r, {}).get("passes"):
                out["windows"][r], out["from"][r] = list(place(at[r]["window"])), folder
    if set(out["windows"]) != set(names):
        raise SystemExit("region_new_test: a drawn region has no window that passed the crossing check")
    return out


def regions(draw, passes=None, without=()):
    """{group: names}. passes: {region: bool}, or None if nobody has been judged yet."""
    if passes is not None and (missing := [r for g in draw["tested"].values() for r in g["drawn"] + g["spares"] if r not in passes]):
        raise SystemExit(f"region_new_test: not judged yet: {missing}")
    ok = lambda r: r not in without and (passes is None or passes.get(r, False))  # noqa: E731
    out = {g: [r for r in x["drawn"] + x["spares"] if ok(r)][:len(x["drawn"])] for g, x in draw["tested"].items()}
    return {**out, **{g: [r for r in x if ok(r)] for g, x in draw["described_only"].items()}}


def limit(vcf, ref, a, b):
    """What the 20% limit on missing genotypes takes from an export, in the window and in the region [a, b) alone. A change counts once
    for every haplotype that carries it."""
    trace = []
    with tempfile.TemporaryDirectory() as tmp:
        heldout.bubbles(vcf, ref, os.path.join(tmp, "x.vcf"), os.path.join(tmp, "x.tsv"), trace=trace)
    out = {}
    for name, use in (("window", trace), ("region", [t for t in trace if any(c[0] < b and a < c[1] for c in t["calls"])])):
        uses = lambda ts: sum(len(c[4]) for t in ts for c in t["calls"])  # noqa: E731
        gone = [t for t in use if t["dropped"]]
        out[name] = {"sites": len(use), "sites_dropped": len(gone), "changes": uses(use), "changes_dropped": uses(gone)}
    return out


def not_compared(vcf, covered, ref, a, b):
    """Where path-walk wrote GRCh38 (0) because it had not compared the haplotype. covered: its --covered file."""
    spans = {}
    with open(covered) as fh:
        for _, x, y, s, h in (line.rstrip("\n").split("\t") for line in fh):
            spans.setdefault((s, h), []).append((int(x), int(y)))
    spans = {k: merged(v) for k, v in spans.items()}
    zeros = inside = 0
    with tempfile.TemporaryDirectory() as tmp:
        marked = os.path.join(tmp, "marked.vcf")   # as pathwalk_call.py --missing-outside writes it
        with open(vcf) as fi, open(marked, "w") as fo:
            names = []
            for line in fi:
                f = line.rstrip("\n").split("\t")
                if line[0] == "#":
                    names = f[9:]
                    fo.write(line)
                    continue
                s0, e0 = int(f[1]) - 1, int(f[1]) - 1 + len(f[3])
                for i, s in enumerate(names, 9):
                    gt = f[i].split("|")
                    for k, g in enumerate(gt):
                        if g == "0" and not any(x <= s0 and e0 <= y for x, y in spans.get((s, str(k + 1)), ())):
                            gt[k] = "."; zeros += 1; inside += s0 < b and a < e0
                    f[i] = "|".join(gt)
                fo.write("\t".join(f) + "\n")
        then = limit(marked, ref, a, b)
    open_bases = [b - a - sum(max(0, min(y, b) - max(x, a)) for x, y in spans.get((s, h), ())) for s in names for h in "12"]
    return {"haplotypes": len(open_bases), "haplotypes_with_such_a_stretch": sum(n > 0 for n in open_bases), "bases": sum(open_bases),
            "percent_of_the_region": round(100 * sum(open_bases) / (b - a) / len(open_bases), 3) if open_bases else None,
            "genotypes": {"window": zeros, "region": inside}, "sites_the_limit_would_drop": {k: v["sites_dropped"] for k, v in then.items()}}


def panels(region, work):
    _, a, b = place(region)
    at = lambda *x: os.path.join(work, *x)  # noqa: E731
    out = {"region": region, "panels": {}}
    for arm, (export, new) in ARMS.items():
        cut = at("cut", arm)
        x = region_cut.compare(at(export), at("ref.fa"), cut, [LONG])
        y, stem = x[f"longer_than_{LONG}"], os.path.join(cut, f"cut{LONG}")
        if not region_cut.same(os.path.join(cut, "uncut.vcf"), at("panels", arm + ".vcf")):
            raise SystemExit(f"region_new_test: {region}: the uncut panel is not the {arm} panel that was built")
        # counted again in the file: the panel with the step and its second file together hold every change
        second = sum(g.count(1) for _, _, _, _, gts in heldout.read_vcf(stem + ".second.vcf") for g in gts.values())
        if second != y["changes"]["set_aside"] + y["changes"]["beside_them"] or y["changes"]["in_the_panel"] + second != x["uncut"]["changes"]:
            raise SystemExit(f"region_new_test: {region}: a change of {arm} is lost")
        if not y["same_file"]:
            for end, to in ((".vcf", ".vcf"), (".alleles.tsv", ".alleles.tsv"), (".second.vcf", ".second")):
                shutil.copyfile(stem + end, at("panels", new + to))
        out["panels"][arm] = {"without": x["uncut"], "with_the_step": y, "limit": limit(at(export), at("ref.fa"), a, b),
                              "limit_with_the_step": limit(stem + ".calls.vcf", at("ref.fa"), a, b)}
    out["written_as_grch38_but_not_compared"] = not_compared(at("D/D.vcf"), at("D/D.covered.tsv"), at("ref.fa"), a, b)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    w = sub.add_parser("windows"); w.add_argument("results"); w.add_argument("out")
    r = sub.add_parser("regions"); r.add_argument("results"); r.add_argument("--judged"); r.add_argument("--without", nargs="*", default=[])
    p = sub.add_parser("panels"); p.add_argument("region"); p.add_argument("work"); p.add_argument("out")
    a = ap.parse_args(argv)
    if a.cmd == "regions":
        passes = {x["region"]: x["passes"] for x in load(a.judged)} if a.judged else None
        got = regions(load(os.path.join(a.results, "region_new_test_regions.json")), passes, a.without)
        print(*("%s: %d regions" % (g, len(v)) for g, v in got.items()), sep="; ", file=sys.stderr)
        at = windows(a.results)["windows"]
        print(*sorted((r for v in got.values() for r in v), key=lambda r: (at[r][1] - at[r][2], r)), sep="\n")
        return
    got = windows(a.results) if a.cmd == "windows" else panels(a.region, a.work)
    with open(a.out, "w") as fh:
        json.dump(got, fh, indent=1)


if __name__ == "__main__":
    main()
