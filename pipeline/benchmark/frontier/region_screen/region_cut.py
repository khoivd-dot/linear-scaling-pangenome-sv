#!/usr/bin/env python3
"""Keep a rare long deletion from joining the small sites under it (docs/frontier/FRONTIER_DUPLICATED_REGIONS_SITES.md, which has the rules).

    region_cut.py cut IN.vcf OUT.vcf ASIDE.vcf --longer-than BASES [--max-missing 0.2]
        IN.vcf is an export, before heldout.py bubbles. From the longest call down, a call that replaces more than BASES of GRCh38 is
        set aside if its carriers and those of the calls set aside before that overlap it are at most --max-missing of the haplotypes. ASIDE.vcf gets the calls set aside. In OUT.vcf
        their carriers have a missing genotype (.) at every record under them. HPRC's vcfbub --max-ref-length 100000 removes such calls
        too, whatever the number of carriers. Without a call to set aside, OUT.vcf is a copy of IN.vcf.
    region_cut.py compare IN.vcf REF.fa WORK OUT.json [--longer-than BASES...]
        The panel as it is (WORK/uncut.vcf) and one for each cut (WORK/cutBASES.vcf). WORK/cutBASES.second.vcf has every change of a
        haplotype that the uncut panel holds and the cut one does not: the calls set aside, and what their carriers have in a site at
        the edge of such a call, where they count as missing. OUT.json: number and size of the sites, and these changes. Totals only.
"""
import argparse
import itertools
import json
import os
import re
import shutil
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import heldout  # noqa: E402

SKIP = ("GRCh38", "CHM13")
LARGE = (1000, 10000)


def set_aside(calls, haplotypes, longer_than, max_missing):
    """calls: (start0, end0, alt, carriers). The ones to set aside, longest first."""
    out = []
    for c in sorted((c for c in calls if c[1] - c[0] > longer_than), key=lambda c: (c[0] - c[1], c[0], len(c[3]), c[2])):
        if len(c[3].union(*(d[3] for d in out if d[0] < c[1] and c[0] < d[1]))) <= max_missing * haplotypes:
            out.append(c)
    return out


def cut(vcf, out_vcf, aside_vcf, longer_than, max_missing=0.2):
    calls, haps = [], 0
    for _, p0, ref, alts, gts in heldout.read_vcf(vcf):
        haps = 2 * sum(s not in SKIP for s in gts)
        for k, alt in enumerate(alts, 1):
            carriers = frozenset((s, h) for s in gts if s not in SKIP for h, a in enumerate(gts[s]) if a == k)
            if alt != ref and carriers:
                calls.append((p0, p0 + len(ref), alt, carriers))
    aside = set_aside(calls, haps, longer_than, max_missing)
    if not aside:
        shutil.copyfile(vcf, out_vcf)
    with open(vcf) as fi, open(aside_vcf, "w") as fa, open(out_vcf if aside else os.devnull, "w") as fo:
        names = []
        for line in fi:
            if line.startswith("#"):
                names = line.rstrip("\n").split("\t")[9:]
                fo.write(line); fa.write(line)
                continue
            f = line.rstrip("\n").split("\t")
            s0, e0 = int(f[1]) - 1, int(f[1]) - 1 + len(f[3])
            gone = set().union(*(c[3] for c in aside if c[0] < e0 and s0 < c[1]))
            for c in aside:
                if c[:2] == (s0, e0) and c[2] in f[4].upper().split(","):
                    gt = ["|".join("1" if (s, h) in c[3] else "0" for h in range(2)) for s in names]
                    fa.write("\t".join(f[:4] + [c[2]] + f[5:7] + [".", "GT"] + gt) + "\n")
            for i, s in enumerate(names, 9):
                if any((s, h) in gone for h in range(2)):
                    f[i] = "|".join("." if (s, h) in gone else a for h, a in enumerate(re.split(r"[|/]", f[i].split(":")[0])))
            fo.write("\t".join(f) + "\n")
    return {"haplotypes": haps, "set_aside": len(aside), "bases_under_them": covered(aside)}


def covered(calls):
    """Bases of GRCh38 under any of the calls."""
    n, at = 0, 0
    for s, e in sorted(c[:2] for c in calls):
        n += max(0, e - max(s, at)); at = max(at, e)
    return n


def panel(vcf, ref, stem):
    """heldout.py bubbles, and {(haplotype, call)} that the panel holds."""
    trace = []
    stats = heldout.bubbles(vcf, ref, stem + ".vcf", stem + ".alleles.tsv", trace=trace)
    held = {(h, x[0], x[2], x[3]) for t in trace if not t["dropped"] for h, d in t["haps"].items() for x in d["used"]}
    size = [(len(r), max(map(len, a))) for _, _, r, a, _ in heldout.read_vcf(stem + ".vcf")]
    return held, {"sites": len(size), "dropped_for_missing": stats.get("dropped_missing", 0),
                  "bases_in_sites_longer_than": {n: sum(r for r, _ in size if r > n) for n in LARGE},
                  "longest_site": max((r for r, _ in size), default=0), "longest_allele": max((a for _, a in size), default=0)}


def compare(vcf, ref, work, cuts, max_missing=0.2):
    os.makedirs(work, exist_ok=True)
    full, uncut = panel(vcf, ref, os.path.join(work, "uncut"))
    out = {"uncut": dict(uncut, changes=len(full))}
    for n in cuts:
        stem = os.path.join(work, f"cut{n}")
        made = cut(vcf, stem + ".calls.vcf", stem + ".aside.vcf", n, max_missing)
        held, sizes = panel(stem + ".calls.vcf", ref, stem)
        aside = {((s, h), p0, r, a[0]) for _, p0, r, a, g in heldout.read_vcf(stem + ".aside.vcf")
                 for s in g for h, x in enumerate(g[s]) if x == 1}
        second = full - held
        write_changes(vcf, stem + ".second.vcf", second)
        out[f"longer_than_{n}"] = dict(made, **sizes, changes={"in_the_panel": len(full & held), "set_aside": len(second & aside),
                                                              "beside_them": len(second - aside), "new": len(held - full)},
                                       same_file=same(os.path.join(work, "uncut.vcf"), stem + ".vcf"))
    return out


def write_changes(vcf, out, changes):
    """The changes {(haplotype, start0, ref, alt)} as a VCF with the header and chromosome of `vcf`."""
    with open(vcf) as fh:
        head = list(itertools.takewhile(lambda line: line[0] == "#", fh))
    chrom, carriers = next((x[0] for x in heldout.read_vcf(vcf)), None), {}
    names = head[-1].rstrip("\n").split("\t")[9:]
    for h, p0, ref, alt in changes:
        carriers.setdefault((p0, ref, alt), set()).add(h)
    with open(out, "w") as fh:
        fh.writelines(head)
        for (p0, ref, alt), who in sorted(carriers.items(), key=lambda x: x[0]):
            fh.write("\t".join([chrom, str(p0 + 1), ".", ref, alt, "60", "PASS", ".", "GT"]
                               + ["|".join(str(int((s, h) in who)) for h in range(2)) for s in names]) + "\n")


def same(a, b):
    with open(a, "rb") as x, open(b, "rb") as y:
        return x.read() == y.read()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("cut"); c.add_argument("vcf"); c.add_argument("out"); c.add_argument("aside")
    c.add_argument("--longer-than", type=int, required=True)
    m = sub.add_parser("compare"); m.add_argument("vcf"); m.add_argument("ref"); m.add_argument("work"); m.add_argument("out")
    m.add_argument("--longer-than", type=int, nargs="+", default=[100000, 10000])
    for p in (c, m):
        p.add_argument("--max-missing", type=float, default=0.2)
    a = ap.parse_args(argv)
    if a.cmd == "cut":
        print(json.dumps(cut(a.vcf, a.out, a.aside, a.longer_than, a.max_missing)))
        return
    with open(a.out, "w") as fh:
        json.dump(compare(a.vcf, a.ref, a.work, a.longer_than, a.max_missing), fh, indent=1)


if __name__ == "__main__":
    main()
