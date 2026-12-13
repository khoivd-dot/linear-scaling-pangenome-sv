"""Pick the new held-out people of realistic test 2 (docs/frontier/FRONTIER_REALISTIC2.md), continuing the first test's rule.

    select_realistic2.py OUT.tsv [--per-superpop 2] [--check-first-test]

Candidates (as in tier4/haps_realistic.tsv's header): HPRC release 2 samples (the release 2 assembly index,
assemblies_release2_v1.0.index.csv of hprc_intermediate_assembly) with a 1000 Genomes 30x NYGC CRAM (2504 or 698-related index), not in the
graph panel (tier4/haps_heldout.tsv), not HG00673, HG00733 or HG002. Per superpopulation: sorted by name, shuffled
with random.Random(42). Test 2 then walks that same order, skips the first test's people and NA12878 (rule 3), skips
a first-degree relative (1000 Genomes pedigree: parent, child, or same parents) of a panel sample, of NA12878 or of a
person already chosen, and keeps the first two whose CRAM, CRAI and both winnowmap GRCh38_no_alt BAMs and BAIs answer
HTTP 200. --check-first-test prints the first two eligible per superpopulation without the test-2 skips, which must
reproduce the first test's people. Shortfall: filled from AFR, AMR, EAS, EUR, SAS in that order.
"""
import argparse
import csv
import os
import random
import re
import urllib.request

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
S3 = "https://s3-us-west-2.amazonaws.com/human-pangenomics"
G1K = "https://1000genomes.s3.amazonaws.com"
INDEXES = {"1000G_2504_high_coverage/1000G_2504_high_coverage.sequence.index": "1000G_2504_high_coverage/data",
           "1000G_2504_high_coverage/additional_698_related/1000G_698_related_high_coverage.sequence.index":
           "1000G_2504_high_coverage/additional_698_related/data"}
PED = G1K + "/technical/working/20130606_sample_info/20130606_g1k.ped"
SUPER = {"AFR": "YRI LWK GWD MSL ESN ASW ACB", "AMR": "MXL PUR CLM PEL", "EAS": "CHB JPT CHS CDX KHV",
         "EUR": "CEU TSI FIN GBR IBS", "SAS": "GIH PJL BEB STU ITU"}
POP2SUPER = {p: s for s, ps in SUPER.items() for p in ps.split()}
ORDER = ["AFR", "AMR", "EAS", "EUR", "SAS"]
FIRST_EXCLUDE = {"HG00673", "HG00733", "HG002"}
RULE3 = "NA12878"


def get(url):
    with urllib.request.urlopen(url, timeout=120) as r:
        return r.read().decode()


def ok(url):
    try:
        with urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=60) as r:
            return r.status == 200
    except Exception:
        return False


R2_INDEX = ("https://raw.githubusercontent.com/human-pangenomics/hprc_intermediate_assembly/main/data_tables/"
            "assemblies_release2_v1.0.index.csv")


def hprc_samples():
    """{sample: S3 folder (HPRC or HPRC_PLUS)} from the HPRC release 2 assembly index (234 samples)."""
    out = {}
    for r in csv.DictReader(get(R2_INDEX).splitlines()):
        m = re.search(r"/working/([^/]+)/", r["assembly"])
        if m:
            out.setdefault(r["sample_id"], m.group(1))
    return out


def crams():
    out = {}
    for idx, base in INDEXES.items():
        for line in get(f"{G1K}/{idx}").splitlines():
            if line.startswith("#") or not line.strip():
                continue
            f = line.split("\t")
            run, sample = f[2], f[9]
            out.setdefault(sample, f"{G1K}/{base}/{run}/{sample}.final.cram")
    return out


def pedigree():
    rows = list(csv.DictReader(get(PED).splitlines(), delimiter="\t"))
    pop = {r["Individual ID"]: r["Population"] for r in rows}
    parents = {r["Individual ID"]: {p for p in (r["Paternal ID"], r["Maternal ID"]) if p not in ("0", "")} for r in rows}
    return pop, parents


def first_degree(a, b, parents):
    pa, pb = parents.get(a, set()), parents.get(b, set())
    return a in pb or b in pa or (len(pa) == 2 and pa == pb)


def table_samples(path):
    return {l.split("\t")[1] for l in open(path) if not l.startswith(("region", "#"))}


def bams_ok(sample, folder, cram):
    b = f"{S3}/working/{folder}/{sample}/assemblies/release2/alignments/winnowmap/GRCh38_no_alt/{sample}.GRCh38_no_alt"
    urls = [cram, cram + ".crai"] + [f"{b}.hap{h}.sorted.bam{x}" for h in (1, 2) for x in ("", ".bai")]
    return all(ok(u) for u in urls)


def shuffled(cands, pop):
    by = {s: [] for s in ORDER}
    for s in sorted(cands):
        sp = POP2SUPER.get(pop.get(s, ""))
        if sp:
            by[sp].append(s)
    for sp in ORDER:
        random.Random(42).shuffle(by[sp])
    return by


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out"); ap.add_argument("--per-superpop", type=int, default=2)
    ap.add_argument("--check-first-test", action="store_true")
    a = ap.parse_args(argv)
    panel = table_samples(os.path.join(ROOT, "tier4", "haps_heldout.tsv"))
    first = {l.split("\t")[0] for l in open(os.path.join(ROOT, "tier4", "haps_realistic.tsv"))
             if not l.startswith(("#", "sample"))}
    hprc, cram = hprc_samples(), crams()
    pop, parents = pedigree()
    cands = {s for s in hprc if s in cram and s not in panel and s not in FIRST_EXCLUDE}
    by = shuffled(cands, pop)
    print("candidates per superpopulation:", {sp: len(v) for sp, v in by.items()})
    if a.check_first_test:
        for sp in ORDER:
            got, n = [], 0
            for s in by[sp]:
                if n == 2:
                    break
                if bams_ok(s, hprc[s], cram[s]):
                    got.append(s); n += 1
            print(sp, "first two eligible:", got)
        return
    chosen, rows, short = [], [], 0
    blocked = panel | {RULE3}
    for sp in ORDER:
        n = 0
        for s in by[sp]:
            if n == a.per_superpop:
                break
            if s in first or s == RULE3 or any(first_degree(s, x, parents) for x in blocked | set(chosen)):
                continue
            if bams_ok(s, hprc[s], cram[s]):
                chosen.append(s); n += 1
                rows.append((s, pop[s], sp, hprc[s], cram[s], ""))
        short += a.per_superpop - n
    for sp in ORDER:   # shortfall, in the fixed order
        for s in by[sp]:
            if short == 0:
                break
            if s in chosen or s in first or s == RULE3 or any(first_degree(s, x, parents) for x in blocked | set(chosen)):
                continue
            if bams_ok(s, hprc[s], cram[s]):
                chosen.append(s); short -= 1
                rows.append((s, pop[s], sp, hprc[s], cram[s], ""))
    na = cram.get(RULE3)
    with open(a.out, "w") as fh:
        fh.write("# Held-out people for realistic test 2 (docs/frontier/FRONTIER_REALISTIC2.md), written by "
                 "frontier/select_realistic2.py; the rule is in its docstring.\n")
        fh.write("# NA12878: rule-3 person (GIAB HG001 v4.2.1 truth), chosen by Khoa on 2026-12-11 in place of HG002.\n")
        fh.write("sample\tpopulation\tsuperpopulation\ttruth\treads_url\tsubsample\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
        fh.write(f"{RULE3}\t{pop.get(RULE3, 'CEU')}\tEUR\tGIAB_HG001\t{na}\t\n")
    print(open(a.out).read())


if __name__ == "__main__":
    main()
