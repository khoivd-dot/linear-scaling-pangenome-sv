#!/usr/bin/env python3
"""How many people of HPRC Release 3 can be new test people for short reads? File names, sizes and ID lists only.

    release3_people.py --listing r3_files.tsv --release2 assemblies.csv ont.csv hifi.csv --wgs 2504.idx 698.idx \\
                       --pedigree g1k.ped --trios 3202_ped.txt --cryptic related.txt --used ids.txt \\
                       --out private/people.txt [--key custodian.key --quality qv.tsv --test order.txt --fit fit.txt]

With --key the order of the test people is drawn as well, and other people of the 2,504 on whose reads a tool may be
fitted. quality: "person<TAB>haplotype<TAB>yak's adjusted QV of the whole haplotype", from HPRC's *.yak.qv files.
listing: "size<TAB>key" of the bucket folder with the Release 3 assemblies. No assembly is opened. The rule is in
docs/frontier/FRONTIER_DUPLICATED_REGIONS_PEOPLE.md. IDs go to --out, outside the repository; only counts are printed.
"""
import argparse
import csv
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gene_benchmark import eligibility as e  # noqa: E402

HAPLOTYPE = re.compile(r"((?:HG|NA|GM)\d{5})\.assembly\.haplotype([12])\.fasta(?:\.gz)?$")
LEAST_QV, LEAST_BASES = 50, 2_800_000_000      # of each haplotype of a test person
WHOLE = 500_000_000           # bytes: a smaller file is not a whole haplotype, also when it is compressed


def two_haplotypes(files):
    """People with a file for each of two assembled haplotypes. files: [(size, key)]"""
    found = defaultdict(set)
    for size, key in files:
        m = HAPLOTYPE.search(key)
        if m and size >= WHOLE:
            found[m[1].replace("GM", "NA")].add(m[2])
    return {who for who, h in found.items() if len(h) == 2}


def add_links(links, trios, cryptic):
    """Adds the parents of the 3,202 people and the relatives found in the 1000 Genomes data to read_pedigree()."""
    for r in trios[1:]:
        links.setdefault(r[1], set()).update({f"family:{r[0]}"} | {x for x in r[2:4] if x != "0"})
    for r in cryptic:
        if e.ANY_ID.fullmatch(r[0]):
            links.setdefault(r[0], set()).update(e.ANY_ID.findall(r[3]))
    return links


def usable(assembled, release2, wgs, used, links):
    """[(step, people left)]. A person with a relative among `release2` or `used` is left out."""
    cluster = e.family_clusters(assembled | release2 | used, links)
    taken = {cluster[i] for i in release2 | used}
    steps = [("two assembled haplotypes in Release 3", assembled)]
    for name, keep in (("not in Release 2", lambda i: i not in release2),
                       ("1000 Genomes 30x short reads", lambda i: i in wgs),
                       ("no known relative in Release 2 or used before", lambda i: cluster[i] not in taken)):
        steps.append((name, {i for i in steps[-1][1] if keep(i)}))
    return steps, len({cluster[i] for i in steps[-1][1]})


def good_enough(files, quality):
    """People whose two haplotypes both reach LEAST_QV and LEAST_BASES. quality: {(person, haplotype): QV}"""
    size = {(m[1].replace("GM", "NA"), m[2]): s for s, m in ((s, HAPLOTYPE.search(k)) for s, k in files) if m}
    return {who for who, _ in size if all(size.get((who, h), 0) >= LEAST_BASES and quality.get((who, h), 0) >= LEAST_QV
                                          for h in "12")}


def draw(people, cluster, key, purpose):
    """One person per family, in the order of a keyed digest, which nobody without the key can work out."""
    order, families = [], set()
    for who in sorted(people, key=lambda i: e.keyed_digest(key, [purpose, i])):
        if cluster[who] not in families:
            families.add(cluster[who])
            order.append(who)
    return order


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for n in ("listing", "pedigree", "trios", "cryptic", "used", "out"):
        ap.add_argument(f"--{n}", type=Path, required=True)
    for n in ("release2", "wgs"):
        ap.add_argument(f"--{n}", type=Path, nargs="+", required=True)
    for n in ("key", "quality", "test", "fit"):
        ap.add_argument(f"--{n}", type=Path)
    a = ap.parse_args()
    e.outside_repo(a.out, Path(__file__).resolve().parents[4])
    files = [(int(s), k) for s, k, *_ in csv.reader(open(a.listing), delimiter="\t")]
    release2 = {r["sample_id"].strip().replace("GM", "NA") for p in a.release2 for r in csv.DictReader(open(p))}
    trios = [x.split() for x in open(a.trios)]
    links = add_links(e.read_pedigree(a.pedigree), trios, list(csv.reader(open(a.cryptic), delimiter="\t")))
    steps, families = usable(two_haplotypes(files), release2, set().union(*map(e.read_index, a.wgs)),
                             set(a.used.read_text().split()), links)
    people = steps[-1][1]
    a.out.write_text("".join(f"{i}\n" for i in sorted(people)))
    out = {"steps": {n: len(p) for n, p in steps}, "families": families}
    if a.key:
        key, main_index = a.key.read_bytes(), e.read_index(a.wgs[0])
        quality = {(i, h): float(q) for i, h, q in csv.reader(open(a.quality), delimiter="\t")}
        near = release2 | steps[0][1] | set(a.used.read_text().split())       # with every Release 3 person
        cluster = e.family_clusters(near | main_index, links)
        taken = {cluster[i] for i in near}
        good = people & good_enough(files, quality)
        test = draw(good, cluster, key, "duplicated regions, test")
        fit = draw({i for i in main_index if cluster[i] not in taken}, cluster, key, "duplicated regions, fit")
        for path, order in ((a.test, test), (a.fit, fit)):
            e.outside_repo(path, Path(__file__).resolve().parents[4])
            path.write_text("".join(f"{i}\n" for i in order))
        out |= {"good assemblies": len(good), "test order": len(test), "people for fitting": len(fit)}
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
