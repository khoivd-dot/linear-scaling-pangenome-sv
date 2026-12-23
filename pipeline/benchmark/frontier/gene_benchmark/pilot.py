#!/usr/bin/env python3
"""B02 of the gene benchmark: choose the people of the development pilot, by a rule written before it was applied.

    pilot.py --smn variants.tsv --cyp2d6 variants.tsv --wgs 2504.idx 698.idx --pedigree g1k.ped --seen ids.txt \\
             --key custodian.key --out private/pilot.json

The two variants.tsv come from variant_count.py. Only the names, flags and checks of the copies are used, never how
many variants a person has. The rule is in docs/frontier/FRONTIER_GENE_REFERENCE.md. IDs go to --out, outside the
repository; only counts are printed.
"""
import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gene_benchmark import eligibility as e  # noqa: E402

PANEL = 20                        # people, 40 haplotypes: the size budget.py has measured
STRATA = tuple((smn, cyp) for smn in ("routine", "difficult") for cyp in ("routine", "difficult"))
USUAL = {"SMN": ("SMN1", "SMN1", "SMN2", "SMN2"), "CYP2D6": ("CYP2D6", "CYP2D6", "CYP2D7", "CYP2D7")}


def describe(rows, locus):
    """{person: "routine", "difficult" or "unchecked"} for the people with both haplotypes anchored at this locus.

    routine: two copies of each gene, all named, none with the other gene's exon 7 base and none with a change of 50
    bases or more. unchecked: Flagger could not judge part of a copy, so an absent change could not be told there.
    """
    people = {}
    for r in rows:
        people.setdefault(r["donor"], []).append(r)
    out = {}
    for who, rs in people.items():
        if {r["haplotype"] for r in rs} != {"1", "2"}:
            continue
        copies = {(r["haplotype"], r["copy"]): r for r in rs}.values()
        odd = any("marker_of_other_gene" in r["flags"].split(",") for r in copies)
        odd |= any(r["class"] == "50_bases_or_more" for r in rs)
        usual = tuple(sorted(r["gene"] for r in copies)) == USUAL[locus]
        out[who] = ("unchecked" if any(r["class"] == "not_checked" for r in rs) else
                    "routine" if usual and not odd else "difficult")
    return out


def choose(smn, cyp, wgs, family, seen, key):
    """{"test": {id: stratum}, "thresholds": {id: stratum}, "panel": [ids], "missing": strata without enough people}.

    smn and cyp: describe(). family: {id: cluster}. seen: people whose labels were read. No family appears twice.
    """
    both = sorted(set(smn) & set(cyp), key=lambda i: e.keyed_digest(key, ["pilot", i]))
    out, used = {"test": {}, "thresholds": {}, "panel": [], "missing": []}, set()

    def take(role, who, what=None):
        used.add(family[who])
        out[role].update({who: what}) if what else out[role].append(who)
    for role in ("test", "thresholds"):
        for stratum in STRATA:
            who = next((i for i in both if (smn[i], cyp[i]) == stratum and i in wgs and i not in seen
                        and family[i] not in used), None)
            if who:
                take(role, who, "/".join(stratum))
            else:
                out["missing"].append(f"{role}: {'/'.join(stratum)}")
    for i in both:
        if len(out["panel"]) < PANEL and family[i] not in used:
            take("panel", i)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("smn", "cyp2d6", "pedigree", "seen", "key", "out"):
        ap.add_argument(f"--{name}", type=Path, required=True)
    ap.add_argument("--wgs", type=Path, nargs="+", required=True)
    a = ap.parse_args()
    e.outside_repo(a.out, Path(__file__).resolve().parents[4])
    kinds = []
    for path, locus in ((a.smn, "SMN"), (a.cyp2d6, "CYP2D6")):
        with open(path) as f:
            kinds.append(describe(csv.DictReader(f, delimiter="\t"), locus))
    people = set(kinds[0]) | set(kinds[1])
    got = choose(*kinds, set().union(*map(e.read_index, a.wgs)),
                 e.family_clusters(people, e.read_pedigree(a.pedigree)), set(a.seen.read_text().split()), e.custodian_key(a.key))
    a.out.write_text(json.dumps(got, indent=1))
    strata = Counter((kinds[0][i], kinds[1][i]) for i in set(kinds[0]) & set(kinds[1]))
    print(json.dumps({"anchored_at_both_loci": sum(strata.values()),
                      "by_smn_and_cyp2d6": {"/".join(k): n for k, n in sorted(strata.items())},
                      **{k: len(got[k]) for k in ("test", "thresholds", "panel")}, "missing": got["missing"]}, indent=1))


if __name__ == "__main__":
    main()
