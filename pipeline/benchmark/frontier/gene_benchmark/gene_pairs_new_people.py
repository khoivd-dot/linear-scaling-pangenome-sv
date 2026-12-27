"""The verdicts of docs/frontier/FRONTIER_GENE_PAIRS_NEW_PEOPLE.md: seven gene pairs in people who took no part.

`gene_pairs_reads.py compare --new-people` calls `report` with one record per person whose copies are all known. The
output holds totals only. Counts of people below 5 are not given as a number.
"""
import math
import random
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gene_benchmark import smn_long_reads as smn  # noqa: E402

PEOPLE, CLAIMS, CLAIMANTS = 20, 75, 15          # complete people; claims on the disease gene; people they come from
LEVEL, GENES, DRAWS = 0.05, 7, 10000
FEW = 5


def few(n):
    return n if n >= FEW or not n else f"fewer than {FEW}"


def rounded(x):
    """Every share with three digits. More of them would give the counts away."""
    if isinstance(x, dict):
        return {k: rounded(y) for k, y in x.items()}
    return [rounded(y) for y in x] if isinstance(x, list) else round(x, 3) if isinstance(x, float) else x


def exact(k, n, level):
    """The exact binomial interval (Clopper and Pearson) for k of n."""

    def at_most(j, p):
        return math.fsum(math.exp(math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1)
                                  + i * math.log(p) + (n - i) * math.log1p(-p)) for i in range(j + 1))

    def where(j, share):          # the p at which j or fewer of n have this probability
        lo, hi = 0.0, 1.0
        for _ in range(50):
            p = (lo + hi) / 2
            lo, hi = (p, hi) if at_most(j, p) > share else (lo, p)
        return hi

    return where(k - 1, 1 - level / 2) if k else 0.0, where(k, level / 2) if k < n else 1.0


def shares(people):
    """(wrong, found) of [(right, wrong, checkable)] with one entry per person. None where nothing can be judged."""
    judged, found = sum(r + w for r, w, _ in people), [r / c for r, _, c in people if c]
    return (sum(w for _, w, _ in people) / judged if judged else None, sum(found) / len(found) if found else None)


def numbers(people, level=LEVEL):
    """The two shares, each with its interval: at each end the wider one of resampling people and the exact one."""
    rng, n = random.Random(1), len(people)
    drawn = list(zip(*(shares(rng.choices(people, k=n)) for _ in range(DRAWS)))) if n else [(), ()]
    right, wrong, checkable = (sum(p[i] for p in people) for i in range(3))
    out = {}
    for name, share, d, k, of in zip(("wrong", "found"), shares(people), drawn, (wrong, right),
                                     (right + wrong, checkable)):
        d, (lo, hi) = sorted(x for x in d if x is not None), exact(k, of, level) if of else (0.0, 1.0)
        if d:
            cut = int(len(d) * level / 2)
            lo, hi = min(lo, d[cut]), max(hi, d[-cut - 1])
        out[name] = {"share": share, "interval": [lo, hi]}
    return {**out, "right_claims": right, "wrong_claims": wrong, "changes_that_can_be_checked": checkable}


def verdict(both, people, claimants):
    """The first line of the page's table that fits. both: numbers() of all copies and of the disease gene."""
    wrong, found = [x["wrong"] for x in both], [x["found"] for x in both]
    if any(x["interval"][0] > smn.WRONG for x in wrong) or any(x["interval"][1] < smn.FOUND for x in found):
        return "doesn't work"
    if people < PEOPLE or both[1]["right_claims"] + both[1]["wrong_claims"] < CLAIMS or claimants < CLAIMANTS:
        return "too little data"
    if any(x["share"] > smn.WRONG for x in wrong) or any(x["share"] < smn.FOUND for x in found):
        return "outside the limits, not settled"
    if all(x["interval"][1] <= smn.WRONG for x in wrong) and all(x["interval"][0] >= smn.FOUND for x in found):
        return "works in new people"
    return "within the limits, not shown"


def counts(person, first, named_only):
    """(right, wrong, checkable) of one person over all copies, and on the disease gene. A claim without a gene name
    is made on the disease gene, or left out with named_only."""
    out = []
    for gene in (None, first):
        mine = [r["class"] for r in person["rows"] if gene in (None, r["gene"])]
        claims = [person["claimed"][r["prediction_keys"][0]] for r in person["rows"] if r["class"] in smn.WRONG_CLAIM]
        wrong = sum((c is not None or not named_only) and gene in (None, c or first) for c in claims)
        out.append((mine.count("correct_copy"), wrong, sum(map(smn.in_reference, mine))))
    return out


def judge(people, first, named_only):
    each = [counts(p, first, named_only) for p in people]
    total, disease = ([c[i] for c in each] for i in range(2))
    claimants = sum(r + w > 0 for r, w, _ in disease)
    both, strict = ([numbers(x, level) for x in (total, disease)] for level in (LEVEL, LEVEL / GENES))
    return {"verdict": verdict(both, len(people), claimants),
            "works_for_all_seven_together_too": verdict(strict, len(people), claimants) == "works in new people",
            "all_copies": both[0], "disease_gene": both[1], "people_with_a_claim_on_the_disease_gene": few(claimants)}


def report(people, first):
    """people: {"rows": match.py's with "gene", "claimed": {call: gene or None}, "changes": the checkable ones,
    "wrong": [place of each wrong claim], "failed", "agrees", "unnamed", "dropped", "second": names by the next 40 kb
    of the copies of the disease gene, "converted": genes with a converted copy} for each person."""
    out = {"people": few(len(people)), "all_calls": judge(people, first, False),
           "named_calls_only": judge(people, first, True)}
    for why, rest in (("reading_failed", [p for p in people if not p["failed"]]),
                      ("molecules_show_other_genes", [p for p in people if p["agrees"]])):
        out[f"people_whose_{why}"] = few(len(people) - len(rest))
        if len(rest) < len(people):
            # no counts, and no shares without a few people: subtraction would show what these people carry
            got = judge(rest, first, False)
            out[f"without_people_whose_{why}"] = {"verdict": got["verdict"], **{
                k: {s: got[k][s] for s in ("wrong", "found")} for k in ("all_copies", "disease_gene")
                if len(people) - len(rest) >= FEW}}
    changes = set().union(*(p["changes"] for p in people))
    wrong, second = Counter(x for p in people for x in p["wrong"]), [s for p in people for s in p["second"] if s]
    on = [r["class"] for p in people if first in p["converted"] for r in p["rows"]
          if r["gene"] == first and smn.in_reference(r["class"])]
    return {**rounded(out), "different_changes": len(changes),
            "different_on_the_disease_gene": sum(c[0] == first for c in changes),
            "wrong_claims": sum(wrong.values()), "different_wrong_claims": len(wrong),
            "calls_without_a_gene_name": sum(p["unnamed"] for p in people),
            "calls_dropped_by_the_repair": sum(p["dropped"] for p in people),
            "disease_gene_copies_with_a_second_name": len(second),
            "of_these_with_another_name": sum(s != first for s in second),
            "disease_gene_changes_of_people_with_a_converted_copy_of_it": len(on),
            "of_these_found": on.count("correct_copy")}
