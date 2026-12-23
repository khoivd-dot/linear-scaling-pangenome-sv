#!/usr/bin/env python3
"""Compute estimate for a gene benchmark stage, from the measured 22q11.2 runs, and the check against its cost ceiling.

    budget.py --donors 4 --loci 2 --graph-replicates 2 --usd-per-vcpu-hour 0.0655 --fixed-usd 12 --ceiling-usd 50

The unit costs are job hours of runs 46495187304 (graph build) and 48834212284 (reads, index, genotyping) in
docs/results/gene_benchmark/baseline.json. They are a planning proxy: neither gene has been measured yet. Prices are
arguments because they change. Exits 1 when the estimate, retries included, does not fit in the ceiling less a reserve.
"""
import argparse
import json
import os
import sys

BASELINE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "..", "docs", "results",
                        "gene_benchmark", "baseline.json")


def unit_costs(path=BASELINE):
    m = json.load(open(path))["measured_compute"]
    build, geno = m["runs"]["46495187304"], m["runs"]["48834212284"]
    people = geno["genotype"]["jobs"]
    v = m["vcpu_per_job"]
    return {"graph_build": v * build["ho-build"]["job_hours"],                            # one locus, 40 haplotypes
            "panel_index": v * (geno["index deconstruct"]["job_hours"] + geno["index pathwalk"]["job_hours"]),
            "reads_per_donor": v * geno["reads"]["job_hours"] / people,                   # whole-genome 30x stream
            "genotype_per_donor": v * geno["genotype"]["job_hours"] / people}             # both panels, one locus


def estimate(donors, loci, graph_replicates, usd_per_vcpu_hour, fixed_usd=0.0, retry_factor=2.0, units=None):
    """vCPU hours and cost. Reads are streamed once per donor and shared by every locus and arm."""
    u = units or unit_costs()
    parts = {"graph_build": u["graph_build"] * loci * graph_replicates,
             "panel_index": u["panel_index"] * loci * graph_replicates,
             "reads": u["reads_per_donor"] * donors,
             "genotype": u["genotype_per_donor"] * donors * loci * graph_replicates}
    hours = sum(parts.values()) * retry_factor
    return {"vcpu_hours_by_part": {k: round(x, 1) for k, x in parts.items()}, "retry_factor": retry_factor,
            "vcpu_hours": round(hours, 1), "usd": round(hours * usd_per_vcpu_hour + fixed_usd, 2)}


def fits(usd, ceiling_usd, spent_usd=0.0, reserve=0.2):
    """True when the estimate fits in what is left of the ceiling after holding back `reserve` of it."""
    return spent_usd + usd <= ceiling_usd * (1 - reserve)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--donors", type=int, required=True)
    ap.add_argument("--loci", type=int, required=True)
    ap.add_argument("--graph-replicates", type=int, required=True)
    ap.add_argument("--usd-per-vcpu-hour", type=float, required=True)
    ap.add_argument("--fixed-usd", type=float, default=0.0, help="disk, storage and transfer")
    ap.add_argument("--retry-factor", type=float, default=2.0)
    ap.add_argument("--ceiling-usd", type=float, required=True)
    ap.add_argument("--spent-usd", type=float, default=0.0)
    a = ap.parse_args()
    e = estimate(a.donors, a.loci, a.graph_replicates, a.usd_per_vcpu_hour, a.fixed_usd, a.retry_factor)
    e["fits_ceiling"] = fits(e["usd"], a.ceiling_usd, a.spent_usd)
    print(json.dumps(e, indent=1))
    return 0 if e["fits_ceiling"] else 1


if __name__ == "__main__":
    sys.exit(main())
