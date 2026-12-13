"""Frontier diagnosis step 1a summary (docs/frontier/FRONTIER_GENOTYPING_NEXT.md).

    diagnose.py summarize RES_DIR OUT.json [--realistic docs/results/frontier_runs/frontier_realistic_combined.json]

RES_DIR holds diagnose.sh outputs for every person: score_<S>_<arm>_<panel>.json (truvari, heldout.py score),
vcfeval_<S>_<arm>_<panel>.json, pangenie_<S>_<arm>_<panel>.log, vcfeval_<S>_nygc.json, diag_<S>.json.
Arms A and C, plus the fix arms AM, CM and Cc of a MASKED_INDEX run. Per person and arm: PanGenie's k-mer abundance peak, outside-SD truvari recall and genotype concordance, in-SD and
outside-SD vcfeval genotype-match F1; the NYGC 30x calls scored against the same truth; the realistic test's own
numbers (arm C) from --realistic for people whose shards had expired. Gate (fixed before the run): an arm "recovers"
if the standard panel's outside-SD truvari genotype concordance is at least 0.95.
"""
import argparse
import glob
import json
import os
import re

GATE = 0.95
PANELS = ("deconstruct", "pathwalk")


def peak(log):
    m = re.findall(r"Computed kmer abundance peak: (\d+)", open(log).read()) if os.path.exists(log) else []
    return int(m[-1]) if m else None


def metrics(score, ve):
    a = (score or {}).get("all", {})
    g = a.get("genotype", {})
    return {"truvari_other_recall": a.get("other", {}).get("recall"),
            "truvari_other_gt_concordance": g.get("other", {}).get("concordance"),
            "truvari_sd_f1": a.get("sd", {}).get("f1"),
            "vcfeval_sd_f1": (ve or {}).get("sd", {}).get("f1"),
            "vcfeval_other_f1": (ve or {}).get("other", {}).get("f1")}


def load(path):
    return json.load(open(path)) if os.path.exists(path) else None


def summarize(res, out, realistic=None):
    rc = load(realistic)["samples"] if realistic else {}
    people = sorted(os.path.basename(p)[5:-5] for p in glob.glob(os.path.join(res, "**", "diag_*.json"), recursive=True))
    find = lambda name: next(iter(glob.glob(os.path.join(res, "**", name), recursive=True)), "")  # noqa: E731
    rows = {}
    for s in people:
        r = {"diag": load(find(f"diag_{s}.json")), "arms": {}}
        for arm in dict.fromkeys(["A", "C"] + list((r["diag"] or {}).get("arms", []))):   # + fix arms AM, CM, Cc
            pan = {}
            for p in PANELS:
                n = f"{s}_{arm}_{p}"
                sc, ve = load(find(f"score_{n}.json")), load(find(f"vcfeval_{n}.json"))
                if sc is None and ve is None:
                    continue
                pan[p] = dict(metrics(sc, ve), kmer_abundance_peak=peak(find(f"pangenie_{n}.log")))
            if not pan and arm == "C" and s in rc:   # the realistic run's numbers; no PanGenie log was kept then
                pan = {p: dict(metrics(rc[s][p].get("score"), rc[s][p].get("vcfeval")), kmer_abundance_peak=None,
                               source="frontier_realistic_combined.json") for p in PANELS if p in rc[s]}
            if pan:
                c = pan.get("deconstruct", {}).get("truvari_other_gt_concordance")
                pan["recovers"] = None if c is None else c >= GATE
                r["arms"][arm] = pan
        ny = load(find(f"vcfeval_{s}_nygc.json"))
        r["nygc_vs_truth"] = None if ny is None else {z: ny.get(z, {}).get("f1") for z in ("sd", "other", "total")}
        rows[s] = r
    d = {"gate": f"standard panel outside-SD truvari genotype concordance >= {GATE}", "people": rows}
    json.dump(d, open(out, "w"), indent=1)
    for s, r in rows.items():
        cells = []
        for arm, pan in r["arms"].items():
            x = pan.get("deconstruct", {})
            cells.append(f"{arm}: peak {x.get('kmer_abundance_peak')} gtconc {x.get('truvari_other_gt_concordance')} "
                         f"recall {x.get('truvari_other_recall')} recovers {pan.get('recovers')}")
        print(s, " | ".join(cells), "| NYGC vs truth", r["nygc_vs_truth"])
    return d


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("summarize"); m.add_argument("res_dir"); m.add_argument("out"); m.add_argument("--realistic")
    a = ap.parse_args(argv)
    summarize(a.res_dir, a.out, a.realistic)


if __name__ == "__main__":
    main()
