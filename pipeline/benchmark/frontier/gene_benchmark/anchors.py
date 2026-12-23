#!/usr/bin/env python3
"""B02 of the gene benchmark: how many long-read assemblies could name their SMN and CYP2D copies by place.

    anchors.py --donors ids.txt --out private/ --min-unique 5000 20000 100000

Reads the public HPRC Release 2 annotation and assembly checks (small files, no reads). For each haplotype it asks
whether all copies lie on one contig that crosses the duplicated block, reaches --min-unique bases of non-duplicated
sequence on both sides, and has no gap or flagged error in between. The answer is an upper limit for the reference: the
copies come from the CAT annotation, which can miss one, and FRONTIER_GENE_REFERENCE.md asks for more than this.
Per-person rows go to --out, which must be outside the repository. Only counts are printed.
"""
import argparse
import csv
import gzip
import http.client
import io
import re
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gene_benchmark.eligibility import outside_repo  # noqa: E402

BUCKET = "https://human-pangenomics.s3.amazonaws.com/"
QC = ("submissions/ca366a13-5bad-487b-8a57-97344e9aa0e4--HPRC_RELEASE_2_SUPPLEMENTARY_ASSEMBLY_QC/"
      "{d}/hprc_r2/assembly_qc/hmm_flagger/v1.2.1_")
NUCFLAG = ("submissions/5E9D3123-C9D3-47D4-8BB7-D82FF0DC84EA--HPRC_R2_QC_NUCFLAG/"
           "{d}/hprc_r2/assembly_qc/nucflag/v0.3.3_hifi/")
ASSEMBLY = "working/HPRC/{d}/assemblies/release2/"
GENES = {"SMN": ("SMN1", "SMN2"), "CYP2D6": ("CYP2D6", "CYP2D7")}
# role: (prefix, file name). @ is hap1 or pat for haplotype 1 and hap2 or mat for haplotype 2.
FILES = {
    "lengths": (ASSEMBLY, r"_@_hprc_r2_v1\.0\.1\.fa\.gz\.fai"),
    "gaps": (ASSEMBLY, r"_@_hprc_r2_v1\.0\.1\.gaps\.bed"),
    "segdups": (ASSEMBLY, r"_@_hprc_r2_v1\.0\.1\.segdups_eichler\.bed"),
    "genes": (ASSEMBLY, r"_@_hprc_r2_v1\.0\.1_cat_v1\.1\.gff3\.gz"),
    "flagger_hifi": (QC + "hifi/", r"conservative\.canonical\.no_Hap\.@\.bed"),
    "flagger_ont": (QC + "ont/", r"conservative\.canonical\.no_Hap\.@\.bed"),
    "mappable_hifi": (QC + "hifi/", r"mapq_ge_10\.cov_ge_4\.mappable\.@\.bed"),
    "mappable_ont": (QC + "ont/", r"mapq_ge_10\.cov_ge_4\.mappable\.@\.bed"),
    "nucflag": (NUCFLAG, r"_@_hprc_r2_v1\.0\.2\.nucflag\.bed"),
}
REASONS = ("missing_file", "gene_not_annotated", "copies_on_several_contigs", "unique_sequence_not_reached", "gap",
           "flagger_hifi", "flagger_ont", "nucflag", "passes")


def read_bed(lines):
    """{contig: [(start, end, name)]}; header, track and comment lines are skipped."""
    out = {}
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if len(f) >= 3 and f[1].isdigit():
            out.setdefault(f[0], []).append((int(f[1]), int(f[2]), f[3] if len(f) > 3 else ""))
    return out


def read_genes(lines):
    """{gene name: [(contig, start, end)]} for the genes of GENES, 0-based."""
    wanted, out = {g for gs in GENES.values() for g in gs}, {}
    for line in lines:
        if "\tgene\t" not in line:   # skips most of a file with millions of lines
            continue
        f = line.split("\t")
        if len(f) == 9 and f[2] == "gene":
            name = re.search(r"(?:^|;)gene_name=([^;\s]+)", f[8])
            if name and name[1] in wanted:
                out.setdefault(name[1], []).append((f[0], int(f[3]) - 1, int(f[4])))
    return out


def block_around(copies, segdups, min_unique):
    """The duplicated block that holds the copies. Unique stretches shorter than min_unique do not end it."""
    lo, hi = min(s for s, _ in copies), max(e for _, e in copies)
    merged = []
    for s, e in sorted([(s, e) for s, e, *_ in segdups] + [(lo, hi)]):
        if merged and s - merged[-1][1] < min_unique:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return next((s, e) for s, e in merged if s <= lo and hi <= e)


def judge(copies, data, min_unique):
    """The first reason a haplotype fails, or "passes". copies: [(contig, start, end)]."""
    if not copies:
        return "gene_not_annotated"
    contigs = {c for c, _, _ in copies}
    if len(contigs) > 1:
        return "copies_on_several_contigs"
    contig = contigs.pop()
    start, end = block_around([(s, e) for _, s, e in copies], data["segdups"].get(contig, []), min_unique)
    start, end = start - min_unique, end + min_unique
    if start < 0 or end > data["lengths"][contig]:
        return "unique_sequence_not_reached"

    def hit(role, names=""):
        return any(s < end and e > start and re.match(names, n) for s, e, n in data[role].get(contig, []))
    for role, reason, names in (("gaps", "gap", ""), ("flagger_hifi", "flagger_hifi", ""),
                                ("flagger_ont", "flagger_ont", ""), ("nucflag", "nucflag", "MISJOIN|COLLAPSE")):
        if hit(role, names):   # a HET mark is one doubtful base: it belongs in the mask, not in the anchor
            return reason
    return "passes"


def mappable_share(copies, mappable):
    """Share of the copies' bases that the checker could judge. An unflagged base outside it was never checked."""
    seen = sum(max(0, min(e, f) - max(s, t)) for c, s, e in copies for t, f, _ in mappable.get(c, []))
    return round(seen / sum(e - s for _, s, e in copies), 4)


def pick(names, pattern, hap):
    """The one file of a haplotype, or None. Two candidates stop the run, so the choice is never silent."""
    found = [n for n in names for h in (f"hap{hap}", ("pat", "mat")[hap - 1])
             if re.search(pattern.replace("@", h) + "$", n)]
    if len(found) > 1:
        raise ValueError(f"{len(found)} files match {pattern}")
    return found[0] if found else None


def get(url):
    for wait in (5, 30, None):
        try:
            with urllib.request.urlopen(url, timeout=300) as r:
                return r.read()
        except (OSError, http.client.HTTPException):
            if wait is None:
                raise
            time.sleep(wait)


def list_names(prefix):
    names, token = [], ""
    while True:
        q = {"list-type": "2", "prefix": prefix, **({"continuation-token": token} if token else {})}
        text = get(BUCKET + "?" + urllib.parse.urlencode(q)).decode()
        names += re.findall(r"<Key>([^<]+)</Key>", text)
        token = "".join(re.findall(r"<NextContinuationToken>([^<]+)<", text))
        if not token:
            return names


def find(donor, hap, files=FILES):
    """{role: key in the bucket or None} for one haplotype."""
    paths = {p: p.format(d=donor) for p in {p for p, _ in files.values()}}
    # some Release 2 assemblies, HPRC_PLUS, are kept in a second folder
    names = {p: list_names(k) or list_names(k.replace("working/HPRC/", "working/HPRC_PLUS/")) for p, k in paths.items()}
    return {role: pick(names[p], pattern, hap) for role, (p, pattern) in files.items()}


def load(donor, hap):
    """The parsed files of one haplotype, or None when one is missing."""
    keys = find(donor, hap)
    if None in keys.values():
        return None
    out = {}
    for role, key in keys.items():
        raw = io.BytesIO(get(BUCKET + urllib.parse.quote(key)))
        lines = io.TextIOWrapper(gzip.open(raw) if key.endswith(".gz") else raw)
        if role == "lengths":
            out[role] = {f[0]: int(f[1]) for f in (x.split("\t") for x in lines)}
        else:
            out[role] = read_genes(lines) if role == "genes" else read_bed(lines)
    if {c.split("#")[1] for c in out["lengths"]} != {str(hap)}:
        raise ValueError("the files belong to the other haplotype")
    return out


def rows_for(donor, hap, data, min_uniques):
    out = []
    for locus, genes in GENES.items():
        copies = [c for g in genes for c in data["genes"].get(g, [])] if data else []
        for m in min_uniques:
            out.append({
                "donor": donor, "haplotype": hap, "locus": locus, "min_unique": m, "annotated_copies": len(copies),
                "reason": judge(copies, data, m) if data else "missing_file",
                **{k: mappable_share(copies, data[k]) if copies else None for k in ("mappable_hifi", "mappable_ont")}})
    return out


def donor_rows(min_uniques, donor):
    return [r for hap in (1, 2) for r in rows_for(donor, hap, load(donor, hap), min_uniques)]


def summary(rows):
    """Counts only: haplotypes by first reason, and donors whose two haplotypes both pass."""
    out = {}
    for locus, m in sorted({(r["locus"], r["min_unique"]) for r in rows}):
        some = [r for r in rows if (r["locus"], r["min_unique"]) == (locus, m)]
        both = Counter(r["donor"] for r in some if r["reason"] == "passes")
        n = Counter(r["reason"] for r in some)
        out[locus, m] = {**{k: n[k] for k in REASONS}, "donors": len({r["donor"] for r in some}),
                         "donors_both_pass": sum(v == 2 for v in both.values())}
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--donors", type=Path, required=True, help="one ID per line; keep it private")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--min-unique", type=int, nargs="+", required=True)
    a = ap.parse_args()
    outside_repo(a.out, Path(__file__).resolve().parents[4])
    donors = sorted(set(a.donors.read_text().split()))
    with ProcessPoolExecutor() as pool:
        rows = [r for rs in pool.map(partial(donor_rows, a.min_unique), donors) for r in rs]
    a.out.mkdir(parents=True, exist_ok=True)
    with open(a.out / "anchors.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    for (locus, m), n in summary(rows).items():
        print(locus, m, *(f"{k}={v}" for k, v in n.items()))


if __name__ == "__main__":
    main()
