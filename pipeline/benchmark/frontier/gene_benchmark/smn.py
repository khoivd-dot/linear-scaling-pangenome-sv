#!/usr/bin/env python3
"""B04: SMN1/SMN2 specialist output as shared prediction rows, and the SMN rules those rows need.

    from gene_benchmark import smn
    smn.parse_smncopynumbercaller(PATH, SAMPLES, RUN_ID)   its .json, or its .tsv (which lacks QC and no-call reasons)
    smn.parse_parascopy(PATH, SAMPLES, RUN_ID)             its res.samples.bed or .bed.gz, GRCh38
    smn.parse_paraphase(PATHS, RUN_ID)                     its per-sample .json; PATHS maps specimen_key to a path or None
    smn.execution_rows(ROWS)                               the matching execution table

SAMPLES maps every sample name the run was given to its specimen_key. Each sample yields one row per SMN endpoint. A
sample the caller dropped is "failed", an endpoint it does not report is "unsupported", and a name not in SAMPLES
stops the parse. Rows hold individual calls, so they stay in the private workspace.

Four things that are easy to mix up are kept apart:
  exon-block total   smn.block_dosage, SMN1 and SMN2 together, as measured
  gene count         smn.gene_cn; which exons define it is in smn_capabilities.csv
  exon 7 marker      c.840 C or T, a base that conversion can move between the genes, so never a gene location
  gene location      place_variant(), only from molecules that reach a flank unique to one gene
The caller's isSMA, isCarrier and g.27134T>G fields are not translated: two SMN1 copies may be 1+1 or 2+0.
"""
import csv
import gzip
import hashlib
import json
import math
import re

from . import schema

ENDPOINTS = tuple(e for e, v in schema.ENDPOINTS.items() if v[0] == "SMN")
GENES, BLOCKS = ("SMN1_full", "SMN2_full", "SMN_partial"), ("exon1_6", "exon7_8")

# ---- SMNCopyNumberCaller v1.1.2 (7fc5ca5) ----
MAX_MAD = 0.11      # smn_caller.py MAD_THRESHOLD: above it the caller warns and still calls
MIN_DEPTH = 30.0    # README: "standard WGS sequencing depth (>=30X)"; the caller does not check it
NO_CALL = {"Ambiguous": "sites_ambiguous", "SpliceDisagree": "splice_site_disagrees", "FLCNnoCall": "exon7_8_depth_no_call"}
PASS = ("PASS:Majority", "PASS:AgreeWithSum")
JSON_FIELDS = {"SMN1": "SMN1", "SMN2": "SMN2", "SMN2delta78": "partial", "Total_CN_raw": "exon1_6",
               "Full_length_CN_raw": "exon7_8", "Info": "info", "Coverage_MAD": "mad", "Median_depth": "depth"}
TSV_FIELDS = {"SMN1_CN": "SMN1", "SMN2_CN": "SMN2", "SMN2delta7-8_CN": "partial", "Total_CN_raw": "exon1_6",
              "Full_length_CN_raw": "exon7_8"}

# ---- Paraphase v4.1.0 (39bfb9f) ----
PARAPHASE_MIN_DEPTH = 20.0   # README: "we recommend >20X"; below it a single haplotype gets no count

# ---- Parascopy (cn_output.md at 3b966c7) ----
MIN_QUAL = 20       # the threshold its documentation recommends
# Exons as 0-based half-open GRCh38 chr5 intervals: Ensembl 112 MANE Select ENST00000380707 (SMN1) and ENST00000380743
# (SMN2). Nine exons under the usual numbering 1, 2a, 2b, 3, 4, 5, 6, 7, 8.
EXONS = {
    "SMN1": ((70925086, 70925184), (70938838, 70938910), (70941388, 70941508), (70942357, 70942558), (70942717, 70942870),
             (70944657, 70944753), (70946065, 70946176), (70951940, 70951994), (70952438, 70953015)),
    "SMN2": ((70049668, 70049766), (70063414, 70063486), (70065964, 70066084), (70066933, 70067134), (70067293, 70067446),
             (70069234, 70069330), (70070640, 70070751), (70076520, 70076574), (70077018, 70077595)),
}
BLOCK_EXONS = {"exon1_6": slice(0, 7), "exon7_8": slice(7, 9)}


def _read(path):
    """Text of a native file, and the digest of its bytes as delivered."""
    with open(path, "rb") as fh:
        raw = fh.read()
    return (gzip.decompress(raw) if str(path).endswith(".gz") else raw).decode(), hashlib.sha256(raw).hexdigest()


def _row(run_id, specimen, arm, replicate, endpoint, digest, status, reason, value=None, alternatives=None, flags=None):
    kind_ok = value is not None and None not in value.values() and not alternatives
    resolution = {"unsupported": "out_of_scope", "called": "resolved" if kind_ok else "partial"}.get(status, "unresolved")
    return schema.validate("prediction", dict(
        dict.fromkeys(schema.NULLABLE["prediction"]), schema_version=schema.SCHEMA_VERSION, run_id=run_id,
        specimen_key=specimen, locus="SMN", endpoint=endpoint, arm=arm, replicate=replicate, prediction_key="sample",
        status=status, value=value, alternatives=alternatives, copy_level="none", resolution=resolution,
        scope="not_applicable", reason_code=reason, qc_flags=flags, native_digest=digest))


def _rows(run_id, arm, replicate, digest, samples, parsed, reported=("smn.block_dosage", "smn.gene_cn")):
    """One row per sample and SMN endpoint. PARSED: native name -> {endpoint: (value, alternatives, reasons, qc_flags)}."""
    if not samples or len(set(samples.values())) != len(samples):
        raise ValueError("SAMPLES is empty or gives two names the same specimen_key")
    if set(parsed) - set(samples):
        raise ValueError(f"{len(set(parsed) - set(samples))} sample(s) in the output were not in SAMPLES")
    out = []
    for name, specimen in samples.items():
        for e in ENDPOINTS:
            args = (run_id, specimen, arm, replicate, e, digest)
            if e not in reported:
                out.append(_row(*args, "unsupported", "endpoint_not_reported"))
            elif name not in parsed:
                out.append(_row(*args, "failed", "missing_from_output"))
            else:
                value, alternatives, reasons, flags = parsed[name][e]
                called = any(x is not None for x in value.values())
                out.append(_row(*args, "called" if called else "no_call", ";".join(dict.fromkeys(reasons)) or None,
                                value if called else None, alternatives, flags or None))
    return schema.validate_table("prediction", out)


def execution_rows(rows):
    """The execution table for prediction rows made here, where every planned cell already has exactly one row."""
    keys, rest = schema.TABLES["execution"]
    return schema.validate_table("execution", [{f: r[f] for f in schema.COMMON + keys + rest} for r in rows])


# ---- SMNCopyNumberCaller ----
def _unique(pairs):
    d = dict(pairs)
    if len(d) != len(pairs):
        raise ValueError("duplicate key in caller JSON")
    return d


def _count(x):
    if x is None or (type(x) is int and x >= 0):
        return x
    raise ValueError(f"not a copy number: {x!r}")


def _smncnc_sample(r):
    flags, reasons = [], []
    if "mad" in r:
        flags += ["uneven_coverage"] if not r["mad"] <= MAX_MAD else []        # "not <=" also flags a NaN
        flags += ["below_documented_depth"] if not r["depth"] >= MIN_DEPTH else []
        if r["info"] not in PASS and r["info"] not in NO_CALL:
            raise ValueError(f"unknown Info {r['info']!r}")
    else:
        flags.append("qc_not_reported")
    # With exons 7-8 depth uncallable and no SMN1 reads, the caller gives SMN1 = 0 and a range such as "3-4" for SMN2.
    span = re.fullmatch(r"(\d+)-(\d+)", r["SMN2"]) if isinstance(r["SMN2"], str) else None
    value = dict(zip(GENES, (_count(r["SMN1"]), None if span else _count(r["SMN2"]), _count(r["partial"]))))
    alternatives = [dict(value, SMN2_full=n) for n in range(int(span[1]), int(span[2]) + 1)] if span else None
    if value["SMN1_full"] is None or value["SMN2_full"] is None:
        reasons.append(NO_CALL.get(r.get("info"), "reason_not_reported"))
    elif value["SMN_partial"] is None:
        reasons.append("exon1_6_depth_no_call")
    # The caller caps the exon 7-8 count at the exon 1-6 count without saying so. The raw depths still show it.
    full = None if None in (value["SMN1_full"], value["SMN2_full"]) else value["SMN1_full"] + value["SMN2_full"]
    total = None if None in (full, value["SMN_partial"]) else full + value["SMN_partial"]
    if any(n is not None and abs(n - r[b]) > 0.5 for n, b in ((total, "exon1_6"), (full, "exon7_8"))):
        reasons.append("count_differs_from_depth")
    return {"smn.gene_cn": (value, alternatives, reasons, flags),
            "smn.block_dosage": ({b: r[b] for b in BLOCKS}, None, [], flags)}


def parse_smncopynumbercaller(path, samples, run_id, replicate=0):
    text, digest = _read(path)
    if str(path).endswith(".json"):
        native = json.loads(text, object_pairs_hook=_unique)
        fields = JSON_FIELDS
    else:
        rows = [line.split("\t") for line in text.splitlines()]
        head = rows[0] if rows else []
        if any(len(r) != len(head) for r in rows) or len({r[0] for r in rows}) != len(rows) or head[:1] != ["Sample"]:
            raise ValueError("malformed caller TSV or duplicate sample")
        num = lambda x: None if x == "None" else int(x) if x.isdigit() else x  # noqa: E731
        native = {r[0]: {k: float(v) if k.endswith("CN_raw") and k != "SMN1_CN_raw" else num(v)
                         for k, v in zip(head, r)} for r in rows[1:]}
        fields = TSV_FIELDS
    parsed = {}
    for name, r in native.items():
        if set(fields) - set(r):
            raise ValueError(f"caller output lacks {sorted(set(fields) - set(r))}")
        parsed[name] = _smncnc_sample({v: r[k] for k, v in fields.items()})
    return _rows(run_id, "S:smncopynumbercaller", replicate, digest, samples, parsed)


# ---- Parascopy ----
def _hits(gene, start, end):
    return start < EXONS[gene][-1][1] and end > EXONS[gene][0][0]


def _parascopy_segment(r, gene):
    """(aggregate CN or None, {gene: CN or None}, reason or None) of one output line whose main region is on GENE."""
    other = "SMN2" if gene == "SMN1" else "SMN1"
    hom = [re.fullmatch(r"(?:chr)?(\w+):(\d+)-(\d+):[+-]", h) for h in r["homologous_regions"].split(",")]
    if len(hom) != 1 or not hom[0] or hom[0][1] != "5" or not _hits(other, int(hom[0][2]) - 1, int(hom[0][3])):
        return None, {}, "copies_outside_smn1_smn2"     # the total would count something else, or not count both genes
    if r["agCN_filter"] != "PASS":
        return None, {}, "aggregate_filter"
    if not r["agCN"].isdigit():
        return None, {}, "aggregate_not_a_count"        # '*', '<N' or '>N'
    if not float(r["agCN_qual"]) >= MIN_QUAL:
        return None, {}, "aggregate_low_quality"
    cns, quals = r["psCN"].split(","), r["psCN_qual"].split(",")
    if not len(cns) == len(quals) == 2:
        raise ValueError("psCN does not list one value per gene")
    ok = [r["psCN_filter"] == "PASS" and c.isdigit() and q.isdigit() and int(q) >= MIN_QUAL for c, q in zip(cns, quals)]
    return int(r["agCN"]), {g: int(c) if k else None for g, c, k in zip((gene, other), cns, ok)}, None


def _parascopy_block(segments, gene, block):
    """One aggregate and one per-gene CN for a block, only if every base of its exons has the same value."""
    seen = []
    for a, b in EXONS[gene][BLOCK_EXONS[block]]:
        at = a
        for start, end, seg in segments:
            if start < b and end > a:
                if start > at:
                    break
                at = max(at, end)
                seen.append(seg)
        if at < b:
            return None, {}, ["exons_not_covered"]
    reasons = [s[2] for s in seen if s[2]]
    if reasons:
        return None, {}, reasons
    one = lambda values: values.pop() if len(values) == 1 else None  # noqa: E731
    total = one({s[0] for s in seen})
    return total, {g: one({s[1][g] for s in seen}) for g in EXONS}, ["segments_disagree"] if total is None else []


def parse_parascopy(path, samples, run_id, replicate=0):
    text, digest = _read(path)
    lines = [x for x in text.splitlines() if not x.startswith("##")]
    if not lines or not lines[0].startswith("#chrom\t"):
        raise ValueError("not a Parascopy res.samples.bed file")
    by_sample, genes = {}, set()
    for r in csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE):
        start, end = int(r["start"]), int(r["end"])
        gene = next((g for g in EXONS if r["#chrom"] in ("5", "chr5") and _hits(g, start, end)), None)
        if gene:
            genes.add(gene)
            by_sample.setdefault(r["sample"], []).append((start, end, _parascopy_segment(r, gene)))
    if len(genes) != 1:
        raise ValueError(f"need one SMN main region on GRCh38, found {sorted(genes) or 'none'}")
    gene, parsed = genes.pop(), {}
    for name, segs in by_sample.items():
        segs.sort(key=lambda s: s[:2])
        blocks = {b: _parascopy_block(segs, gene, b) for b in BLOCKS}
        cn, why = blocks["exon7_8"][1], blocks["exon7_8"][2]
        value = {"SMN1_full": cn.get("SMN1"), "SMN2_full": cn.get("SMN2"), "SMN_partial": None}
        gene_why = (why or ["gene_cn_uncertain"]) if None in (value["SMN1_full"], value["SMN2_full"]) else []
        parsed[name] = {
            "smn.block_dosage": ({b: v[0] for b, v in blocks.items()}, None, [w for v in blocks.values() for w in v[2]], None),
            "smn.gene_cn": (value, None, gene_why + ["partial_copies_not_reported"], None)}
    return _rows(run_id, "S:parascopy", replicate, digest, samples, parsed)


# ---- Paraphase ----
def parse_paraphase(paths, run_id, replicate=0):
    """Counts of phased HiFi haplotypes. It names a haplotype SMN1 or SMN2 by c.840 alone, so no row gets a gene location."""
    out = []
    for specimen, path in paths.items():
        digest, parsed = None, {}
        if path is not None:
            text, digest = _read(path)
            call = json.loads(text, object_pairs_hook=_unique).get("smn1")
            if call is not None:
                info, depth = call["region_specific_info"], call["genome_depth"]
                low = call["failed_for_coverage"]
                value = dict(zip(GENES, (None if low else _count(info[k]) for k in ("smn1_cn", "smn2_cn", "smn_del78_cn"))))
                flags = (["qc_not_reported"] if depth is None else
                         ["below_documented_depth"] if not depth >= PARAPHASE_MIN_DEPTH else [])
                flags += ["identical_copies_inferred_from_depth"] if call["two_copy_haplotypes"] else []
                reasons = ["region_coverage_too_low"] if low else ["one_or_two_copies"] if None in value.values() else []
                parsed[specimen] = {"smn.gene_cn": (value, None, reasons, flags)}
        out += _rows(run_id, "S:paraphase", replicate, digest, {specimen: specimen}, parsed, ("smn.gene_cn",))
    return out


# ---- rules ----
def expected_blocks(gene_cn, structures_checked):
    """Block totals a gene_cn value predicts: x+y+z over exons 1-6 and x+y over exons 7-8, else None.

    STRUCTURES_CHECKED must be True only when independent evidence shows that every copy is full length or lacks exactly
    exons 7-8. There is deliberately no inverse: many gene counts share one pair of totals.
    """
    x, y, z = (gene_cn[g] for g in GENES)
    if structures_checked is not True or None in (x, y, z):
        return None
    return {"exon1_6": x + y + z, "exon7_8": x + y}


def whole_copies(measured, max_distance):
    """Nearest whole count for a measured dosage, or None in the gray zone.

    MAX_DISTANCE is fixed before scoring from the assay's own controls. The prediction is not an argument, so a gray value
    can never be rounded towards agreement.
    """
    if not (0 < max_distance < 0.5 and 0 <= measured < math.inf):
        raise ValueError("needs a finite dosage and 0 < max_distance < 0.5")
    n = math.floor(measured + 0.5)
    return n if abs(measured - n) <= max_distance else None


def place_variant(molecules, min_molecules):
    """Which gene carries a variant, from the molecules that carry it.

    MOLECULES: molecule id -> {"flank": the genes whose unique flank it reaches, "marker": its c.840 base "C", "T" or None}.
    Only a flank can place a variant. A marker alone leaves the gene unresolved, and a marker that disagrees with the flank
    is reported as a possible conversion while the flank decides. MIN_MOLECULES comes from the reference controls.
    """
    if type(min_molecules) is not int or min_molecules < 1:
        raise ValueError("min_molecules must be a positive whole number")
    flanks, markers = [], set()
    for m in molecules.values():
        found = set(m["flank"])
        if found - set(EXONS) or m["marker"] not in ("C", "T", None):
            raise ValueError(f"bad molecule {m!r}")
        flanks += [found] if found else []
        markers |= {m["marker"]} - {None}
    genes = set().union(*flanks)
    marker = markers.pop() if len(markers) == 1 else "mixed" if markers else None
    if len(genes) == 1 and len(flanks) >= min_molecules:
        gene = genes.pop()
        moved = marker is not None and marker != {"SMN1": "C", "SMN2": "T"}[gene]
        return dict(copy_key=gene, copy_level="paralog", resolution="resolved", exon7_marker=marker,
                    reason_code="marker_disagrees_with_flank" if moved else None)
    reason = ("conflicting_flanks" if len(genes) > 1 else "too_few_molecules" if genes else
              "marker_only" if marker else "no_distinguishing_evidence")
    return dict(copy_key=None, copy_level="none", resolution="unresolved", exon7_marker=marker, reason_code=reason)
