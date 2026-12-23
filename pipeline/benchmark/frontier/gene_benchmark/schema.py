#!/usr/bin/env python3
"""Frozen names and row contracts shared by every gene_benchmark module (docs/frontier/FRONTIER_GENE_BENCHMARK.md).

    from gene_benchmark import schema
    schema.validate("prediction", row)          one row (a dict, one JSON Lines record); returns it or raises SchemaError
    schema.validate_table("prediction", rows)   the same for a whole table, and rejects duplicate keys

Every field of a table must be present in every row. A field whose value is unknown is None, and only the fields in
NULLABLE may be None, so a forgotten field and an unknown value never look the same.
Coordinates are 0-based half-open.

Conventions for event rows:
  - one unit is one change on one paralog, so the same change on SMN1 and on SMN2 is two units;
  - `variant` names the change also when it is absent or not called;
  - `dose` counts the physical copies that carry it;
  - `haplotypes` lists the labels within `phase_set` that carry it, ["*"] for all of them, None when unphased.

Renaming or removing anything here needs a new SCHEMA_VERSION and a line in docs/frontier/FRONTIER_GENE_BENCHMARK.md.
"""
import re

SCHEMA_VERSION = "1"


class SchemaError(ValueError):
    pass


# ---- arms ----
# id: (file-safe slug, role, what it is)
ARMS = {
    "A": ("A", "control", "vg deconstruct and its documented filters on the fixed graph"),
    "B": ("B", "control", "path-walk export of the same graph"),
    "C": ("C", "control", "direct assembly-to-reference alignment of the same donors, no graph"),
    "A+": ("A_plus", "readout", "panel A with the shared copy-evidence readout on held-out WGS"),
    "B+": ("B_plus", "readout", "panel B with the shared copy-evidence readout on held-out WGS"),
    "C+": ("C_plus", "readout", "panel C with the shared copy-evidence readout on held-out WGS"),
    "D": ("D", "exploratory", "overlap-preserving candidate from the original plan"),
    "E": ("E", "exploratory", "regional candidate from the original plan"),
    "S:smncopynumbercaller": ("S_smncopynumbercaller", "specialist", "SMNCopyNumberCaller"),
    "S:paraphase": ("S_paraphase", "specialist", "Paraphase (HiFi; supporting evidence)"),
    "S:parascopy": ("S_parascopy", "specialist", "Parascopy (aggregate dosage)"),
    "S:cyrius": ("S_cyrius", "specialist", "Cyrius"),
    "S:aldy": ("S_aldy", "specialist", "Aldy"),
    "S:stargazer": ("S_stargazer", "specialist", "Stargazer"),
}
PRIMARY_CONTRAST = ("B+", "A+")   # benefit is B+ minus A+

# ---- loci and physical copies ----
# A copy key is a gene location. An exon 7 marker type is never a copy key.
COPY_KEYS = {
    "SMN": ("SMN1", "SMN2"),
    "CYP2D6": ("CYP2D6", "CYP2D7", "CYP2D6::CYP2D7", "CYP2D7::CYP2D6"),   # hybrids written 5' gene::3' gene
}
LOCI = tuple(COPY_KEYS)

# ---- endpoints ----
# id: locus, value type, components (counts and dosage only; None = named by the locus module)
ENDPOINTS = {
    "smn.small_variant": ("SMN", "event", None),        # primary: paralog-resolved nonreference small variants
    "smn.sv": ("SMN", "event", None),
    "smn.block_dosage": ("SMN", "dosage", ("exon1_6", "exon7_8")),   # SMN1 + SMN2 together, measured decimals
    "smn.gene_cn": ("SMN", "counts", ("SMN1_full", "SMN2_full", "SMN_partial")),
    "smn.phase": ("SMN", "haplotype_pair", None),       # copies on each homolog; 1+1 and 2+0 differ
    "cyp2d6.small_variant": ("CYP2D6", "event", None),
    "cyp2d6.sv": ("CYP2D6", "event", None),
    "cyp2d6.region_cn": ("CYP2D6", "counts", None),
    "cyp2d6.structure": ("CYP2D6", "haplotype_pair", None),   # ordered segments, hybrids and tandems
    "cyp2d6.diplotype": ("CYP2D6", "haplotype_pair", None),   # ordered star alleles; a deletion is ["*5"]
}
PRIMARY_ENDPOINT = "smn.small_variant"
EMPTY_HAPLOTYPE_OK = ("smn.phase",)

# ---- states ----
PREDICTION_STATUS = ("called", "no_call", "unsupported", "failed")   # a confident absence is "called"
RESOLUTION = ("resolved", "partial", "unresolved", "out_of_scope")
COPY_LEVEL = ("none", "paralog", "physical_copy", "haplotype")       # the finest copy identity supported
SITE_STATE = ("ref", "alt", "het_unphased", "missing", "not_callable", "deleted", "complex")
PARTITION = ("panel", "development", "calibration", "final", "quarantine")
EVIDENCE = ("independent_phased", "independent_dosage", "source_assembly", "shared_molecules", "synthetic")
INDEPENDENT_EVIDENCE = ("independent_phased", "independent_dosage")  # the only ones that can support an accuracy claim
FLOW = ("candidate", "permission_cleared", "same_specimen_confirmed", "wgs_usable", "orthogonal_evidence_available",
        "copy_resolved", "family_cleared", "eligible", "attempted", "returned", "scored")
LOSS = ("excluded_before_enrollment", "technical_failure", "unresolved_reference")
BACKEND = ("kaggle", "gcp", "local_synthetic")   # experiments run on Kaggle or Google Cloud, fixtures anywhere
RUN_STATUS = ("succeeded", "failed", "cancelled")

# ---- tables: key fields, then the other required fields (kit templates/PRIVATE_CONTRACTS.md) ----
TABLES = {
    "identity": (("source", "source_key"),
                 ("donor_key", "specimen_key", "family_cluster", "linkage_evidence", "permission", "prior_exposure",
                  "review_state")),
    "eligibility": (("specimen_key", "locus", "endpoint"),
                    ("partition", "panel_id", "build_digest", "assay", "coverage_policy", "eligibility", "loss",
                     "exclusion_reason", "permission_id")),
    "reference": (("specimen_key", "locus", "endpoint", "unit_key"),
                  ("callable_mask_id", "evidence", "evidence_group", "dependence", "resolution", "class", "value",
                   "variant", "dose", "copy_key", "copy_level", "phase_set", "haplotypes", "version", "uncertainty")),
    "prediction": (("specimen_key", "locus", "endpoint", "arm", "replicate", "prediction_key"),
                   ("status", "value", "alternatives", "variant", "dose", "copy_key", "copy_level", "resolution",
                    "phase_set", "haplotypes", "confidence", "scope", "reason_code", "qc_flags", "native_digest")),
    # one row per planned cell, so "ran and found nothing" never looks like a missing job
    "execution": (("specimen_key", "locus", "endpoint", "arm", "replicate"), ("status", "reason_code")),
    "match": (("specimen_key", "locus", "endpoint", "arm", "replicate", "event_group"),
              ("truth_keys", "prediction_keys", "equivalence_rule", "class", "location_supported", "copy_supported",
               "dosage_supported", "phase_supported", "evidence_state")),
    "review": (("random_review_key", "reviewer_key"),
               ("sampling_stratum", "inclusion_probability", "independent_evidence_group", "blinded_vote",
                "resolution", "reason", "third_vote")),
    "run": (("arm", "replicate", "partition", "locus", "attempt"),
            ("backend", "commit", "caller_digest", "input_manifest_digest", "config_digest", "reference_digest",
             "start", "end", "cpu_hours", "peak_memory_gb", "storage_gb", "transfer_gb", "cost_usd", "status",
             "retry_of", "output_digest")),
    "release": (("claim_id",),
                ("registration_digest", "result_id", "number_source", "unit", "numerator", "denominator",
                 "uncertainty", "limitations", "decision", "release_review")),
}
COMMON = ("schema_version", "run_id")

_ENUMS = {
    "identity": {},
    "eligibility": {"locus": LOCI, "endpoint": tuple(ENDPOINTS), "partition": PARTITION, "eligibility": FLOW, "loss": LOSS},
    "reference": {"locus": LOCI, "endpoint": tuple(ENDPOINTS), "evidence": EVIDENCE, "resolution": RESOLUTION,
                  "copy_level": COPY_LEVEL, "class": ("positive", "negative", "unknown")},
    "prediction": {"locus": LOCI, "endpoint": tuple(ENDPOINTS), "arm": tuple(ARMS), "status": PREDICTION_STATUS,
                   "copy_level": COPY_LEVEL, "resolution": RESOLUTION,
                   "scope": ("in_panel", "out_of_panel", "not_applicable", "unknown")},
    "execution": {"locus": LOCI, "endpoint": tuple(ENDPOINTS), "arm": tuple(ARMS), "status": PREDICTION_STATUS},
    "match": {"locus": LOCI, "endpoint": tuple(ENDPOINTS), "arm": tuple(ARMS)},
    "review": {"resolution": RESOLUTION},
    "run": {"arm": tuple(ARMS), "partition": PARTITION, "locus": LOCI, "backend": BACKEND, "status": RUN_STATUS},
    "release": {},
}
NULLABLE = {
    "identity": {"family_cluster", "linkage_evidence", "prior_exposure"},
    "eligibility": {"partition", "panel_id", "build_digest", "assay", "coverage_policy", "loss", "exclusion_reason", "permission_id"},
    "reference": {"value", "variant", "dose", "copy_key", "phase_set", "haplotypes", "callable_mask_id", "uncertainty", "dependence"},
    "prediction": {"value", "alternatives", "variant", "dose", "copy_key", "phase_set", "haplotypes", "confidence",
                   "reason_code", "qc_flags", "native_digest"},
    "execution": {"reason_code"},
    "match": {"location_supported", "copy_supported", "dosage_supported", "phase_supported"},   # None = not assessable
    "review": {"reason", "third_vote", "blinded_vote"},
    "run": {"end", "cpu_hours", "peak_memory_gb", "storage_gb", "transfer_gb", "cost_usd", "retry_of", "output_digest",
            "caller_digest"},
    "release": {"numerator", "denominator", "uncertainty"},
}
VARIANT_FIELDS = ("build", "contig", "start", "end", "ref", "alt", "strand")
_DNA = re.compile(r"[ACGTN]*\Z")
_SHA256 = re.compile(r"[0-9a-f]{64}\Z")


def _need(ok, msg):
    if not ok:
        raise SchemaError(msg)


def _int(x):
    return type(x) is int and x >= 0


def _labels(x):
    return isinstance(x, list) and all(isinstance(t, str) and t for t in x)


def check_variant(v):
    """Sequence-resolved, 0-based half-open, alleles on the + strand; strand is the gene copy's strand."""
    _need(isinstance(v, dict) and set(v) == set(VARIANT_FIELDS), f"variant needs exactly {VARIANT_FIELDS}")
    _need(_int(v["start"]) and _int(v["end"]) and v["start"] <= v["end"], "variant interval is not 0-based half-open")
    _need(all(isinstance(v[k], str) and _DNA.match(v[k]) for k in ("ref", "alt")), "variant alleles must be ACGTN")
    _need(len(v["ref"]) == v["end"] - v["start"], "variant ref length differs from its interval")
    _need(v["ref"] != v["alt"], "variant ref equals alt")
    _need(v["strand"] in ("+", "-") and bool(v["build"]) and bool(v["contig"]), "variant build, contig or strand")
    return v


def check_value(endpoint, value, resolution="resolved"):
    """Check one called value against its endpoint. A None component needs resolution 'partial'."""
    _, kind, comps = ENDPOINTS[endpoint]
    if kind == "event":
        _need(value in ("present", "absent"), f"{endpoint}: value must be 'present' or 'absent'")
    elif kind in ("counts", "dosage"):
        _need(isinstance(value, dict) and value and all(isinstance(k, str) and k for k in value),
              f"{endpoint}: value must map components to numbers")
        _need(comps is None or set(value) == set(comps), f"{endpoint}: components must be exactly {comps}")
        for k, x in value.items():
            if x is None:
                _need(resolution == "partial", f"{endpoint}: {k} is None but resolution is {resolution!r}")
            elif kind == "counts":
                _need(_int(x), f"{endpoint}: {k} must be a whole count")
            else:
                _need(type(x) in (int, float) and 0 <= x < float("inf"), f"{endpoint}: {k} must be a finite measurement")
    else:
        _need(isinstance(value, list) and len(value) == 2, f"{endpoint}: value must hold two haplotypes")
        for h in value:
            _need(_labels(h), f"{endpoint}: haplotype tokens")
            _need(bool(h) or endpoint in EMPTY_HAPLOTYPE_OK, f"{endpoint}: empty haplotype")
    return value


def canonical(endpoint, value):
    """Value to compare with ==. Homologs may swap; order and repeats within one homolog are kept."""
    return sorted(value) if ENDPOINTS[endpoint][1] == "haplotype_pair" else value


def _check_call(table, r):
    locus, kind, _ = ENDPOINTS[r["endpoint"]]
    _need(r["copy_key"] is None or r["copy_key"] in COPY_KEYS[locus], f"copy_key {r['copy_key']!r} not in {locus}")
    _need((r["copy_key"] is None) == (r["copy_level"] == "none"), "copy_key and copy_level disagree")
    if r["variant"] is not None:
        check_variant(r["variant"])
    _need(r["dose"] is None or (_int(r["dose"]) and r["dose"] > 0), "dose is the whole number of copies with the change")
    h = r["haplotypes"]
    _need(h is None or (_labels(h) and bool(h) and r["phase_set"] is not None), "haplotypes needs labels and a phase_set")
    if table == "prediction":
        called = r["status"] == "called"
        _need(called or r["reason_code"], f"status {r['status']} needs a reason_code")
        _need(called or r["copy_key"] is None, f"status {r['status']} cannot carry a copy")
        _need(r["native_digest"] is None or _SHA256.match(str(r["native_digest"])), "native_digest must be a sha256")
        _need(r["qc_flags"] is None or _labels(r["qc_flags"]), "qc_flags must be a list of labels")
        for a in r["alternatives"] or []:
            check_value(r["endpoint"], a, "partial")
        _need(not r["alternatives"] or r["resolution"] != "resolved", "alternatives left but resolution is 'resolved'")
        _need(called or r["value"] is None, f"status {r['status']} cannot carry a value")
        _need(not called or r["value"] is not None or bool(r["alternatives"]), "called without a value or alternatives")
    else:
        settled = r["resolution"] in ("resolved", "partial")
        _need(settled == (r["value"] is not None), f"reference {r['resolution']} and its value disagree")
        _need(settled or r["class"] == "unknown", "an unsettled reference has class 'unknown'")
        if kind == "event" and settled:
            _need(r["class"] == {"present": "positive", "absent": "negative"}[check_value(r["endpoint"], r["value"])],
                  "reference class and value disagree")
            _need(r["value"] != "absent" or r["callable_mask_id"], "a negative needs a callable mask")
    if r["value"] is not None:
        check_value(r["endpoint"], r["value"], r["resolution"])
        if kind == "event" and r["value"] == "present":
            _need(r["variant"] is not None, "a present event needs its variant")


def key(table, row):
    return tuple(row[k] for k in TABLES[table][0])


def validate(table, row):
    keys, rest = TABLES[table]
    want = set(COMMON) | set(keys) | set(rest)
    _need(isinstance(row, dict), f"{table}: a row must be a dict")
    _need(set(row) == want, f"{table}: missing {sorted(want - set(row))}, unexpected {sorted(set(row) - want)}")
    _need(row["schema_version"] == SCHEMA_VERSION, f"{table}: schema_version {row['schema_version']!r}")
    for f in want - NULLABLE[table]:
        _need(row[f] is not None and row[f] != "", f"{table}: {f} is empty")
    for f, allowed in _ENUMS[table].items():
        _need(row[f] in allowed or (row[f] is None and f in NULLABLE[table]), f"{table}: {f}={row[f]!r} not in {allowed}")
    if "endpoint" in row:
        _need(ENDPOINTS[row["endpoint"]][0] == row["locus"], f"{row['endpoint']} does not belong to locus {row['locus']}")
    if table == "execution":
        _need(row["status"] == "called" or row["reason_code"], f"execution status {row['status']} needs a reason_code")
    if table in ("reference", "prediction"):
        _check_call(table, row)
    if table == "match":
        _need(all(isinstance(row[f], list) for f in ("truth_keys", "prediction_keys"))
              and row["truth_keys"] + row["prediction_keys"], "match: truth_keys and prediction_keys are lists, not both empty")
    if table == "review":
        _need(0 < row["inclusion_probability"] <= 1, "review: inclusion_probability must be in (0, 1]")
    return row


def validate_table(table, rows):
    rows, seen = list(rows), set()
    for r in rows:
        validate(table, r)
        k = key(table, r)
        _need(k not in seen, f"{table}: duplicate key {k}")
        seen.add(k)
    return rows
