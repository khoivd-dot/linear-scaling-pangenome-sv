#!/usr/bin/env python3
"""CYP2D6 specialist (B05): the locus, the star-allele dictionary, and Cyrius and Aldy output as shared prediction rows.

    cyp2d6.py cyrius RUN.json SAMPLES.tsv RUN_ID OUTDIR [REPLICATE]   Cyrius 1.1.1 JSON, not its TSV; replicate 0 if omitted
    cyp2d6.py aldy   RUN_ID OUTDIR SAMPLES.tsv FILE.aldy ...  Aldy 4 decomposition files, one per sample
        SAMPLES.tsv: native_sample <tab> specimen_key, one line per sample that was submitted, no header
    cyp2d6.py table  PHARMVAR.zip CHR22.fa[.gz] CYRIUS_star_table.txt ALDY_cyp2d6.yml OUT.tsv    rebuild the dictionary

OUTDIR gets prediction.jsonl, execution.jsonl and native.jsonl (each native record under its sha256). All three are
individual-level, so OUTDIR must be outside a Git checkout.

What a value means
  region_cn  copies whose sequence at that segment is CYP2D6-derived. The segments are the four positions that TaqMan
             copy-number assays measure (PharmVar tutorial, doi:10.1002/cpt.3044, Table 4), so callers, graph arms and
             assays can be compared before any star allele is named.
  diplotype  two homologs, each listed 5' to 3' in the gene's own direction (*36+*10: *36 is upstream), core names;
             *4.013 (which stands for *4.031 too) keeps its suffix because its exon 9 differs from that of *4. A deletion is ["*5"].
  structure  the same copies as gene symbols, 5' gene::3' gene, or "deletion".
Short reads count copies; neither caller observes which homolog an extra copy is on, or the order of a tandem. Cyrius
sorts by name and Aldy calls its own arrangement a pretty-printing heuristic. With more than two copies a printed
diplotype is therefore "partial" with the flag arrangement_by_convention; compare it with levels(), not only with ==.
"""
import csv
import gzip
import hashlib
import io
import itertools
import json
import os
import re
import sys
import zipfile
from collections import Counter

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from gene_benchmark import schema  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
LOCUS = json.load(open(os.path.join(HERE, "cyp2d6_locus.json")))
SEGMENTS = ("5utr", "intron2", "intron6", "exon9")   # 5' to 3'; frozen component names of cyp2d6.region_cn
TABLE = os.path.join(HERE, "cyp2d6_pharmvar.tsv")
CALLED = ("cyp2d6.region_cn", "cyp2d6.structure", "cyp2d6.diplotype")   # what a specialist reports
NOT_CALLED = ("cyp2d6.small_variant", "cyp2d6.sv")
D6, D67, D76, DEL = "CYP2D6", "CYP2D6::CYP2D7", "CYP2D7::CYP2D6", "deletion"
EXON9 = "exon9_d7"   # CYP2D7 exon 9: an embedded conversion (REP6 follows) or a hybrid (spacer follows)

# ---- dictionary ----
# Star names PharmVar defines by structure, not by variants: kind, CYP2D6-derived copies at SEGMENTS ("?" = varies).
# Switch regions: PharmVar Structural Variation document v1.6, Table 3.
STRUCTURAL = {"5": (DEL, "0000"), "13": (D76, "0???"), "61": (D67, "1110"), "63": (D67, "1110"), "68": (D67, "1000")}
# CYP2D7 bases that mark an exon 9 conversion: 4125G>C, 4129C>G and 4132A>G of the document's Table 1. Read from the
# sequences because that table's list (*4.013, *36, *57, *83) is from 2019: *4.031 and *141 carry them too.
CONVERSION = {"42126659:T>C", "42126662:G>C", "42126666:C>G"}
CONVERTED_4 = ("4.013", "4.031")                     # identical in every variant with a stated impact
# Retired CYP2D7::CYP2D6 numbers (change log v1.11, Table 1; all such hybrids are *13) and where Aldy 4.8.3 puts the switch
RETIRED_13 = {"16": "0001", "66": "0???", "67": "0011", "76": "0001", "77": "0001", "78": "0011", "79": "0111", "80": "0111"}
ALDY_13 = "0111"                                     # Aldy's own *13 switches in intron 1
COLUMNS = ("star", "status", "current", "basis", "kind", "segments", "cyrius", "aldy", "signatures")


def load_table(path=TABLE):
    with open(path) as fh:
        return {r["star"]: r for r in csv.DictReader((x for x in fh if not x.startswith("#")), delimiter="\t")}


STARS = load_table() if os.path.exists(TABLE) else {}


def trim(pos, ref, alt):
    """0-based position and alleles without shared bases."""
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        pos, ref, alt = pos + 1, ref[1:], alt[1:]
    return pos, ref, alt


def left_align(pos, ref, alt, seq):
    pos, ref, alt = trim(pos, ref, alt)
    while bool(ref) != bool(alt) and seq[pos - 1] == (ref or alt)[-1]:
        b = seq[pos - 1]
        pos, ref, alt = pos - 1, ref and b + ref[:-1], alt and b + alt[:-1]
    return pos, ref, alt


def vkey(pos, ref, alt):
    return f"{pos}:{ref or '-'}>{alt or '-'}"


def functional(vcf_text, seq):
    """Left-aligned keys of the variants PharmVar gives an impact (VI=); equal-length records are split into bases."""
    out = set()
    for line in vcf_text.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        f = line.split("\t")
        pos, ref, alt = int(f[1]) - 1, f[3].upper(), f[4].upper()
        if seq[pos:pos + len(ref)] != ref:
            raise ValueError(f"PharmVar REF does not match the reference at {f[1]}")
        if "VI=" not in f[7]:
            continue
        if len(ref) == len(alt):
            out |= {vkey(pos + i, r, a) for i, (r, a) in enumerate(zip(ref, alt)) if r != a}
        else:
            out.add(vkey(*left_align(pos, ref, alt, seq)))
    return out


def build_table(pharmvar_zip, chr22, cyrius_table, aldy_yml, out):
    fa = gzip.open(chr22, "rt") if chr22.endswith(".gz") else open(chr22)
    seq = "".join(x.strip() for x in fa if x[0] != ">").upper()
    start, end = LOCUS["interval"]["start"], LOCUS["interval"]["end"]
    if hashlib.sha256(seq[start:end].encode()).hexdigest() != LOCUS["interval"]["sequence_sha256"]:
        raise ValueError("this FASTA is not the GRCh38 chr22 the locus manifest was verified on")
    z, sigs = zipfile.ZipFile(pharmvar_zip), {}
    version = re.search(r"CYP2D6-([\d.]+)/", z.namelist()[0]).group(1)
    for n in z.namelist():
        m = re.search(r"/GRCh38/CYP2D6_([\d.]+)\.vcf$", n)
        if m:
            sub = "." in m.group(1)
            star = core(m.group(1))
            sigs.setdefault(star, set())
            if sub:   # suballeles only: a core file lists what all of them share, which no real copy need equal
                sigs[star].add(" ".join(sorted(functional(z.read(n).decode(), seq))))
    sigs["1"] = sigs.get("1", set()) | {""}   # *1 is the reference sequence
    cyr = {core(x.split()[0][1:]) for x in open(cyrius_table) if x.strip()} | {"5", "13", "68"}   # last three: from its code
    aldy = {core(x) for x in re.findall(r"^  CYP2D6\*([\d.]+)\w*:", open(aldy_yml).read(), re.M)}
    rows = []

    def add(star, status, current, basis, kind, segments, s=()):
        rows.append((star, status, current, basis, kind, segments, "yes" if star in cyr else "no",
                     "yes" if star in aldy else "no", "|".join(x or "ref" for x in sorted(s)) or "-"))
    for star, s in sigs.items():
        conv = {CONVERSION <= set(x.split()) for x in s}
        if len(conv) != 1:
            raise ValueError(f"*{star} has suballeles with and without the exon 9 conversion; it needs its own rule")
        add(star, "active", star, "database", *((EXON9, "1110") if conv == {True} else (D6, "1111")), s)
    for star, (kind, seg) in STRUCTURAL.items():
        add(star, "active", star, "structural_variation_v1.6", kind, seg)
    for star, seg in RETIRED_13.items():
        add(star, "retired", "13", "change_log_v1.11", D76, seg)
    # *57 was still listed in 2019 and is absent now. Its own change, 42129905:G>A, is on *36.005, but no document read
    # here says where it went, so the target is a proposal and never applied silently.
    add("57", "absent", "36", "inferred", EXON9, "1110")
    rows.sort(key=lambda r: [int(x) for x in r[0].split(".")])
    with open(out, "w") as fh:
        fh.write(f"# Adapted from the PharmVar database, CYP2D6 {version}, Pharmacogene Variation Consortium, https://www.pharmvar.org\n"
                 "# Licence: CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/), for this file too; the repository's MIT "
                 "licence does not cover it.\n# PharmVar's terms (https://www.pharmvar.org/terms-and-conditions, modified 2023-03-24, "
                 "read 2026-12-23) also limit the data to research use and forbid selling it. PharmVar has not endorsed this file.\n"
                 f"# Changes: one row per star name, variants reduced to signatures, structural and retired names added. Zip sha256 "
                 f"{hashlib.sha256(open(pharmvar_zip, 'rb').read()).hexdigest()}\n"
                 "# derived by cyp2d6.py table. signatures: one per suballele group, |-separated; the variants with a stated "
                 "impact, GRCh38 chr22, 0-based, + strand, left-aligned; ref = none, - = defined by structure\n")
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(COLUMNS)
        w.writerows(rows)


def name_copy(variants, unknown=()):
    """Star candidates for one phased, CYP2D6-structured copy.

    variants: its left-aligned (pos0, ref, alt). unknown: catalogued keys that could not be called on this copy.
    More than one candidate is an ambiguity; none is a combination PharmVar does not list. other_variants have no stated
    impact in PharmVar or are not in it, so a named copy that has some may still be a new suballele or allele.
    """
    sets = {s: [set(x.split()) - {"ref"} for x in r["signatures"].split("|")] for s, r in STARS.items() if r["signatures"] != "-"}
    catalog = set().union(*itertools.chain(*sets.values()))
    keys, unknown = {vkey(*trim(*v)) for v in variants}, set(unknown)
    if not unknown <= catalog:
        raise ValueError(f"unknown names sites outside the catalogue: {sorted(unknown - catalog)}")
    seen = (keys & catalog) - unknown
    return {"candidates": sorted(("*" + s for s, v in sets.items() if any(x - unknown == seen for x in v)), key=_order),
            "other_variants": sorted(keys - catalog)}


def copy_kind(origin):
    """Gene symbol of one copy from the paralog ("CYP2D6", "CYP2D7" or None) at each segment and downstream.

    None when any origin is unknown or the copy switches more than once, except the embedded exon 9 conversion,
    which PharmVar keeps with CYP2D6.
    """
    seq = [origin[s] for s in SEGMENTS + ("downstream",)]
    if None in seq:
        return None
    runs = [k for k, _ in itertools.groupby(seq)]
    if len(runs) == 1:
        return runs[0]
    if len(runs) == 2:
        return "::".join(runs)
    return D6 if seq == ["CYP2D6"] * 3 + ["CYP2D7", "CYP2D6"] else None


# ---- diplotypes ----
def _order(tok):
    return [int(x) for x in re.findall(r"\d+", tok)], tok


def _star(tok):
    """Dictionary row of a normalized token ("*4", "*4.013", "*4+rs1")."""
    row = STARS.get(tok[1:].split("+")[0])
    if row is None:
        raise ValueError(f"star allele {tok} is not in the PharmVar table")
    return row


def core(number):
    """PharmVar number without its suballele suffix; the *4 suballeles with a CYP2D7 exon 9 stay apart as 4.013."""
    return "4.013" if number in CONVERTED_4 else number.split(".")[0]


def arrangements(copies):
    """Every way to put these copies on two homologs, each carrying at least one, in every order."""
    if not 2 <= len(copies) <= 6:   # Cyrius accepts at most six copies
        raise ValueError(f"cannot arrange {len(copies)} copies")
    seen = {}
    for p in itertools.permutations(copies):
        for i in range(1, len(p)):
            v = sorted([list(p[:i]), list(p[i:])])
            seen[json.dumps(v)] = v
    return [seen[k] for k in sorted(seen)]


def _distinct(values, endpoint):
    seen = {}
    for v in values:
        seen.setdefault(json.dumps(schema.canonical(endpoint, v)), v)
    return list(seen.values())


def current_names(dip):
    """Diplotypes under current PharmVar numbers, and flags. A target nobody has stated is offered beside the old name."""
    flags, choices = [], []
    for hap in dip:
        for t in hap:
            r = _star(t)
            new = t.replace("*" + r["star"], "*" + r["current"], 1)
            choices.append([t] if new == t else [new] if r["basis"] != "inferred" else [t, new])
            if new != t:
                flags.append(f"{'renamed' if r['basis'] != 'inferred' else 'unmapped'}:*{r['star']}")
    n = len(dip[0])
    return [[list(c[:n]), list(c[n:])] for c in itertools.product(*choices)], sorted(set(flags))


def structures(dip, exon9=None):
    """Structures a diplotype allows. exon9: gene symbol of its exon-9-converted copies when the caller settles it."""
    opts = []
    for hap in dip:
        for t in hap:
            k = _star(t)["kind"]
            opts.append([k] if k != EXON9 else [exon9] if exon9 else [D6, D67])
    n = len(dip[0])
    return _distinct([[list(c[:n]), list(c[n:])] for c in itertools.product(*opts)], "cyp2d6.structure")


def copies(dip):
    return Counter(t for h in dip for t in h if t != "*5")


def levels(row, truth):
    """Diplotype agreement at each resolution the plan reports apart; None where the row has no definite value.

    copies ignores the arrangement, which is how the Cyrius paper scores (doi:10.1038/s41397-020-00205-5), so only that
    level is comparable with published concordance. in_options is set-compatibility, never an exact match.
    """
    v, ep = row["value"], "cyp2d6.diplotype"
    same = lambda a, b, e=ep: schema.canonical(e, a) == schema.canonical(e, b)  # noqa: E731
    out = {"exact": None, "copies": None, "structure": None,
           "in_options": any(same(o, truth) for o in ([v] if v else []) + (row["alternatives"] or []))}
    if v:
        s = [structures(x) for x in (v, truth)]
        out.update(exact=same(v, truth), copies=copies(v) == copies(truth))
        if len(s[0]) == len(s[1]) == 1:
            out["structure"] = same(s[0][0], s[1][0], "cyp2d6.structure")
    return out


def dictionary_gap(tool, dip):
    """Star names in a reference diplotype that a tool ("cyrius", "aldy") cannot report whatever the reads show."""
    return sorted({t for h in dip for t in h if _star(t)[tool] == "no"}, key=_order)


# ---- rows ----
def digest(native):
    return hashlib.sha256(json.dumps(native, sort_keys=True).encode()).hexdigest()


def _row(run_id, specimen, arm, replicate, endpoint, native, status="called", value=None, alternatives=None, resolution="resolved",
         reason=None, flags=()):
    return schema.validate("prediction", dict(
        schema_version=schema.SCHEMA_VERSION, run_id=run_id, specimen_key=specimen, locus="CYP2D6", endpoint=endpoint,
        arm=arm, replicate=replicate, prediction_key=endpoint.split(".")[1], status=status, value=value,
        alternatives=alternatives or None, variant=None, dose=None, copy_key=None, copy_level="none",
        resolution=resolution if status == "called" else "unresolved", phase_set=None, haplotypes=None, confidence=None,
        scope="not_applicable", reason_code=reason, qc_flags=sorted(set(flags)) or None,
        native_digest=digest(native) if native is not None else None))


def _call(options, partial, endpoint):
    """Row fields for one settled value or several options."""
    options = _distinct(options, endpoint)
    if len(options) == 1:
        return dict(value=options[0], resolution="partial" if partial else "resolved")
    return dict(alternatives=options, resolution="unresolved")


def _counts(cn):
    known = [v for v in cn.values() if v is not None]
    if not known:
        return dict(status="no_call", reason="no_copy_number")
    return dict(value=cn, resolution="resolved" if len(known) == len(cn) else "partial")


def _tables(run_id, arm, replicate, samples, records, convert):
    """Prediction and execution rows for every submitted sample. records: native sample -> native record."""
    if len(set(samples.values())) != len(samples):
        raise ValueError("two native samples share a specimen_key")
    if set(records) - set(samples):
        raise ValueError(f"{len(set(records) - set(samples))} samples in the output were never submitted")
    pred, ex = [], []
    for name, spec in sorted(samples.items()):
        if name in records:
            pred += [_row(run_id, spec, arm, replicate, ep, records[name], **kw) for ep, kw in zip(CALLED, convert(records[name]))]
        else:
            pred += [_row(run_id, spec, arm, replicate, ep, None, status="failed", reason="no_output_record") for ep in CALLED]
        done = {p["endpoint"]: p for p in pred[-len(CALLED):]}
        for ep in CALLED + NOT_CALLED:
            p = done.get(ep, dict(status="unsupported", reason_code="not_an_output"))
            ex.append(dict(schema_version=schema.SCHEMA_VERSION, run_id=run_id, specimen_key=spec, locus="CYP2D6",
                           endpoint=ep, arm=arm, replicate=replicate, status=p["status"], reason_code=p["reason_code"]))
    return schema.validate_table("prediction", pred), schema.validate_table("execution", ex)


# ---- Cyrius ----
def _cyrius_tokens(text):
    out = []
    for t in re.split(r"[+_]", text):
        m = re.fullmatch(r"\*(\d+(?:\.\d+)?)(?:x([1-9]))?", t)
        if not m:
            raise ValueError(f"malformed Cyrius star allele {t!r}")
        out += ["*" + core(m.group(1))] * int(m.group(2) or 1)
    return out


def parse_cyrius_genotype(text):
    """Every diplotype a Cyrius Genotype string allows, and whether it left copies unassigned to homologs."""
    options, unassigned = [], False
    for alt in text.split(";"):
        haps = alt.split("/")
        if len(haps) == 2 and "_" not in alt:
            options.append([_cyrius_tokens(h) for h in haps])
        elif len(haps) == 1 and "_" in alt:
            unassigned = True
            options += arrangements(_cyrius_tokens(alt))
        else:
            raise ValueError(f"malformed Cyrius genotype {text!r}")
    return options, unassigned


def cyrius_calls(rec):
    """region_cn, structure and diplotype fields for one record of the Cyrius JSON."""
    flags = ["uneven_coverage"] if rec["Coverage_MAD"] is not None and rec["Coverage_MAD"] > 0.11 else []  # its threshold
    # CNV_consensus: REP (a constant 2, not measured), exon 9 and downstream (total minus spacer), exon 9 to intron 4,
    # intron 4 to intron 1, upstream. Exon 9 is taken from its own bases, because a conversion leaves the spacer unchanged.
    c = [None if x == "None" else int(x) for x in (rec["CNV_consensus"] or ",".join(["None"] * 5)).split(",")]
    if len(c) != 5:
        raise ValueError(f"malformed Cyrius CNV_consensus {rec['CNV_consensus']!r}")
    cn = _counts(dict(zip(SEGMENTS, (c[4], c[3], c[2], rec["Exon9_CN"]))))
    text, group = rec["Genotype"], rec["CNV_group"]
    if text is None:
        why = ("no_copy_number" if rec["Total_CN"] is None else "structure_not_recognized" if rec["Call_info"] is None
               else "no_star_match" if rec["Call_info"] == "no_match" else "match_without_genotype")
        no = dict(status="no_call", reason=why, flags=flags)
        return dict(cn, flags=flags + ["tool_made_no_genotype_call"]), no, no
    if rec["Filter"] not in ("PASS", "More_than_one_possible_genotype", "Not_assigned_to_haplotypes", "LowQ_high_CN"):
        raise ValueError(f"unknown Cyrius filter {rec['Filter']!r}")
    if rec["Filter"] == "LowQ_high_CN":
        flags.append("LowQ_high_CN")
    options, unassigned = parse_cyrius_genotype(text)
    dips, more = [], []
    for o in options:
        names, f = current_names(o)
        dips += names
        more += f
    single = len(options) == 1
    if single and sum(copies(options[0]).values()) > 2:
        more.append("arrangement_by_convention")
    # Copies with a CYP2D7 exon 9: hybrids if the copy-number change accounts for all of them, conversions if for none.
    # That change is read from the spacer; without a spacer count a conversion looks the same as a hybrid.
    n9 = sum(_star(t)["kind"] == EXON9 for h in options[0] for t in h)
    hyb = (group or "").split("_").count("exon9hyb")
    exon9 = None if rec["Spacer_CN"] is None else D67 if n9 and hyb == n9 else D6 if hyb == 0 else None
    st = _call([s for d in dips for s in structures(d, exon9)], single and "arrangement_by_convention" in more, CALLED[1])
    dropped = []
    if rec["Call_info"] == "pick_common_allele":   # Cyrius hides rarer genotypes that fit equally well, and still says PASS
        more.append("rarer_alternatives_dropped_by_tool")
        if group == "cn2":
            for raw in rec["Raw_star_allele"]:
                dropped += current_names([[t] for t in _cyrius_tokens(raw)])[0]
    elif single and rec["Call_info"] == "more_than_one_match" and not unassigned:
        more.append("ambiguity_resolved_by_tool")
    dc = _call(dips, bool({"arrangement_by_convention", "rarer_alternatives_dropped_by_tool"} & set(more)), CALLED[2])
    if dropped and "value" in dc:
        key = lambda d: schema.canonical(CALLED[2], d)  # noqa: E731
        dc["alternatives"] = [d for d in _distinct(dropped, CALLED[2]) if key(d) != key(dc["value"])]
    return dict(cn, flags=flags), dict(st, flags=flags + more), dict(dc, flags=flags + more)


def _no_duplicates(pairs):
    d = dict(pairs)
    if len(d) != len(pairs):
        raise ValueError("duplicate key in JSON output")
    return d


def cyrius_tables(text, samples, run_id, replicate=0):
    records = json.loads(text, object_pairs_hook=_no_duplicates)
    return _tables(run_id, "S:cyrius", replicate, samples, records, cyrius_calls) + (records,)


# ---- Aldy ----
def _aldy_hap(text):
    """[(native number, token)] of one homolog of Aldy's Major column; +rs... after a star is a novel functional variant."""
    out = []
    for t in re.split(r"\+(?=\*)", text):
        m = re.fullmatch(r"\*(\d+(?:\.\d+)?)(?:X\d*)?((?:\+[^+*/\s]+)*)", t)
        if not m:
            raise ValueError(f"malformed Aldy star allele {t!r}")
        out.append((core(m.group(1)), "*" + core(m.group(1)) + m.group(2)))
    return out


def parse_aldy(text):
    """{sample, solutions: [major diplotype]} of one .aldy file. A homozygous deletion prints a solution without rows."""
    sols, sample = {}, None
    for line in text.splitlines():
        m = re.match(r"#Solution (\d+):\s*([^;]*)", line)
        if m:
            sols[m.group(1)] = "*5/*5" if not m.group(2).strip() else None
        elif line.strip() and not line.startswith("#"):
            f = line.split("\t")
            if len(f) < 7 or f[1].upper() != "CYP2D6" or f[2] not in sols or sols[f[2]] not in (None, f[3]) or sample not in (None, f[0]):
                raise ValueError("malformed Aldy row")
            sample, sols[f[2]] = f[0], f[3]
    if None in sols.values():
        raise ValueError("Aldy solution without rows: truncated file")
    return {"sample": sample, "solutions": [sols[k] for k in sorted(sols, key=int)], "text": text}


def aldy_calls(rec):
    if not rec["solutions"]:
        no = dict(status="no_call", reason="no_solution")
        return no, no, no
    dips, flags, counts = [], [], []
    for major in rec["solutions"]:
        haps = [_aldy_hap(h) for h in major.split("/")]
        if len(haps) != 2:
            raise ValueError(f"malformed Aldy diplotype {major!r}")
        seg = [ALDY_13 if n == "13" else _star("*" + n)["segments"] for h in haps for n, _ in h]
        counts.append([None if "?" in s else sum(map(int, s)) for s in zip(*seg)])
        names, f = current_names([[t for _, t in h] for h in haps])
        dips += names
        flags += f
    dips = _distinct(dips, CALLED[2])
    if any("+" in t for d in dips for h in d for t in h):
        flags.append("novel_functional_variant")
    if len(dips) == 1 and sum(copies(dips[0]).values()) > 2:
        flags.append("arrangement_by_convention")
    part = "arrangement_by_convention" in flags
    cn = _counts({s: c[0] if len(set(c)) == 1 else None for s, c in zip(SEGMENTS, zip(*counts))})
    return (dict(cn, flags=["derived_from_diplotype"]),
            dict(_call([s for d in dips for s in structures(d)], part, CALLED[1]), flags=flags),
            dict(_call(dips, part, CALLED[2]), flags=flags))


def aldy_tables(texts, samples, run_id, replicate=0):
    """texts: native sample -> .aldy text. The name comes from the caller because a homozygous deletion prints none."""
    records = {s: parse_aldy(t) for s, t in texts.items()}
    if any(r["sample"] not in (None, s) for s, r in records.items()):
        raise ValueError("an Aldy file names another sample")
    return _tables(run_id, "S:aldy", replicate, samples, records, aldy_calls) + (records,)


# ---- command line ----
def write_private(outdir, pred, ex, records):
    d = os.path.realpath(outdir)
    while d != os.path.dirname(d):
        if os.path.exists(os.path.join(d, ".git")):
            raise SystemExit(f"FATAL: {outdir} is inside a Git checkout; sample-level calls stay out of Git")
        d = os.path.dirname(d)
    os.makedirs(outdir, mode=0o700, exist_ok=True)
    native = [dict(native_digest=digest(r), native_sample=s, record=r) for s, r in sorted(records.items())]
    for name, rows in (("prediction", pred), ("execution", ex), ("native", native)):
        with open(os.path.join(outdir, name + ".jsonl"), "x") as fh:   # never overwrite a sealed run
            fh.writelines(json.dumps(r, sort_keys=True) + "\n" for r in rows)


def read_samples(path):
    rows = [x.split("\t") for x in io.open(path).read().splitlines() if x.strip()]
    if any(len(r) != 2 or not all(r) for r in rows) or len({r[0] for r in rows}) != len(rows):
        raise SystemExit(f"FATAL: {path} needs two columns and one line per sample")
    return dict(rows)


def main():
    a = sys.argv[1:]
    if a[:1] == ["table"] and len(a) == 6:
        return build_table(*a[1:])
    if a[:1] == ["cyrius"] and len(a) in (5, 6):
        return write_private(a[4], *cyrius_tables(open(a[1]).read(), read_samples(a[2]), a[3], int(a[5]) if a[5:] else 0))
    if a[:1] == ["aldy"] and len(a) >= 5:
        names = [os.path.basename(p)[:-len(".aldy")] for p in a[4:]]   # SAMPLE.aldy
        if len(set(names)) != len(names):
            raise SystemExit("FATAL: two Aldy files for one sample")
        return write_private(a[2], *aldy_tables({n: open(p).read() for n, p in zip(names, a[4:])}, read_samples(a[3]), a[1]))
    sys.exit(__doc__)


if __name__ == "__main__":
    main()
