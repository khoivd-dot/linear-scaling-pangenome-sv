#!/usr/bin/env python3
"""Arms A, B and C from the same donors: build them, check they match, and test what each one keeps (B03, B07).

    arms.py export --source IN.fa --graph FINAL.gfa --out-dir DIR [--arms A,B,C,D]
        Writes <slug>.vcf per arm, <slug>.covered.tsv where the arm knows what it compared, and exports.json with
        digests and settings. A runs vg deconstruct, vcfbub and vcfwave in the pinned PGGB image (docker). B is
        pathwalk_call.py with no option. C aligns each contig of IN.fa to GRCh38 with minimap2 and never opens the
        graph. D (exploratory) is pathwalk_call.py --exact.
    arms.py donors --source IN.fa --graph FINAL.gfa --roster ROSTER.tsv --export A=a.vcf --export B=b.vcf --out OUT.json
        Fails unless the sequences that went into the graph, the graph's own paths and every export hold the same
        haplotypes, each graph path spells its input sequence, and no donor or relative outside the panel partition
        is in any of them. It reads the graph's input, because dropping a VCF column leaves the person in the graph.
        ROSTER.tsv: columns sample, family_cluster, partition (schema.PARTITION).
    arms.py reconstruct --source IN.fa --export A=a.vcf --export B=b.vcf --out OUT.json [--covered B=covered.tsv]
                        [--anchor 31] [--step 25] [--rows ROWS.tsv] [--both-strands]
        Applies each haplotype's calls to GRCh38 and compares the result with the haplotype's own assembly.

IN.fa holds the graph's input: GRCh38#0#CHROM:START-END and one SAMPLE#HAP#CONTIG record per donor contig.

How reconstruct compares. k-mers that occur once in GRCh38 and once in the haplotype are anchors; the segments
between consecutive colinear anchors tile the haplotype. The tiling depends on the sequences and not on any arm, so a
difference that every arm missed is still counted. Boundaries inside a call of any arm, or inside the repeat an
indel can slide along, are removed, so all arms answer for the same segments and none is marked down for placing an
indel elsewhere in a repeat. Calls are applied as heldout.py bubbles applies them, which is what the panel gets.
A haplotype is compared on the strand where it has the longest chain of anchors. --both-strands also compares the
stretches that chain leaves out, such as either side of a large inversion, and counts them apart as well.
Each segment gets one status and one reason (DISPOSITIONS). This shows whether an export is faithful to the
assembly. It says nothing about whether the assembly is right, and cannot validate copy placement in a new person.

    arms.py readout --source IN.fa --exports DIR/exports.json --genes GENES.tsv --rule RULE.json --reads R.fq [R2.fq]
                    --specimen KEY --run-id ID --out-dir OUT [--controls C.fa] [--background B.fa]
                    [--background-kmers K.txt | --wanted K.txt] [--convertible M.fa]
        Arms A+, B+, C+ (and D when exported, reported under D): copy_evidence.readout() on each panel with the
        same reads, rule, genes, controls and background. It refuses to run unless `matched` passes. GENES.tsv:
        gene, chrom, start0, end0, strand. --wanted writes the k-mers to count genome-wide and stops; pass the ones
        found outside the region back with --background-kmers. SMN's panel copies are named by what follows them
        (copy_evidence.NAMED_BY_FLANK); --no-veto lets a copy without a name no longer stop a k-mer from marking a
        gene. OUT gets <slug>.predictions.jsonl,
        <slug>.execution.jsonl and matched.json.

What the contrasts mean: B against A is the export, on one graph. B against C is graph anchors against alignment
alone, but also B's record writing; D against B isolates that part. C uses minimap2, so do not score it only
against calls made with the same aligner.

OUT.json, exports.json and matched.json hold counts and digests. ROWS.tsv, the VCFs, the covered files and the
predictions describe people: keep them in the private workspace.
"""
import argparse
import bisect
import collections
import gzip
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, ".."), os.path.join(HERE, "..", "..", "tier3"), os.path.join(HERE, "..", "..", "..", "..")]
from gene_benchmark import copy_evidence, reference, schema  # noqa: E402
from heldout import compose, disjoint, trim  # noqa: E402
from pathwalk_call import join_edits, revcomp  # noqa: E402

REFERENCES = ("GRCh38", "CHM13")
# What each arm runs. exports.json records these and matched() refuses an arm made with anything else.
PRESETS = {
    "A": {"tools": "vg deconstruct -P GRCh38 -a; vcfbub -l 0 -a 10000; vcfwave -I 1000", "uses_graph": True},
    "B": {"tools": "pathwalk_call.py", "uses_graph": True},
    "C": {"tools": "minimap2 (mappy) asm5, unique alignment >= 10 kb, called >= 50 kb, MAPQ >= 5", "uses_graph": False},
    "D": {"tools": "pathwalk_call.py --exact", "uses_graph": True},
}
MIN_PIECE_BP, MIN_PIECE_ANCHORS = 1_000, 40   # tile_both: a gap worth searching, and what a piece on the other strand needs
MIN_COV_LEN, MIN_CALL_LEN, MIN_MAPQ = 10_000, 50_000, 5   # tier3/truth_calls.py's (dipcall's) rule for callable sequence
DISPOSITIONS = {
    # reason: (status, meaning)
    "matches_reference": ("verified", "assembly equals GRCh38 and the export has no change"),
    "matches_source": ("verified", "assembly differs from GRCh38 and the export spells it"),
    "skipped_call_redundant": ("equivalent", "a call was skipped, yet the export still spells the assembly"),
    "lost_in_conversion": ("misrepresented", "all the calls together spell the assembly; skipping one broke it"),
    "variant_omitted": ("misrepresented", "assembly differs from GRCh38 and the export says reference"),
    "reference_by_default": ("misrepresented", "as variant_omitted, where the caller never compared the haplotype"),
    "inversion_not_represented": ("misrepresented", "assembly carries the segment inverted and the export does not"),
    "false_variant": ("misrepresented", "assembly equals GRCh38 and the export has a change"),
    "altered_with_skipped_calls": ("misrepresented", "a call was skipped and no combination tried spells the assembly"),
    "altered": ("misrepresented", "the calls spell a third sequence"),
    "genotype_missing": ("unresolved", "the export has a missing genotype in the segment"),
    "genotype_unphased": ("unresolved", "the export has an unphased heterozygote in the segment"),
    "allele_not_sequence_resolved": ("unresolved", "symbolic, spanning-deletion or non-ACGT allele"),
    "source_has_n": ("unresolved", "the assembly or GRCh38 has N in the segment"),
}


# ---- inputs ----

def read_fasta(path):
    out, name = {}, None
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in out:
                    raise SystemExit(f"FATAL: {path} has a sequence name twice")
                out[name] = []
            elif name is not None:
                out[name].append(line.strip().upper())
    return {k: "".join(v) for k, v in out.items()}


def hap_of(name):
    f = name.split("#")
    if len(f) < 3:
        raise SystemExit(f"FATAL: {name} is not SAMPLE#HAP#CONTIG")
    return f[0], f[1]


def split_source(seqs, region_start=None):
    """(chrom, start, GRCh38 sequence, {(sample, hap): {contig name: sequence}})"""
    refs = [n for n in seqs if n.startswith("GRCh38#")]
    if len(refs) != 1:
        raise SystemExit(f"FATAL: expected one GRCh38 sequence, found {len(refs)}")
    chrom, _, rng = refs[0].split("#")[-1].partition(":")
    start = int(rng.split("-")[0]) if rng else region_start
    if start is None:
        raise SystemExit("FATAL: the GRCh38 name has no subrange; pass --region-start")
    haps = collections.defaultdict(dict)
    for n, s in seqs.items():
        if hap_of(n)[0] not in REFERENCES:
            haps[hap_of(n)][n] = s
    return chrom, start, seqs[refs[0]], dict(haps)


def read_export(path, chrom, start, rlen):
    """{(sample, hap): {"calls": [(start0, end0, ref, alt)], "missing": spans, "unphased": spans, "unusable": spans}}
    with positions on the GRCh38 region. Genotype column h is haplotype h + 1, as both exporters write it."""
    out, samples = {}, []
    with open(path) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                samples = f[9:]
                out = {(s, str(h)): {"calls": [], "missing": [], "unphased": [], "unusable": []}
                       for s in samples if s not in REFERENCES for h in (1, 2)}
                continue
            p, ref, alts = int(f[1]) - 1 - start, f[3].upper(), f[4].upper().split(",")
            if f[0] != chrom or p < 0 or p + len(ref) > rlen:
                raise SystemExit(f"FATAL: {path} has a record outside the GRCh38 region")
            span = (p, p + len(ref))
            for s, x in zip(samples, f[9:]):
                if s in REFERENCES:
                    continue
                gt = x.split(":")[0]
                al = gt.replace("/", "|").split("|")
                if len(al) > 2:
                    raise SystemExit(f"FATAL: {path} has a genotype with {len(al)} alleles")
                al += ["."] * (2 - len(al))
                unphased = "/" in gt and al[0] != al[1]
                for h, a in enumerate(al, 1):
                    r = out[(s, str(h))]
                    if a == ".":
                        r["missing"].append(span)
                    elif unphased:
                        r["unphased"].append(span)
                    elif a != "0":
                        alt = alts[int(a) - 1]
                        if set(alt + ref) - set("ACGT"):
                            r["unusable"].append(span)
                        elif alt != ref:
                            r["calls"].append((*span, ref, alt))
    for r in out.values():
        for v in r.values():
            v.sort(key=lambda x: x[:2])   # as heldout.py bubbles: records that tie keep their file order
    return out


# ---- donors ----

def read_roster(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        if not {"sample", "family_cluster", "partition"} <= set(head):
            raise SystemExit("FATAL: the roster needs the columns sample, family_cluster and partition")
        rows = [dict(zip(head, line.rstrip("\n").split("\t"))) for line in fh if line.strip()]
    out = {}
    for r in rows:
        if r["partition"] not in schema.PARTITION:
            raise SystemExit(f"FATAL: unknown partition {r['partition']!r} in the roster")
        if r["sample"] in out:
            raise SystemExit("FATAL: a sample is in the roster twice")
        out[r["sample"]] = (r["family_cluster"], r["partition"])
    return out


def alias(sample):
    """Coriell cell line (GM) and DNA (NA) names of one number: treated as possibly the same person."""
    return "NA" + sample[2:] if sample.startswith("GM") else sample


def check_donors(layers, roster):
    """layers: {layer name: set of (sample, hap)}, the graph's input first. Returns [(reason, layer, sample or None)]."""
    bad, first = [], next(iter(layers))
    outside = {s: v for s, v in roster.items() if v[1] != "panel"}
    families = {fam for fam, _ in outside.values() if fam}
    aliases = {alias(s) for s in outside}
    for layer, haps in layers.items():
        if haps != layers[first]:
            bad.append(("haplotypes_differ_from_graph_input", layer, None))
        for s in sorted({s for s, _ in haps}):
            fam, part = roster.get(s, ("", None))
            if part is None:
                bad.append(("not_in_roster", layer, s))
            elif part != "panel":
                bad.append(("held_out_donor_present", layer, s))
            elif not fam:
                bad.append(("family_unresolved", layer, s))
            elif fam in families:
                bad.append(("relative_of_held_out_donor", layer, s))
            if part in (None, "panel") and alias(s) in aliases:
                bad.append(("possible_alias_of_held_out_donor", layer, s))
    if any(not fam for fam, _ in outside.values()):
        bad.append(("held_out_family_unresolved", "roster", None))
    return bad


def graph_paths(gfa):
    """{path name: sequence} of a GFA, reference included."""
    from pathwalk_call import GfaGraph, spell, walks_as_paths
    g = walks_as_paths(GfaGraph.parse_file(gfa))
    seqs = {k: v.sequence.upper() for k, v in g.segments.items()}
    return {n: spell(g.path_steps(n), seqs)[0] for n in g.paths}


def donors(source, gfa, roster, exports, region_start=None):
    seqs = read_fasta(source)
    chrom, start, R, haps = split_source(seqs, region_start)
    paths = graph_paths(gfa)
    layers = {"graph_input": set(haps), "graph_paths": {hap_of(n) for n in paths if hap_of(n)[0] not in REFERENCES}}
    for arm, vcf in exports.items():
        # a donor with one assembled haplotype still has two genotype columns, so exports are compared by sample
        samples = {s for s, _ in read_export(vcf, chrom, start, len(R))}
        layers[f"export_{schema.ARMS[arm][0]}"] = {x for x in haps if x[0] in samples} | {
            (s, "?") for s in samples - {s for s, _ in haps}}
    bad = check_donors(layers, read_roster(roster))
    bad += [("graph_path_differs_from_input", "graph_paths", hap_of(n)[0]) for n in sorted(set(seqs) | set(paths))
            if seqs.get(n) != paths.get(n)]
    return bad, {"schema_version": schema.SCHEMA_VERSION, "passed": not bad,
                 "donors": len({s for s, _ in haps}), "haplotypes": len(haps), "layers_checked": list(layers),
                 "problems": dict(collections.Counter(b[0] for b in bad))}


# ---- building the arms ----

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def direct_calls(R, contigs, min_cov=MIN_COV_LEN, min_call=MIN_CALL_LEN, min_mapq=MIN_MAPQ):
    """Arm C for one haplotype: (records, compared spans) from aligning its contigs to R. A stretch counts as
    compared where exactly one alignment covers it, as in the truth calls. Touching edits are one record. The place
    of an edit that is not reported, because it crosses the end of a stretch or holds an N, is not compared."""
    import mappy
    al = mappy.Aligner(seq=R, preset="asm5", extra_flags=0x4000000)   # MM_F_EQX
    hits = [(h, H) for _, H in sorted(contigs.items()) for h in al.map(H) if h.is_primary and h.q_en - h.q_st >= min_cov]
    points = sorted({x for h, _ in hits for x in (h.r_st, h.r_en)})
    spans = []   # [start, end, index of the only alignment there]
    for a, b in zip(points, points[1:]):
        on = [i for i, (h, _) in enumerate(hits) if h.r_st <= a and b <= h.r_en]
        if len(on) == 1 and hits[on[0]][0].q_en - hits[on[0]][0].q_st >= min_call and hits[on[0]][0].mapq >= min_mapq:
            if spans and spans[-1][1] == a and spans[-1][2] == on[0]:
                spans[-1][1] = b
            else:
                spans.append([a, b, on[0]])
    recs, lost = [], []
    for i, (h, H) in enumerate(hits):
        mine = [(a, b) for a, b, j in spans if j == i]
        if not mine:
            continue
        q = H[h.q_st:h.q_en] if h.strand == 1 else revcomp(H[h.q_st:h.q_en])
        edits, r, at = [], h.r_st, 0
        for n, op in h.cigar:
            if op == 8:
                edits += [(r + x, R[r + x], q[at + x]) for x in range(n)]
            elif op == 1:
                edits.append((r, "", q[at:at + n]))
            elif op == 2:
                edits.append((r, R[r:r + n], ""))
            r += n * (op in (2, 7, 8)); at += n * (op in (1, 7, 8))
        for p, old, new in join_edits(R, edits):
            e = p + len(old)
            if any(a <= p and e <= b for a, b in mine) and not set(old + new) - set("ACGT"):
                recs.append((p, old, new))
            else:   # an insertion has no base of its own: the ones beside it
                lost += [(max(a, p - (p == e)), min(b, e + (p == e))) for a, b in mine]
    return sorted(set(recs)), [tuple(x) for x in reference.subtract([x[:2] for x in spans], [x for x in lost if x[0] < x[1]])]


def write_export(path, chrom, start, calls, covered):
    """calls, covered: {(sample, "1" or "2"): ...}. A haplotype not compared over a whole record gets a dot."""
    samples = sorted({s for s, _ in calls})
    with open(path, "w") as fh:
        fh.write(f"##fileformat=VCFv4.2\n##source=arms.py export\n##contig=<ID={chrom}>\n"
                 '##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotype from the haplotype alignments">\n')
        fh.write("\t".join("#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split() + samples) + "\n")
        own = {h: set(v) for h, v in calls.items()}
        for r in sorted(set().union(*own.values())):
            gt = ["|".join("." if not any(a <= r[0] and r[0] + len(r[1]) <= b for a, b in covered.get((s, h), ()))
                           else "1" if r in own[(s, h)] else "0" for h in "12") for s in samples]
            fh.write("\t".join([chrom, str(start + r[0] + 1), ".", r[1], r[2], "60", "PASS", ".", "GT", *gt]) + "\n")


def write_covered(path, chrom, start, covered):
    with open(path, "w") as fh:
        for (s, h), spans in sorted(covered.items()):
            fh.writelines(f"{chrom}\t{start + a}\t{start + b}\t{s}\t{h}\n" for a, b in spans)


def build(source, gfa, out_dir, arms, region_start=None):
    chrom, start, R, haps = split_source(read_fasta(source), region_start)
    os.makedirs(out_dir, exist_ok=True)
    out = {"schema_version": schema.SCHEMA_VERSION, "source_sha256": sha256(source), "arms": {}}
    for arm in arms:
        base = os.path.join(out_dir, schema.ARMS[arm][0])
        vcf, cov = base + ".vcf", base + ".covered.tsv"
        if arm == "A":
            import score_vs_truth
            score_vs_truth.graph_vcf(gfa, vcf, chrom, start, None, "-l 0 -a 10000")
            cov = None   # vg deconstruct writes a dot where a haplotype has no path through the site
        elif arm in "BD":
            import pathwalk_call
            pathwalk_call.main([gfa, vcf, "--region-start", str(start), "--covered", cov] + (["--exact"] if arm == "D" else []))
        else:
            got = {h: direct_calls(R, c) for h, c in haps.items()}
            write_export(vcf, chrom, start, {h: x[0] for h, x in got.items()}, {h: x[1] for h, x in got.items()})
            write_covered(cov, chrom, start, {h: x[1] for h, x in got.items()})
        out["arms"][arm] = {"vcf": os.path.basename(vcf), "vcf_sha256": sha256(vcf), "tools": PRESETS[arm]["tools"],
                            "covered": cov and os.path.basename(cov), "covered_sha256": cov and sha256(cov),
                            "graph_sha256": sha256(gfa) if PRESETS[arm]["uses_graph"] else None}
    with open(os.path.join(out_dir, "exports.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    return out


def matched(source, exports_json, region_start=None):
    """(problems, per-arm counts, {arm: export}, {arm: covered or None}): did every arm get the same input?"""
    with open(exports_json) as fh:
        meta = json.load(fh)
    chrom, start, R, haps = split_source(read_fasta(source), region_start)
    where = os.path.dirname(os.path.abspath(exports_json))
    bad, counts, ex, cov = [], {}, {}, {}
    if meta["source_sha256"] != sha256(source):
        bad.append(("source_changed", "all"))
    graphs = {arm: x["graph_sha256"] for arm, x in meta["arms"].items() if PRESETS[arm]["uses_graph"]}
    if len(set(graphs.values())) > 1 or None in graphs.values():
        bad.append(("arms_used_different_graphs", ",".join(sorted(graphs))))
    donors = {s for s, _ in haps}
    for arm, x in meta["arms"].items():
        vcf, c = os.path.join(where, x["vcf"]), x["covered"] and os.path.join(where, x["covered"])
        if x["tools"] != PRESETS[arm]["tools"]:
            bad.append(("preset_changed", arm))
        if sha256(vcf) != x["vcf_sha256"] or c and sha256(c) != x["covered_sha256"]:
            bad.append(("file_changed", arm))
        ex[arm] = read_export(vcf, chrom, start, len(R))
        cov[arm] = read_covered(c, start) if c else None
        if {s for s, _ in ex[arm]} != donors:
            bad.append(("donors_differ", arm))
        real = [ex[arm][h] for h in haps if h in ex[arm]]
        counts[arm] = {"haplotypes": len(real), "calls": sum(len(r["calls"]) for r in real),
                       "missing_genotypes": sum(len(r["missing"]) for r in real),
                       "unphased_genotypes": sum(len(r["unphased"]) for r in real),
                       "alleles_not_sequence_resolved": sum(len(r["unusable"]) for r in real),
                       "reference_bp_compared": None if cov[arm] is None else sum(
                           b - a for h in haps for a, b in cov[arm].get(h, ()))}
    return bad, counts, ex, cov


def read_reads(paths):
    """Molecules from FASTQ or FASTA files; records that share a name (without /1 or /2) are one molecule."""
    for path in paths:
        with (gzip.open if path.endswith(".gz") else open)(path, "rt") as fh:
            name, seq = None, []
            line = fh.readline()
            if line.startswith("@"):
                while line:
                    mol, s = line[1:].split()[0], fh.readline().strip()
                    fh.readline(); fh.readline()
                    yield copy_evidence.Molecule(mol[:-2] if mol[-2:] in ("/1", "/2") else mol, (s,))
                    line = fh.readline()
                continue
            while line:
                if line.startswith(">"):
                    if name:
                        yield copy_evidence.Molecule(name, ("".join(seq),))
                    name, seq = line[1:].split()[0], []
                    name = name[:-2] if name[-2:] in ("/1", "/2") else name
                else:
                    seq.append(line.strip())
                line = fh.readline()
            if name:
                yield copy_evidence.Molecule(name, ("".join(seq),))


def read_genes(path, chrom, start, rlen):
    out = []
    with open(path) as fh:
        for line in fh:
            if line.strip() and not line.startswith("#"):
                name, c, a, b, strand = line.split()
                g = copy_evidence.Gene(name, int(a) - start, int(b) - start, strand)
                if c != chrom or g.start < 1 or g.end >= rlen or g.start >= g.end or strand not in "+-":
                    raise SystemExit(f"FATAL: gene {name} does not lie inside the GRCh38 region")
                out.append(g)
    return out


def run_outcomes(a):
    """Every arm's panel under one rule, with every answer the reads could give, through the readout's own checks."""
    chrom, start, R, _ = split_source(read_fasta(a.source), a.region_start)
    genes = read_genes(a.genes, chrom, start, len(R))
    with open(a.rule) as fh:
        rule = copy_evidence.Rule(**json.load(fh))
    fasta = lambda p: tuple(read_fasta(p).values()) if p else ()  # noqa: E731
    bad, _, ex, cov = matched(a.source, a.exports, a.region_start)
    res = {"schema_version": schema.SCHEMA_VERSION, "rule_sha256": rule.digest(), "not_matched": [list(b) for b in bad], "arms": {}}
    for arm in ex:
        arm_id = arm + "+" if arm + "+" in schema.ARMS else arm
        row = dict(schema_version=schema.SCHEMA_VERSION, run_id="outcomes", specimen_key="none", arm=arm_id, replicate=0)
        tried, problems, panel = copy_evidence.outcomes(R, chrom, start, genes, ex[arm], rule, row, covered=cov[arm],
                                                        controls=fasta(a.controls), convertible=fasta(a.convertible),
                                                        name_flank=copy_evidence.NAMED_BY_FLANK.get(copy_evidence.locus_of(genes), 0))
        res["arms"][arm_id] = {"answers_tried": tried, "problems": problems, "panel": panel}
    with open(a.out, "w") as fh:
        json.dump(res, fh, indent=1)
    n = len(bad) + sum(len(x["problems"]) for x in res["arms"].values())
    print(f"outcomes: {len(ex)} arms, {n} problems; see {a.out}")
    raise SystemExit(1 if n else 0)


def run_readout(a):
    bad, counts, ex, cov = matched(a.source, a.exports, a.region_start)
    os.makedirs(a.out_dir, exist_ok=True)
    report = {"schema_version": schema.SCHEMA_VERSION, "matched": not bad, "problems": [list(b) for b in bad], "panels": counts}
    path = os.path.join(a.out_dir, "matched.json")
    if bad:
        with open(path, "w") as fh:
            json.dump(report, fh, indent=1)
        raise SystemExit(f"FATAL: the arms are not matched: {bad}")
    chrom, start, R, _ = split_source(read_fasta(a.source), a.region_start)
    genes = read_genes(a.genes, chrom, start, len(R))
    with open(a.rule) as fh:
        rule = copy_evidence.Rule(**json.load(fh))
    fasta = lambda p: tuple(read_fasta(p).values()) if p else ()  # noqa: E731
    given = dict(controls=fasta(a.controls), background=fasta(a.background), convertible=fasta(a.convertible),
                 name_flank=copy_evidence.NAMED_BY_FLANK.get(copy_evidence.locus_of(genes), 0),
                 veto=not a.no_veto)
    if a.wanted:   # one list for all arms, so that all are checked against the same genome-wide count
        want = set()
        for arm in ex:
            want |= copy_evidence.prepare(R, genes, ex[arm], rule, cov[arm], **given)["wanted"]
        with open(a.wanted, "w") as fh:
            fh.writelines(x + "\n" for x in sorted(want))
        return
    found = None
    if a.background_kmers:
        with open(a.background_kmers) as fh:
            found = {min(x, revcomp(x)) for x in fh.read().upper().split()}
    if not a.reads:
        raise SystemExit("FATAL: --reads is needed unless --wanted is given")
    mols = list(read_reads(a.reads))
    report.update(rule_sha256=rule.digest(), molecules=len({m.id for m in mols}),
                  inputs_sha256={k: [sha256(p) for p in (v if isinstance(v, list) else [v])] for k, v in
                                 (("reads", a.reads), ("genes", a.genes), ("controls", a.controls), ("background", a.background),
                                  ("background_kmers", a.background_kmers), ("convertible", a.convertible)) if v}, readout={})
    for arm in ex:
        arm_id = arm + "+" if arm + "+" in schema.ARMS else arm
        row = dict(schema_version=schema.SCHEMA_VERSION, run_id=a.run_id, specimen_key=a.specimen, arm=arm_id, replicate=a.replicate)
        rows, execution, report["readout"][arm_id] = copy_evidence.readout(
            R, chrom, start, genes, ex[arm], mols, rule, row, cov[arm], background_kmers=found, **given)
        for kind, table in (("predictions", rows), ("execution", execution)):
            with open(os.path.join(a.out_dir, f"{schema.ARMS[arm_id][0]}.{kind}.jsonl"), "w") as fh:
                fh.writelines(json.dumps(r, sort_keys=True) + "\n" for r in table)
    with open(path, "w") as fh:
        json.dump(report, fh, indent=1)


# ---- reconstruction ----

def grid_anchors(R, k, step):
    """{k-mer: position} for every step-th k-mer that R has once, counting both strands."""
    grid = {R[p:p + k]: p for p in range(0, len(R) - k + 1, step) if set(R[p:p + k]) <= set("ACGT")}
    want = set(grid) | {revcomp(x) for x in grid}
    n = collections.Counter(R[i:i + k] for i in range(len(R) - k + 1) if R[i:i + k] in want)
    return {x: p for x, p in grid.items() if n[x] == 1 and (n[revcomp(x)] == 0 or revcomp(x) == x)}


def rising(pairs):
    """Longest subset of (r, h), sorted by r, in which h rises too."""
    tails, idx, prev = [], [], []
    for i, (_, h) in enumerate(pairs):
        j = bisect.bisect_left(tails, h)
        prev.append(idx[j - 1] if j else -1)
        tails[j:j + 1] = [h]; idx[j:j + 1] = [i]
    out, i = [], idx[-1] if idx else -1
    while i >= 0:
        out.append(pairs[i]); i = prev[i]
    return out[::-1]


def reach_of(R, call):
    """The stretch of R over which an insertion or deletion can slide without changing the sequence it spells."""
    a, b = call[:2]
    s, e, ins = trim(a, call[2], call[3])
    if (s == e) == (not ins):   # a substitution or replacement stays where it is
        return a, b
    x, y, lo = s, e, 0          # deletion of R[s:e], or insertion of ins at s
    if s == e:
        n = len(ins)
        while x > 0 and R[x - 1] == ins[n - 1 - lo % n]:
            x -= 1; lo += 1
        hi = 0
        while y < len(R) and R[y] == ins[hi % n]:
            y += 1; hi += 1
    else:
        n = e - s
        while x > 0 and R[x - 1] == R[x - 1 + n]:
            x -= 1
        while y < len(R) and R[y] == R[y - n]:
            y += 1
    return min(a, x), max(b, y)


def placed(contigs, anchors, k):
    """{(contig, strand): [(R position, position in the contig on that strand)]} for the anchors a haplotype has once."""
    seen = collections.defaultdict(list)
    rc = {revcomp(x): x for x in anchors}
    for name, H in contigs.items():
        for i in range(len(H) - k + 1):
            x = H[i:i + k]
            if x in anchors:
                seen[x].append((name, "+", i))
            elif x in rc:
                seen[rc[x]].append((name, "-", len(H) - k - i))
    by = collections.defaultdict(list)
    for x, hits in seen.items():
        if len(hits) == 1:
            name, strand, i = hits[0]
            by[(name, strand)].append((anchors[x], i))
    return by


def tile(contigs, anchors, k):
    """[(sequence, [(R position, position in sequence)])] for the contigs of one haplotype, on GRCh38's strand.
    Contigs whose GRCh38 span overlaps that of a better anchored contig are left out and counted."""
    by, cands = placed(contigs, anchors, k), []
    for name, H in contigs.items():
        chains = {d: rising(sorted(by[(name, d)])) for d in "+-"}
        d = "+" if len(chains["+"]) >= len(chains["-"]) else "-"
        if len(chains[d]) > 1:
            cands.append((chains[d], H if d == "+" else revcomp(H)))
    kept = []
    for ch, H in sorted(cands, key=lambda c: -len(c[0])):
        if all(ch[-1][0] <= o[0][0] or o[-1][0] <= ch[0][0] for _, o in kept):
            kept.append((H, ch))
    return sorted(kept, key=lambda x: x[1][0][0]), len(contigs) - len(kept)


def tile_both(contigs, anchors, k):
    """As tile, but a stretch of GRCh38 that the best chain leaves out is looked for on the other strand and on the other
    contigs, and so on inside it. [(sequence, chain, on the best chain's contig and strand)] and the contigs not used."""
    by = {x: sorted(v) for x, v in placed(contigs, anchors, k).items()}

    def fill(lo, hi):
        best, key = [], None
        for x, v in sorted(by.items()):
            ch = rising(v[bisect.bisect_left(v, (lo,)):bisect.bisect_left(v, (hi,))])
            if len(ch) > len(best):
                best, key = ch, x
        if len(best) < MIN_PIECE_ANCHORS:
            return []
        out, run = [], []
        for p, q in zip([None, *best], [*best, None]):
            a, b = lo if p is None else p[0] + 1, hi if q is None else q[0]
            inner = fill(a, b) if b - a >= MIN_PIECE_BP else []
            if inner and run:
                out.append((key, run)); run = []
            out += inner
            if q is not None:
                run.append(q)
        return out + ([(key, run)] if run else [])

    pieces = fill(0, max(anchors.values()) + 1)
    size = collections.Counter()
    for key, ch in pieces:
        size[key] += len(ch)
    main = max(size, key=lambda x: (size[x], x), default=None)
    seqs = {x: contigs[x[0]] if x[1] == "+" else revcomp(contigs[x[0]]) for x in size}
    return [(seqs[x], ch, x == main) for x, ch in pieces], len(contigs) - len({x[0] for x in size})


def strict(R, a, b, calls):
    """R[a:b] with every call applied by its changed bases only; None when two different calls touch the same bases."""
    ed = sorted({trim(c[0], c[2], c[3]) for c in calls})
    if any(not disjoint(x, y) for i, x in enumerate(ed) for y in ed[i + 1:]):
        return None
    out, at = [], a
    for s, e, ins in ed:
        out += [R[at:s], ins]; at = e
    return "".join(out) + R[at:b]


def judge(R, a, b, S, export, covered=None):
    """(reason, calls skipped) for one segment of one haplotype in one export."""
    def touches(spans):
        return any(x[0] < b and a < x[1] for x in spans)
    ref = R[a:b]
    if "N" in S or "N" in ref:
        return "source_has_n", 0
    for field, reason in (("missing", "genotype_missing"), ("unphased", "genotype_unphased"),
                          ("unusable", "allele_not_sequence_resolved")):
        if touches(export[field]):
            return reason, 0
    calls = [c for c in export["calls"] if a <= c[0] and c[1] <= b]
    got, _, skipped = compose(R, a, b, calls)
    n = len(skipped)
    if got == S:
        return ("skipped_call_redundant" if n else "matches_source" if S != ref else "matches_reference"), n
    if n and strict(R, a, b, calls) == S:
        return "lost_in_conversion", n
    if S == ref:
        return "false_variant", n
    s, e, ins = trim(0, ref, S)
    if e - s > 1 and ins == revcomp(ref[s:e]) and len(ins) >= 20:   # shorter ones are ordinary substitutions
        return "inversion_not_represented", n
    if not calls:
        if covered is not None and not any(x <= a and b <= y for x, y in covered):
            return "reference_by_default", n
        return "variant_omitted", n
    return ("altered_with_skipped_calls" if n else "altered"), n


def settle(segs, H, verdicts):
    """Join up to three neighbouring segments when an arm fails on the outer two and spells them together: the
    export put the change on the other side of a boundary, which is the same sequence and no error."""
    wrong = lambda x: DISPOSITIONS[x[0]][0] == "misrepresented"  # noqa: E731
    out = []
    for seg in segs:
        out.append(seg)
        for n in (2, 3):
            if len(out) < n or not any(wrong(out[-n][4][arm]) and wrong(x) for arm, x in out[-1][4].items()):
                continue
            a, ha, b, hb = *out[-n][:2], *out[-1][2:4]
            both = verdicts(a, b, H[ha:hb])
            if any(wrong(out[-n][4][arm]) and wrong(out[-1][4][arm]) and not wrong(x) for arm, x in both.items()):
                out[-n:] = [(a, ha, b, hb, both)]
                break
    return out


def reconstruct(R, haps, exports, k=31, step=25, covered=None, rows=None, both=False):
    """haps: {(sample, hap): {contig: sequence}}; exports: {arm: read_export()}; covered: {arm: {(sample, hap): spans}}.
    rows: a list to fill with (arm, sample, hap, start, end, reason) for every segment that is not matches_reference.
    both: also compare what lies on the other strand (tile_both), and count it apart as well."""
    covered = covered or {}
    for arm, ex in exports.items():
        if {s for s, _ in ex} != {s for s, _ in haps}:
            raise SystemExit(f"FATAL: arm {arm} does not have the source's donors")
    if any(h not in ("1", "2") for _, h in haps):
        raise SystemExit("FATAL: haplotypes must be named 1 and 2")
    anchors = grid_anchors(R, k, step)
    if not anchors:
        raise SystemExit("FATAL: GRCh38 has no unique anchor; lower --step or raise --anchor")
    total, per = collections.Counter(), {arm: collections.defaultdict(collections.Counter) for arm in exports}
    paired = collections.defaultdict(collections.Counter)
    for hap, contigs in sorted(haps.items()):
        chains, dropped = tile_both(contigs, anchors, k) if both else tile(contigs, anchors, k)
        total["haplotypes"] += 1
        total["contigs_not_compared"] += dropped
        total["reference_bp"] += len(R)
        first = {arm: {f: [x[0] for x in items] for f, items in ex[hap].items()} for arm, ex in exports.items()}
        spans = sorted({reach_of(R, c) if len(c) == 4 else c for ex in exports.values() for f in ex[hap].values() for c in f})
        starts, reach, far = [x[0] for x in spans], [], 0
        for x in spans:
            far = max(far, x[1]); reach.append(far)
        def cut_ok(p):   # no call of any arm, wherever it could slide, starts before p and ends after it
            i = bisect.bisect_left(starts, p)
            return i == 0 or reach[i - 1] <= p
        for H, ch, *main in chains:
            other = both and not main[0]
            cuts = [x for x in ch if cut_ok(x[0])]
            total["anchors_inside_calls"] += len(ch) - len(cuts)
            if len(cuts) < 2:
                total["pieces_not_compared" if both else "contigs_not_compared"] += 1; continue
            if other:
                total["other_strand_or_contig_pieces"] += 1
                total["other_strand_or_contig_bp"] += cuts[-1][0] - cuts[0][0]
            total["reference_bp_compared"] += cuts[-1][0] - cuts[0][0]
            total["source_bp_compared"] += cuts[-1][1] - cuts[0][1]
            def verdicts(a, b, S):
                out = {}
                for arm, ex in exports.items():
                    here = {f: items[bisect.bisect_left(first[arm][f], a):bisect.bisect_left(first[arm][f], b)]
                            for f, items in ex[hap].items()}
                    out[arm] = judge(R, a, b, S, here, covered.get(arm, {}).get(hap, []) if arm in covered else None)
                return out
            segs = [(a, ha, b, hb, verdicts(a, b, H[ha:hb])) for (a, ha), (b, hb) in zip(cuts, cuts[1:])]
            for a, ha, b, hb, got in settle(segs, H, verdicts):
                S = H[ha:hb]
                total["segments"] += 1
                total["segments_source_differs"] += S != R[a:b]
                for arm, (reason, n) in got.items():
                    per[arm]["segments"][reason] += 1
                    per[arm]["reference_bp"][reason] += b - a
                    per[arm]["calls_skipped"][reason] += n
                    if other:
                        per[arm]["other_strand_or_contig"][reason] += 1
                    if n:
                        per[arm]["disputed_segments"][DISPOSITIONS[reason][0]] += 1
                    if rows is not None and reason != "matches_reference":
                        rows.append((arm, *hap, a, b, reason))
                got = {arm: x[0] for arm, x in got.items()}
                names = list(exports)
                for i, x in enumerate(names):
                    for y in names[i + 1:]:
                        if S != R[a:b] or {got[x], got[y]} != {"matches_reference"}:
                            paired[f"{x}|{y}"]["|".join(DISPOSITIONS[got[z]][0] for z in (x, y))] += 1
    out = {}
    for arm, t in per.items():
        status = collections.Counter()
        for reason, n in t["segments"].items():
            status[DISPOSITIONS[reason][0]] += n
        if sum(status.values()) != total["segments"]:
            raise SystemExit(f"FATAL: arm {arm} has segments without a disposition")
        out[arm] = {"status": dict(status), **{f: {r: n for r, n in t[f].items() if n} for f in
                                               ("segments", "reference_bp", "calls_skipped", "disputed_segments",
                                                *(["other_strand_or_contig"] if both else []))}}
    return {"schema_version": schema.SCHEMA_VERSION, "evidence": "source_assembly", "settings": {"anchor": k, "step": step, **({"both_strands": True} if both else {})},
            "totals": dict(total), "arms": out,
            "paired_status_where_source_or_export_differs": {x: dict(v) for x, v in paired.items()}}


def read_covered(path, start):
    out = collections.defaultdict(list)
    with open(path) as fh:
        for line in fh:
            _, a, b, s, h = line.rstrip("\n").split("\t")
            out[(s, h)].append((int(a) - start, int(b) - start))
    return out


def main(argv=None):
    def pair(x):
        arm, eq, path = x.partition("=")
        if not eq or arm not in schema.ARMS:
            raise argparse.ArgumentTypeError(f"{x!r} is not ARM=FILE with an arm of schema.ARMS")
        return arm, path
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("donors"); d.add_argument("--graph", required=True); d.add_argument("--roster", required=True)
    r = sub.add_parser("reconstruct"); r.add_argument("--covered", type=pair, action="append", default=[])
    r.add_argument("--anchor", type=int, default=31); r.add_argument("--step", type=int, default=25); r.add_argument("--rows")
    r.add_argument("--both-strands", action="store_true")
    e = sub.add_parser("export"); e.add_argument("--graph", required=True); e.add_argument("--out-dir", required=True)
    e.add_argument("--arms", default="A,B,C")
    o = sub.add_parser("readout"); o.add_argument("--reads", nargs="+"); o.add_argument("--replicate", type=int, default=0)
    for x in ("--exports", "--genes", "--rule", "--specimen", "--run-id", "--out-dir"):
        o.add_argument(x, required=True)
    for x in ("--controls", "--background", "--background-kmers", "--wanted", "--convertible"):
        o.add_argument(x)
    o.add_argument("--no-veto", action="store_true", help="panel copies without a name do not stop a k-mer from marking a gene")
    c = sub.add_parser("outcomes")
    for x in ("--exports", "--genes", "--rule", "--out"):
        c.add_argument(x, required=True)
    for x in ("--controls", "--convertible"):
        c.add_argument(x)
    for p in (d, r, e, o, c):
        p.add_argument("--source", required=True); p.add_argument("--region-start", type=int)
    for p in (d, r):
        p.add_argument("--out", required=True); p.add_argument("--export", type=pair, action="append", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "readout":
        return run_readout(a)
    if a.cmd == "outcomes":
        return run_outcomes(a)
    if a.cmd == "export":
        arms = a.arms.split(",")
        if set(arms) - set(PRESETS) or len(set(arms)) != len(arms):
            ap.error(f"--arms takes each of {','.join(PRESETS)} at most once")
        return build(a.source, a.graph, a.out_dir, arms, a.region_start)
    if len(dict(a.export)) != len(a.export):
        ap.error("an arm is given twice")
    if a.cmd == "donors":
        bad, res = donors(a.source, a.graph, a.roster, dict(a.export), a.region_start)
        for b in bad:
            print("\t".join(x or "-" for x in b), file=sys.stderr)
    else:
        chrom, start, R, haps = split_source(read_fasta(a.source), a.region_start)
        rows = [] if a.rows else None
        res = reconstruct(R, haps, {arm: read_export(v, chrom, start, len(R)) for arm, v in a.export}, a.anchor, a.step,
                          {arm: read_covered(p, start) for arm, p in a.covered}, rows, a.both_strands)
        if a.rows:
            with open(a.rows, "w") as fh:
                fh.write("arm\tsample\thap\tstart0\tend0\treason\n")
                fh.writelines(f"{arm}\t{s}\t{h}\t{start + x}\t{start + y}\t{why}\n" for arm, s, h, x, y, why in rows)
    with open(a.out, "w") as fh:
        json.dump(res, fh, indent=1)
    if a.cmd == "donors" and bad:
        raise SystemExit(f"FATAL: {len(bad)} donor problems; see {a.out}")


if __name__ == "__main__":
    main()
