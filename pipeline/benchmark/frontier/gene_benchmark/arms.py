#!/usr/bin/env python3
"""Are arms A, B and C built from the same donors, and does each export still spell the assemblies it came from?

    arms.py donors --source IN.fa --graph FINAL.gfa --roster ROSTER.tsv --export A=a.vcf --export B=b.vcf --out OUT.json
        Fails unless the sequences that went into the graph, the graph's own paths and every export hold the same
        haplotypes, each graph path spells its input sequence, and no donor or relative outside the panel partition
        is in any of them. It reads the graph's input, because dropping a VCF column leaves the person in the graph.
        ROSTER.tsv: columns sample, family_cluster, partition (schema.PARTITION).
    arms.py reconstruct --source IN.fa --export A=a.vcf --export B=b.vcf --out OUT.json [--covered B=covered.tsv]
                        [--anchor 31] [--step 25] [--rows ROWS.tsv]
        Applies each haplotype's calls to GRCh38 and compares the result with the haplotype's own assembly.

IN.fa holds the graph's input: GRCh38#0#CHROM:START-END and one SAMPLE#HAP#CONTIG record per donor contig.

How reconstruct compares. k-mers that occur once in GRCh38 and once in the haplotype are anchors; the segments
between consecutive colinear anchors tile the haplotype. The tiling depends on the sequences and not on any arm, so a
difference that every arm missed is still counted. Boundaries inside a call of any arm, or inside the repeat an
indel can slide along, are removed, so all arms answer for the same segments and none is marked down for placing an
indel elsewhere in a repeat. Calls are applied as heldout.py bubbles applies them, which is what the panel gets.
Each segment gets one status and one reason (DISPOSITIONS). This shows whether an export is faithful to the
assembly. It says nothing about whether the assembly is right, and cannot validate copy placement in a new person.

OUT.json holds counts only. ROWS.tsv names samples and positions: keep it in the private workspace.
"""
import argparse
import bisect
import collections
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, ".."), os.path.join(HERE, "..", "..", "..", "..")]
from gene_benchmark import schema  # noqa: E402
from heldout import compose, disjoint, trim  # noqa: E402
from pathwalk_call import revcomp  # noqa: E402

REFERENCES = ("GRCh38", "CHM13")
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


def tile(contigs, anchors, k):
    """[(sequence, [(R position, position in sequence)])] for the contigs of one haplotype, on GRCh38's strand.
    Contigs whose GRCh38 span overlaps that of a better anchored contig are left out and counted."""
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
    cands = []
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


def reconstruct(R, haps, exports, k=31, step=25, covered=None, rows=None):
    """haps: {(sample, hap): {contig: sequence}}; exports: {arm: read_export()}; covered: {arm: {(sample, hap): spans}}.
    rows: a list to fill with (arm, sample, hap, start, end, reason) for every segment that is not matches_reference."""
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
        chains, dropped = tile(contigs, anchors, k)
        total["haplotypes"] += 1
        total["contigs_not_compared"] += dropped
        total["reference_bp"] += len(R)
        spans = sorted({reach_of(R, c) if len(c) == 4 else c for ex in exports.values() for f in ex[hap].values() for c in f})
        starts, reach, far = [x[0] for x in spans], [], 0
        for x in spans:
            far = max(far, x[1]); reach.append(far)
        def cut_ok(p):   # no call of any arm, wherever it could slide, starts before p and ends after it
            i = bisect.bisect_left(starts, p)
            return i == 0 or reach[i - 1] <= p
        for H, ch in chains:
            cuts = [x for x in ch if cut_ok(x[0])]
            total["anchors_inside_calls"] += len(ch) - len(cuts)
            if len(cuts) < 2:
                total["contigs_not_compared"] += 1; continue
            total["reference_bp_compared"] += cuts[-1][0] - cuts[0][0]
            total["source_bp_compared"] += cuts[-1][1] - cuts[0][1]
            at = {arm: {f: 0 for f in ex[hap]} for arm, ex in exports.items()}
            for (a, ha), (b, hb) in zip(cuts, cuts[1:]):
                S = H[ha:hb]
                total["segments"] += 1
                total["segments_source_differs"] += S != R[a:b]
                got = {}
                for arm, ex in exports.items():
                    here = {}
                    for f, items in ex[hap].items():
                        i = at[arm][f]
                        while i < len(items) and items[i][0] < a:
                            i += 1
                        j = i
                        while j < len(items) and items[j][0] < b:
                            j += 1
                        at[arm][f] = j; here[f] = items[i:j]
                    reason, n = judge(R, a, b, S, here, covered.get(arm, {}).get(hap, []) if arm in covered else None)
                    got[arm] = reason
                    per[arm]["segments"][reason] += 1
                    per[arm]["reference_bp"][reason] += b - a
                    per[arm]["calls_skipped"][reason] += n
                    if n:
                        per[arm]["disputed_segments"][DISPOSITIONS[reason][0]] += 1
                    if rows is not None and reason != "matches_reference":
                        rows.append((arm, *hap, a, b, reason))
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
                                               ("segments", "reference_bp", "calls_skipped", "disputed_segments")}}
    return {"schema_version": schema.SCHEMA_VERSION, "evidence": "source_assembly", "settings": {"anchor": k, "step": step},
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
    for p in (d, r):
        p.add_argument("--source", required=True); p.add_argument("--out", required=True)
        p.add_argument("--export", type=pair, action="append", required=True); p.add_argument("--region-start", type=int)
    a = ap.parse_args(argv)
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
                          {arm: read_covered(p, start) for arm, p in a.covered}, rows)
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
