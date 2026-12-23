#!/usr/bin/env python3
"""Frontier held-out test (docs/frontier/FRONTIER_HELDOUT.md): PanGenie panels from one graph, scored on a sample not in it.

    heldout.py bubbles IN.vcf REF.fa OUT.vcf OUT.alleles.tsv [--gap 31] [--max-missing 0.2]
        Phased per-haplotype calls (vg deconstruct + vcfbub + vcfwave, or pathwalk_call.py; records may overlap)
        -> PanGenie panel: records whose spans overlap or lie closer than --gap bp (PanGenie's k-mer size) are
        merged into one bubble. Each haplotype's allele is GRCh38 over the bubble with its own calls applied;
        the distinct sequences become the ALT alleles, and the TSV keeps which original calls make each allele.
        --audit AUDIT.json also writes what happened to every call on every haplotype (counts only, no sample
        names, positions or sequence); --segdups splits them by segmental duplication. The panel is unchanged.
        A haplotype with '.' at any merged record is '.' in the bubble; bubbles with more than --max-missing of
        the haplotypes missing are dropped (as HPRC did before PanGenie). Every bubble starts with one GRCh38
        anchor base, so no allele is empty.
    heldout.py primitives GENOTYPED.vcf ALLELES.tsv OUT.vcf
        PanGenie's bubble genotypes -> one diploid record per original call (0/1 or 1/1; 0/0 and ./. dropped).
    heldout.py score CALLS.vcf ALLELES.tsv OUT.json --sample S --truth PREFIX --truth-sv PREFIX --ref chr22.fa
            --chrom chr22 --segdups segdups.bed --truvari truvari
        The two truth haplotypes (tier4/truth.sh) become one diploid truth inside both haplotypes' callable BEDs;
        truvari bench with tier3/score_vs_truth.py's settings gives precision/recall/F1 (SD vs other, all sizes
        and SV >= 50 bp) and genotype concordance (matched calls with the truth's zygosity, truvari GTMatch).
        The panel ceiling is the share of truth variants whose normalised allele is exactly one of the panel's.
    heldout.py summarize RES_DIR OUT.json [--set KEY VALUE ...]
    heldout.py toy OUTDIR
        A 3 kb reference, a two-bubble panel with and without a '.' allele, and 30x reads, to check the PanGenie
        image before the long jobs start.
"""
import argparse
import collections
import glob
import gzip
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tier3"))


def read_vcf(path):
    """Yield (chrom, pos0, ref, alts, {sample: [allele or None per haplotype]}) and set read_vcf.samples."""
    op = gzip.open if path.endswith(".gz") else open
    samples = []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                samples = f[9:]
                continue
            gts = {}
            for s, x in zip(samples, f[9:]):
                al = re.split(r"[|/]", x.split(":")[0])
                gts[s] = [None if a == "." else int(a) for a in al]
            yield f[0], int(f[1]) - 1, f[3].upper(), f[4].upper().split(","), gts


def compose(seq, s0, e0, calls):
    """seq[s0:e0] with one haplotype's calls applied left to right; a call that starts before the previous one
    ends is skipped. Returns (sequence, calls applied, calls skipped)."""
    parts, used, skipped, at = [], [], [], s0
    for x in calls:
        if x[0] < at:
            skipped.append(x); continue
        parts += [seq[at:x[0]], x[3]]; at = x[1]; used.append(x)
    return "".join(parts) + seq[at:e0], used, skipped


def trim(p0, ref, alt):
    """(start0, end0, inserted sequence) without the bases REF and ALT share at either end."""
    a = 0
    while a < min(len(ref), len(alt)) and ref[a] == alt[a]:
        a += 1
    b = 0
    while b < min(len(ref), len(alt)) - a and ref[-1 - b] == alt[-1 - b]:
        b += 1
    return p0 + a, p0 + len(ref) - b, alt[a:len(alt) - b]


def disjoint(x, y):
    """Do two trimmed edits touch different bases? Two insertions at one point do not: their order is unknown."""
    return x[1] <= y[0] or y[1] <= x[0] if x[:2] != y[:2] else False


def overlap_kind(x, used):
    """Why call x could not follow the calls already applied to the haplotype."""
    hit = [y for y in used if y[1] > x[0]]
    if any(y[0] == x[0] and y[2:4] == x[2:4] for y in hit):
        return "identical_duplicate"
    t, ty = trim(x[0], x[2], x[3]), [trim(y[0], y[2], y[3]) for y in hit]
    if all(disjoint(t, y) for y in ty):
        return "shared_padding_only"   # the edits themselves do not overlap; composing them needs source evidence
    if any(t[:2] == y[:2] for y in ty):
        return "same_interval"
    return "nested" if any(y[0] <= t[0] and t[1] <= y[1] or t[0] <= y[0] and y[1] <= t[1] for y in ty) else "partial_overlap"


def variant_class(p0, ref, alt):
    s, e, ins = trim(p0, ref, alt)
    n, m = e - s, len(ins)
    if abs(n - m) >= 50:
        return "sv"
    return ("snv" if n == 1 else "mnv") if n == m else "insertion" if n == 0 else "deletion" if m == 0 else "complex"


def sd_zone(p0, ref, alt, sd):
    """Where the changed bases lie; an insertion is a point between two bases."""
    if sd is None:
        return "unclassified"
    s, e, _ = trim(p0, ref, alt)
    for a, b in zip(*sd):
        if s == e and a < s < b or s < e and a <= s and e <= b:
            return "sd_interior"
        if s == e and s in (a, b) or s < e and s < b and a < e:
            return "sd_boundary"
    return "non_sd"


def input_audit(vcf, skip=("GRCh38", "CHM13")):
    """What bubbles() cannot see or takes on trust in its input. Counts are haplotype genotypes unless named otherwise."""
    c, contigs = collections.Counter(), set()
    op = gzip.open if vcf.endswith(".gz") else open
    samples = []
    with op(vcf, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                samples = f[9:]; continue
            contigs.add(f[0]); c["records"] += 1
            ref, alts = f[3].upper(), f[4].upper().split(",")
            for s, x in zip(samples, f[9:]):
                if s in skip:
                    continue
                gt = x.split(":")[0]
                al = re.split(r"[|/]", gt)
                c["missing_genotype"] += al[:2].count(".")
                c["absent_haplotype_column"] += max(0, 2 - len(al))
                c["beyond_two_haplotypes_ignored"] += max(0, len(al) - 2)
                if "/" in gt and len(set(al)) > 1:
                    c["unphased_het_samples_read_as_phased"] += 1
                for a in al[:2]:
                    if a in ("0", "."):
                        continue
                    alt = alts[int(a) - 1]
                    # these haplotypes are written as GRCh38 at the record, not as missing
                    if alt == "*":
                        c["read_as_reference_spanning_deletion"] += 1
                    elif set(alt) - set("ACGTN"):
                        c["read_as_reference_symbolic_alt"] += 1
                    elif set(ref) - set("ACGTN"):
                        c["read_as_reference_non_acgtn_ref"] += 1
                    elif alt == ref:
                        c["alt_equals_ref"] += 1
                    else:
                        c["usable_alt"] += 1
    return dict(sorted((k, v) for k, v in c.items() if v), contigs=len(contigs))


DISPOSITIONS = ("in_alt_allele", "composes_to_reference", "skipped_overlap", "haplotype_masked_missing",
                "bubble_dropped_missing")
OVERLAP_KINDS = ("identical_duplicate", "shared_padding_only", "same_interval", "nested", "partial_overlap")


def panel_audit(trace, n_haps, sd=None):
    """Every (call, carrier haplotype) of bubbles() gets one disposition; the total is checked. Counts only.
    sd: (starts, ends) from score_vs_truth.load_bed(). span_zone uses the merged intervals and the changed bases;
    start_position_zone is the split the published tables use."""
    merged = None
    if sd is not None:
        import score_vs_truth as svt
        merged = [[], []]
        for a, b in zip(*sd):
            if merged[0] and a <= merged[1][-1]:
                merged[1][-1] = max(merged[1][-1], b)
            else:
                merged[0].append(a); merged[1].append(b)
    disp, kinds, tables = collections.Counter(), collections.Counter(), collections.defaultdict(collections.Counter)
    prims, prims_skipped, haps_skipped, cl_skipped, hap_blocks, hap_blocks_skipped = set(), set(), set(), 0, 0, 0
    histories = no_alt = dropped = carriers = 0
    for t in trace:
        cl_kinds = 0
        by_allele = collections.defaultdict(set)
        dropped += t["dropped"]
        no_alt += not t["dropped"] and not any(h["alt"] for h in t["haps"].values())
        for hp, h in t["haps"].items():
            if h["skipped"]:
                hap_blocks_skipped += 1; haps_skipped.add(hp); cl_kinds += 1
            if h["alt"]:
                by_allele[h["seq"]].add(tuple(x[:4] for x in h["used"]))
        histories += sum(len(v) > 1 for v in by_allele.values())
        cl_skipped += cl_kinds > 0
        with_calls = set()
        for x in t["calls"]:
            key = x[:4]
            prims.add(key)
            cls, zone = variant_class(x[0], x[2], x[3]), sd_zone(x[0], x[2], x[3], merged)
            start = "unclassified" if sd is None else "sd" if svt.in_bed(x[0], sd) else "other"
            for hp in x[4]:
                carriers += 1; with_calls.add(hp)
                h = t["haps"].get(hp)
                if t["dropped"]:
                    d = "bubble_dropped_missing"
                elif h is None:
                    d = "haplotype_masked_missing"
                elif any(x is y for y in h["skipped"]):
                    d = "skipped_overlap"
                    kinds[overlap_kind(x, h["used"])] += 1; prims_skipped.add(key)
                else:
                    d = "in_alt_allele" if h["alt"] else "composes_to_reference"
                disp[d] += 1
                for name, v in (("variant_class", cls), ("span_zone", zone), ("start_position_zone", start),
                                ("missingness", "with_missing" if t["missing"] else "complete")):
                    tables[f"{name}:{v}"][d] += 1
        hap_blocks += len(with_calls)
    if sum(disp.values()) != carriers:
        raise SystemExit(f"FATAL: {carriers} carrier applications, {sum(disp.values())} with a disposition")
    by = collections.defaultdict(dict)
    for k, v in sorted(tables.items()):
        name, _, val = k.partition(":")
        by[name][val] = dict(v)
    return {"schema_version": 1, "unit": "one call on one carrier haplotype",
            "carrier_applications": carriers, "dispositions": {d: disp[d] for d in DISPOSITIONS},
            "skipped_by_kind": {k: kinds[k] for k in OVERLAP_KINDS}, "by": dict(by),
            "denominators": {"distinct_calls": len(prims), "distinct_calls_skipped": len(prims_skipped),
                             "bubbles": len(trace), "bubbles_with_skips": cl_skipped,
                             "bubbles_dropped_missing": dropped, "bubbles_without_alt": no_alt,
                             "haplotypes": n_haps, "haplotypes_with_skips": len(haps_skipped),
                             "haplotype_bubbles_with_calls": hap_blocks, "haplotype_bubbles_with_skips": hap_blocks_skipped},
            "alt_alleles_with_several_encodings": histories}


def bubbles(vcf, ref_fa, out_vcf, out_tsv, gap=31, max_missing=0.2, skip=("GRCh38", "CHM13"), trace=None):
    """trace: a list to fill with what each bubble did with each call, for panel_audit()."""
    import pysam
    prims = []   # (start0, end0, ref, alt, carriers, missing): carriers/missing are sets of (sample, hap index)
    chrom, samples = None, None
    for c, p0, ref, alts, gts in read_vcf(vcf):
        chrom = c
        if samples is None:
            samples = [s for s in gts if s not in skip]
        missing = {(s, h) for s in samples for h in range(2) if h >= len(gts[s]) or gts[s][h] is None}
        for k, alt in enumerate(alts, 1):
            if alt == ref or set(alt) - set("ACGTN") or set(ref) - set("ACGTN"):
                continue
            carriers = {(s, h) for s in samples for h in range(min(2, len(gts[s]))) if gts[s][h] == k}
            if carriers:
                prims.append((p0, p0 + len(ref), ref, alt, carriers, missing))
    seq = pysam.FastaFile(ref_fa).fetch(chrom) if chrom else ""
    prims.sort(key=lambda x: (x[0], x[1]))
    clusters, cur, cur_end = [], [], -1
    for x in prims:
        if cur and x[0] < cur_end + max(gap, 1):
            cur.append(x); cur_end = max(cur_end, x[1])
        else:
            if cur:
                clusters.append(cur)
            cur, cur_end = [x], x[1]
    if cur:
        clusters.append(cur)
    haps = [(s, h) for s in samples or [] for h in range(2)]
    stats = collections.Counter(records=len(prims), clusters=len(clusters))
    with open(out_vcf, "w") as fv, open(out_tsv, "w") as ft:
        fv.write("##fileformat=VCFv4.2\n##source=heldout.py bubbles\n")
        fv.write(f"##contig=<ID={chrom},length={len(seq)}>\n")
        fv.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotype from the haplotype paths">\n')
        fv.write("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + (samples or [])) + "\n")
        ft.write("pos\tallele\tcalls\n")
        for cl in clusters:
            s0 = max(0, cl[0][0] - 1)   # anchor base
            e0 = max(x[1] for x in cl)
            missing = set().union(*(x[5] for x in cl))
            done = {}
            if trace is not None:
                trace.append({"calls": cl, "missing": missing, "haps": done, "dropped": len(missing) > max_missing * len(haps)})
            if len(missing) > max_missing * len(haps):
                stats["dropped_missing"] += 1
                continue
            alleles, calls_of, gt = [], {}, {}
            for hp in haps:
                if hp in missing:
                    gt[hp] = "."; continue
                a, used, skipped = compose(seq, s0, e0, [x for x in cl if hp in x[4]])
                if skipped:
                    stats["conflicts_skipped"] += len(skipped)
                if trace is not None:
                    done[hp] = {"seq": a, "alt": a != seq[s0:e0], "used": used, "skipped": skipped}
                if a == seq[s0:e0]:
                    gt[hp] = "0"; continue
                if a not in calls_of:
                    alleles.append(a); calls_of[a] = used
                gt[hp] = str(alleles.index(a) + 1)
            if not alleles:
                stats["no_alt"] += 1
                continue
            stats["bubbles"] += 1; stats["alleles"] += len(alleles)
            fv.write("\t".join([chrom, str(s0 + 1), f"b{s0 + 1}", seq[s0:e0], ",".join(alleles), "60", "PASS", ".", "GT"]
                               + [f"{gt[(s, 0)]}|{gt[(s, 1)]}" for s in samples]) + "\n")
            for a in alleles:
                ft.write(f"{s0 + 1}\t{a}\t" + ";".join(f"{x[0] + 1}:{x[2]}:{x[3]}" for x in calls_of[a]) + "\n")
    stats = dict(stats, haplotypes=len(haps), samples=samples or [])
    return stats


def load_alleles(path):
    out = collections.defaultdict(dict)
    with open(path) as fh:
        next(fh)
        for line in fh:
            pos, a, calls = line.rstrip("\n").split("\t")
            out[int(pos)][a] = [tuple(c.split(":")) for c in calls.split(";")] if calls else []
    return out


def write_diploid(out, chrom, recs, sample="SAMPLE"):
    """recs: {(pos1, ref, alt): GT string}"""
    with open(out, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n")
        for (p, r, a), g in sorted(recs.items(), key=lambda kv: (int(kv[0][0]), kv[0][1], kv[0][2])):
            fh.write(f"{chrom}\t{p}\t.\t{r}\t{a}\t60\tPASS\t.\tGT\t{g}\n")


def primitives(geno_vcf, alleles_tsv, out_vcf, audit=None):
    """audit: a Counter to fill with why bubbles or alleles gave no call."""
    audit = collections.Counter() if audit is None else audit
    table = load_alleles(alleles_tsv)
    recs, chrom, st = {}, "chr", collections.Counter()
    for c, p0, ref, alts, gts in read_vcf(geno_vcf):
        chrom = c
        (g,) = gts.values()
        st["bubbles"] += 1
        if None in g or len(g) != 2:
            st["no_call"] += 1
            audit["no_call_wrong_ploidy" if len(g) != 2 else "no_call_both_missing" if g == [None, None]
                  else "no_call_one_allele_missing"] += 1
            continue
        if g == [0, 0]:
            st["hom_ref"] += 1; continue
        n = collections.Counter()
        for k in g:
            if k:
                calls = table.get(p0 + 1, {}).get(alts[k - 1])
                if calls is None:   # PanGenie changed the bubble: counted, so the summary shows it
                    st["unmatched_alleles"] += 1
                    audit["unmatched_allele_in_known_bubble" if p0 + 1 in table else "unmatched_position"] += 1
                    continue
                for call in calls:
                    n[call] += 1
        for call, m in n.items():
            recs[call] = "1/1" if m == 2 else "0/1"
    write_diploid(out_vcf, chrom, recs)
    st["records"] = len(recs)
    return dict(st)


def intersect_beds(a, b, out):
    def load(p):
        return sorted((l.split()[0], int(l.split()[1]), int(l.split()[2])) for l in open(p) if l.strip())
    A, B, res = load(a), load(b), []
    for c, s, e in A:
        for c2, s2, e2 in B:
            if c2 == c and s2 < e and s < e2:
                res.append((c, max(s, s2), min(e, e2)))
    with open(out, "w") as fh:
        for c, s, e in sorted(res):
            fh.write(f"{c}\t{s}\t{e}\n")
    return out


def norm_set(vcf_gz):
    out = {}
    for c, p0, ref, alts, gts in read_vcf(vcf_gz):
        (g,) = gts.values()
        for a in alts:
            out[(p0, ref, a)] = g
    return out


def gt_concordance(outdir, SD):
    import score_vs_truth as svt
    c = {z: {"tp_comp": 0, "gt_match": 0} for z in ("sd", "other")}
    p = os.path.join(outdir, "tp-comp.vcf.gz")
    if not os.path.exists(p):
        return None
    for line in gzip.open(p, "rt"):
        if line.startswith("#"):
            continue
        f = line.split("\t")
        z = "sd" if svt.in_bed(int(f[1]) - 1, SD) else "other"
        m = re.search(r"(?:^|;)GTMatch=(-?\d+)", f[7])
        if m is None:
            return None
        c[z]["tp_comp"] += 1; c[z]["gt_match"] += m.group(1) == "0"
    t = {k: c["sd"][k] + c["other"][k] for k in ("tp_comp", "gt_match")}
    res = {z: dict(v, concordance=round(v["gt_match"] / v["tp_comp"], 4) if v["tp_comp"] else None)
           for z, v in dict(c, total=t).items()}
    return res


def ceiling(truth, panel, bed, chrom, SD, sv):
    """Share of truth variants (start inside BED) whose normalised (pos, ref, alt) is in the panel."""
    import score_vs_truth as svt
    B = svt.load_bed(bed, chrom)
    c = {z: [0, 0] for z in ("sd", "other")}
    for (p0, r, a) in truth:
        if sv and abs(len(r) - len(a)) < 50:
            continue
        if not svt.in_bed(p0, B):
            continue
        z = "sd" if svt.in_bed(p0, SD) else "other"
        c[z][0] += 1; c[z][1] += (p0, r, a) in panel
    c["total"] = [c["sd"][0] + c["other"][0], c["sd"][1] + c["other"][1]]
    return {z: {"truth": n, "in_panel": k, "fraction": round(k / n, 4) if n else None} for z, (n, k) in c.items()}


def score(a):
    import score_vs_truth as svt
    SD = svt.load_bed(a.segdups, a.chrom)
    svt.SD = SD
    work = os.path.splitext(a.out_json)[0] + "_work"
    os.makedirs(work, exist_ok=True)
    s = a.sample
    hapsets = []
    for h in (1, 2):
        t = os.path.join(work, f"truth_h{h}.vcf")
        open(t, "w").write(open(f"{a.truth}_{s}_{h}.vcf").read())
        hapsets.append(norm_set(svt.norm(t, a.ref, a.chrom)))
    keys = set(hapsets[0]) | set(hapsets[1])
    truth = {(str(p0 + 1), r, al): "1|1" if k in hapsets[0] and k in hapsets[1] else "1|0" if k in hapsets[0] else "0|1"
             for k in keys for (p0, r, al) in [k]}
    tv = os.path.join(work, "truth_dip.vcf")
    write_diploid(tv, a.chrom, truth, s)
    base = svt.norm(tv, a.ref, a.chrom)
    beds = {"all": intersect_beds(f"{a.truth}_{s}_1.bed", f"{a.truth}_{s}_2.bed", os.path.join(work, "callable.bed")),
            "sv": intersect_beds(f"{a.truth_sv}_{s}_1.bed", f"{a.truth_sv}_{s}_2.bed", os.path.join(work, "callable_sv.bed"))}
    cv = os.path.join(work, "calls.vcf")
    open(cv, "w").write(open(a.calls).read())
    comp = svt.norm(cv, a.ref, a.chrom)
    res = {"sample": s, "calls": a.calls, "callable_bp": {m: sum(int(l.split()[2]) - int(l.split()[1]) for l in open(b))
                                                          for m, b in beds.items()}}
    for m in ("all", "sv"):
        od = os.path.join(work, f"truvari_{m}")
        os.system(f"rm -rf {od}")
        parts = svt.bench(a.truvari, base, comp, beds[m], od, m == "sv")
        res[m] = {z: svt.prf(parts["tp-base"][z], parts["fn"][z], parts["tp-comp"][z], parts["fp"][z]) for z in ("sd", "other")}
        res[m]["total"] = svt.prf(*(parts[k]["sd"] + parts[k]["other"] for k in ("tp-base", "fn", "tp-comp", "fp")))
        try:
            res[m]["genotype"] = gt_concordance(od, SD)
        except Exception as e:   # keep the F1 numbers if the GT annotation is not what we expect
            res[m]["genotype"] = {"error": repr(e)}
        sj = os.path.join(od, "summary.json")
        if os.path.exists(sj):
            res[m]["truvari_gt_concordance"] = json.load(open(sj)).get("gt_concordance")
    # panel ceiling: every allele of the panel, normalised the same way, against the normalised diploid truth
    pv = os.path.join(work, "panel.vcf")
    calls = {c for al in load_alleles(a.alleles).values() for cs in al.values() for c in cs}
    write_diploid(pv, a.chrom, {c: "0/1" for c in calls})
    panel = set(norm_set(svt.norm(pv, a.ref, a.chrom)))
    tset = set(norm_set(base))
    res["panel_ceiling"] = {m: ceiling(tset, panel, beds[m], a.chrom, SD, m == "sv") for m in ("all", "sv")}
    res["panel_alleles_normalised"] = len(panel)
    json.dump(res, open(a.out_json, "w"), indent=1)
    print(a.out_json, json.dumps({m: res[m]["total"]["f1"] for m in ("all", "sv")}))
    return res


def summarize(res_dir, out, extra=()):
    """panel_<P>.json (bubbles stats), reads_<S>.json, prim_<S>_<P>.json, score_<S>_<P>.json, pangenie.json, ..."""
    d = {"panels": {}, "reads": {}, "samples": {}}
    for p in sorted(glob.glob(os.path.join(res_dir, "**", "*.json"), recursive=True)):
        b = os.path.basename(p)[:-5]
        x = json.load(open(p))
        kind, _, rest = b.partition("_")
        if kind == "panel":
            d["panels"][rest] = x
        elif kind == "reads":
            d["reads"][rest] = x
        elif kind in ("prim", "score"):
            s, panel = rest.split("_", 1)
            d["samples"].setdefault(s, {}).setdefault(panel, {})["pangenie_records" if kind == "prim" else "score"] = x
        else:
            d[b] = x
    for k, v in extra:
        d[k] = v
    in_panel = set().union(*(set(v.get("samples", [])) for v in d["panels"].values())) if d["panels"] else set()
    for s, x in d["samples"].items():
        x["role"] = "in_graph_control" if s in in_panel else "held_out"
    json.dump(d, open(out, "w"), indent=1)
    print(out, {s: {p: v.get("score", {}).get("all", {}).get("total", {}).get("f1") for p, v in x.items() if p != "role"}
                for s, x in d["samples"].items()})
    return d


def toy(out):
    import random
    rnd = random.Random(1)
    ref = "".join(rnd.choice("ACGT") for _ in range(3000))
    alt = lambda b: "A" if b != "A" else "C"  # noqa: E731
    os.makedirs(out, exist_ok=True)
    open(os.path.join(out, "ref.fa"), "w").write(f">chrT\n{ref}\n")
    hap = ref[:999] + alt(ref[999]) + ref[1000:]    # the sample carries the first SNV on one haplotype
    for name, g in (("panel.vcf", ".|0"), ("panel_nomissing.vcf", "0|0")):
        with open(os.path.join(out, name), "w") as fh:
            fh.write(f"##fileformat=VCFv4.2\n##contig=<ID=chrT,length=3000>\n"
                     '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                     "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n"
                     f"chrT\t1000\t.\t{ref[999]}\t{alt(ref[999])}\t.\tPASS\t.\tGT\t1|0\t{g}\n"
                     f"chrT\t2000\t.\t{ref[1999]}\t{alt(ref[1999])}\t.\tPASS\t.\tGT\t0|1\t0|0\n")
    with open(os.path.join(out, "reads.fq"), "w") as fh:
        for i in range(600):
            h = ref if i % 2 else hap
            p = rnd.randrange(0, len(h) - 150)
            fh.write(f"@r{i}\n{h[p:p + 150]}\n+\n{'I' * 150}\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("bubbles"); b.add_argument("vcf"); b.add_argument("ref"); b.add_argument("out_vcf"); b.add_argument("out_tsv")
    b.add_argument("--gap", type=int, default=31); b.add_argument("--max-missing", type=float, default=0.2)
    b.add_argument("--json"); b.add_argument("--audit", help="also write aggregate counts of what became of every call")
    b.add_argument("--segdups", help="BED for the audit's segmental duplication split")
    p = sub.add_parser("primitives"); p.add_argument("vcf"); p.add_argument("alleles"); p.add_argument("out"); p.add_argument("--json")
    p.add_argument("--audit", help="also write why bubbles or alleles gave no call")
    s = sub.add_parser("score"); s.add_argument("calls"); s.add_argument("alleles"); s.add_argument("out_json")
    for k in ("--sample", "--truth", "--truth-sv", "--ref", "--chrom", "--segdups", "--truvari"):
        s.add_argument(k, required=True)
    m = sub.add_parser("summarize"); m.add_argument("res_dir"); m.add_argument("out")
    t = sub.add_parser("toy"); t.add_argument("out")
    m.add_argument("--set", nargs=2, action="append", default=[], metavar=("KEY", "VALUE"), help="extra top-level field")
    a = ap.parse_args(argv)
    if a.cmd == "bubbles":
        trace = [] if a.audit else None
        st = bubbles(a.vcf, a.ref, a.out_vcf, a.out_tsv, a.gap, a.max_missing, trace=trace)
        if a.audit:
            sd = None
            if a.segdups:
                import score_vs_truth as svt
                with open(a.out_vcf) as fh:
                    chrom = next(l for l in fh if l.startswith("##contig")).split("ID=")[1].split(",")[0]
                sd = svt.load_bed(a.segdups, chrom)
            json.dump({"settings": {"gap": a.gap, "max_missing": a.max_missing}, "input": input_audit(a.vcf),
                       "panel": panel_audit(trace, st["haplotypes"], sd)}, open(a.audit, "w"), indent=1)
    elif a.cmd == "primitives":
        why = collections.Counter()
        st = primitives(a.vcf, a.alleles, a.out, why)
        if a.audit:
            json.dump({"schema_version": 1, "genotyped_bubbles": st.get("bubbles", 0), "reasons": dict(why)},
                      open(a.audit, "w"), indent=1)
    elif a.cmd == "score":
        return score(a)
    elif a.cmd == "toy":
        return toy(a.out)
    else:
        return summarize(a.res_dir, a.out, [(k, int(v) if v.isdigit() else v) for k, v in a.set])
    print(json.dumps(st))
    if a.json:
        json.dump(st, open(a.json, "w"), indent=1)


if __name__ == "__main__":
    main()
