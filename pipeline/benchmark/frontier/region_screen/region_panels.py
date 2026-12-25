#!/usr/bin/env python3
"""The parts of region_panels.sh that shell cannot do.

    region_panels.py seqfile IN.fa DIR               one FASTA per haplotype and DIR/seqfile, as cactus-pangenome wants them
    region_panels.py sites IN.fa CACTUS.vcf.gz CACTUS.gfa.gz OUT.vcf
        Minigraph-Cactus's sites as phased records on GRCh38 positions. HPRC's PanGenie route does not use vcfwave. It takes
        a site's alleles apart where their paths through the graph share a node with GRCh38's path (the AT field), and so
        does this. The records of an allele have to give back the allele, or it stops.
    region_panels.py longsites GRAPH.gfa OUT.vcf CHROM START     the standard export with HPRC's limit for a site, 100 kb of
        GRCh38, in place of 10 kb of any allele (needs docker)
    region_panels.py reference IN.fa OUT.fa          a chromosome of N with the region in its place, so that positions are GRCh38's
    region_panels.py summary RES_DIR OUT.json        totals of every step; names nobody
    region_panels.py collect OUT.json RES_DIR...     the summaries of several regions, by the name of their folder
"""
import argparse
import bisect
import glob
import gzip
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, ".."), os.path.join(HERE, "..", "..", "tier3"), os.path.join(HERE, "..", "..", "..", "..")]
from gene_benchmark.arms import hap_of, read_fasta, split_source  # noqa: E402
from heldout import compose  # noqa: E402
from pathwalk_call import revcomp  # noqa: E402

LONG_SITES = "-l 0 -r 100000"   # vcfbub as cactus-pangenome runs it by default
# reconstruct() knows the arms of the gene benchmark by letter; these letters stand for the panels in its output
LETTERS = {"standard": "A", "pathwalk": "B", "mc": "C", "pathwalk_exact": "D"}


def seqfile(source, out_dir):
    from pipeline.prepare.project_chunks import write_record
    os.makedirs(out_dir, exist_ok=True)
    seqs, lines, seen = read_fasta(source), [], set()
    for name, seq in seqs.items():
        sample, hap = hap_of(name)
        genome = sample if sample == "GRCh38" else f"{sample}#{hap}"
        if genome in seen:
            raise SystemExit("FATAL: a haplotype has two sequences")
        seen.add(genome)
        path = os.path.abspath(os.path.join(out_dir, f"{sample}_{hap}.fa"))
        with open(path, "w") as fh:
            write_record(fh, name.split("#", 2)[2].partition(":")[0], seq)
        lines.append(f"{genome}\t{path}\n")
    lines.sort(key=lambda x: not x.startswith("GRCh38\t"))
    with open(os.path.join(out_dir, "seqfile"), "w") as fh:
        fh.writelines(lines)


def read_nodes(gfa):
    out = {}
    with (gzip.open if gfa.endswith(".gz") else open)(gfa, "rt") as fh:
        for line in fh:
            if line.startswith("S\t"):
                _, name, seq = line.rstrip("\n").split("\t")[:3]
                out[name] = seq.upper()
    return out


def inner(walk, nodes):
    """[(oriented node, bases)] between the two ends of a site."""
    steps = re.findall(r"([<>])([^<>]+)", walk)[1:-1]
    return [(d + n, nodes[n] if d == ">" else revcomp(nodes[n])) for d, n in steps]


def shared(ref, alt):
    """[(index in ref, index in alt)] of the nodes both walks pass in the same order, with the most bases on them."""
    once = {}
    for i, (n, _) in enumerate(ref):
        once[n] = None if n in once else i
    pairs = [(once[n], j) for j, (n, _) in enumerate(alt) if once.get(n) is not None]
    ends, best, back = [], [], {}      # for every total, the lowest index in ref it can end on
    for i, j in pairs:
        k = bisect.bisect_left(ends, i) - 1
        total, before = (best[k] if k >= 0 else (0, None))
        total += len(ref[i][1]) or 1
        back[(i, j)] = before
        at = k + 1
        while at < len(ends) and best[at][0] <= total:   # reached further along with no more bases
            del ends[at], best[at]
        if at == len(ends) or ends[at] > i:
            ends.insert(at, i); best.insert(at, (total, (i, j)))
    out, x = [], best[-1][1] if best else None
    while x:
        out.append(x); x = back[x]
    return out[::-1]


def differences(at, ref, alt, R):
    """Records [(start, end, ref, alt)] on R that turn the walk ref, which starts at R[at], into the walk alt."""
    reach = [at]                       # where every node of ref starts on R
    for _, bases in ref:
        reach.append(reach[-1] + len(bases))
    out, i, j = [], 0, 0
    for x, y in [*shared(ref, alt), (len(ref), len(alt))]:
        s, e, b = reach[i], reach[x], "".join(bases for _, bases in alt[j:y])
        if R[s:e] != b:
            if s == e or not b:        # VCF needs a base; the one before is GRCh38's in both
                s -= 1
                b = R[s] + b
            out.append((s, e, R[s:e], b))
        i, j = x + 1, y + 1
    return out


def sites(source, vcf, gfa, out):
    chrom, start, R, haps = split_source(read_fasta(source))
    nodes, samples, names, n = read_nodes(gfa), sorted({s for s, _ in haps}), [], {"sites": 0, "alleles": 0, "records": 0}
    with gzip.open(vcf, "rt") as fh, open(out, "w") as fo:
        fo.write(f'##fileformat=VCFv4.2\n##source=region_panels.py sites\n##contig=<ID={chrom}>\n'
                 '##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased genotype from the haplotype paths">\n')
        fo.write("\t".join("#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split() + samples) + "\n")
        rows = []
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                names = f[9:] if line.startswith("#CHROM") else names
                continue
            if f[0] != chrom:
                raise SystemExit("FATAL: a site lies on another sequence than GRCh38's")
            p, ref, alts = int(f[1]) - 1, f[3].upper(), f[4].upper().split(",")
            info = dict(x.partition("=")[::2] for x in f[7].split(";"))
            walks = [inner(w, nodes) for w in info["AT"].split(",")]
            bases = "".join(s for _, s in walks[0])
            pad = len(ref) - len(bases)
            if R[p:p + len(ref)] != ref or ref[pad:] != bases or pad not in (0, 1) or len(walks) != len(alts) + 1:
                raise SystemExit("FATAL: a site does not lie on GRCh38 as its walk says")
            gt = {s: re.split(r"[|/]", x.split(":")[0]) for s, x in zip(names, f[9:])}
            gt = {s: (gt.get(s, []) + [".", "."])[:2] for s in samples}
            n["sites"] += 1
            of = {}
            for k, (alt, walk) in enumerate(zip(alts, walks[1:]), 1):
                recs = differences(p + pad, walks[0], walk, R)
                got, _, skipped = compose(R, p - 1, p + len(ref), recs)
                if got != R[p - 1] + alt or skipped:
                    raise SystemExit("FATAL: the records of an allele do not give back the allele")
                n["alleles"] += 1
                for r in recs:
                    of.setdefault(r, set()).add(str(k))
            for (a, _, x, y), ks in of.items():
                g = ["|".join("." if v == "." else "1" if v in ks else "0" for v in gt[s]) for s in samples]
                rows.append((a, x, y, g))
        rows.sort(key=lambda r: r[:3])
        for a, x, y, g in rows:
            fo.write("\t".join([chrom, str(start + a + 1), ".", x, y, "60", "PASS", ".", "GT", *g]) + "\n")
        n["records"] = len(rows)
    print(json.dumps(n))
    return n


def reference(source, out):
    with open(source) as fh:
        name, seq = fh.read().split(">")[1].split("\n", 1)
    chrom, _, span = name.split("#")[-1].partition(":")
    with open(out, "w") as fh:
        fh.write(f">{chrom}\n{'N' * int(span.split('-')[0])}{seq.replace(chr(10), '')}{'N' * 1000}\n")


def summary(res_dir):
    read = lambda p: json.load(open(p))
    d = {"schema_version": "1", "steps": {}, "panels": {}}
    with open(os.path.join(res_dir, "steps.tsv")) as fh:
        for f in (line.split() for line in fh):
            d["steps"][f[0]] = dict(zip(("seconds", "cpu_seconds", "peak_memory_mb"), map(int, f[1:4])))
    for p in sorted(glob.glob(os.path.join(res_dir, "panel_*.json"))):
        x = read(p); x.pop("samples", None)
        d["panels"][os.path.basename(p)[6:-5]] = {"converter": x}
    letters = {v: k for k, v in LETTERS.items()}
    d["not_built"] = sorted(os.path.basename(p)[9:] for p in glob.glob(os.path.join(res_dir, "no_panel_*")))
    for name in ("reconstruct", "reconstruct_keep"):
        if name == "reconstruct_keep" and not os.path.exists(os.path.join(res_dir, name + ".json")):
            continue
        x = read(os.path.join(res_dir, name + ".json"))
        for arm, got in x["arms"].items():
            panel = "standard_keep" if name.endswith("keep") else letters[arm]
            mine = d["panels"].setdefault(panel, {})
            mine["against_the_assemblies"] = got
            # of the pieces in which an assembly differs from GRCh38, those that the panel spells as the assembly does
            mine["changed_pieces"] = {"all": x["totals"]["segments_source_differs"], "recovered": got["segments"].get("matches_source", 0)}
        d.setdefault("segments", {k: v for k, v in x.items() if k != "arms"})
    return d


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for cmd, names in (("seqfile", "source out_dir"), ("sites", "source vcf gfa out"), ("longsites", "gfa out chrom start"),
                       ("reference", "source out"), ("summary", "res_dir out"), ("collect", "out")):
        p = sub.add_parser(cmd)
        for n in names.split():
            p.add_argument(n)
    p.add_argument("res_dirs", nargs="+")
    a = ap.parse_args(argv)
    if a.cmd == "seqfile":
        seqfile(a.source, a.out_dir)
    elif a.cmd == "sites":
        sites(a.source, a.vcf, a.gfa, a.out)
    elif a.cmd == "longsites":
        import score_vs_truth
        score_vs_truth.graph_vcf(a.gfa, a.out, a.chrom, int(a.start), None, LONG_SITES)
    elif a.cmd == "reference":
        reference(a.source, a.out)
    else:
        got = summary(a.res_dir) if a.cmd == "summary" else {os.path.basename(os.path.normpath(d)): summary(d) for d in a.res_dirs}
        with open(a.out, "w") as fh:
            json.dump(got, fh, indent=1)


if __name__ == "__main__":
    main()
