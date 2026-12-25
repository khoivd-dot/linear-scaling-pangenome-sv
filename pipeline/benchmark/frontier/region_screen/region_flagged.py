#!/usr/bin/env python3
"""The truth without the stretches that HMM-Flagger marks as doubtful in a person's assembly, for the repeat that
docs/frontier/FRONTIER_DUPLICATED_REGIONS_SCORING.md describes ("The order of the main run").

    region_flagged.py REGION.fa SEQ_DIR FLAGS_DIR TRUTH_PREFIX OUT_PREFIX
        SEQ_DIR/*.fa: people's own sequence of the window (region_people.py person). FLAGS_DIR/SAMPLE_HAP.bed: contig, start and
        end of the marked stretches in the assembly. The truth's VCFs are copied and the marked stretches cut out of its .bed files,
        for people who have a truth and both files. Prints counts, and names nobody.
"""
import glob
import os
import re
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..")]
from region_screen import merge  # noqa: E402


def on_window(R, seq, spans):
    """Where stretches of seq lie on R: [(start, end)], a base more on each side, so that one that R lacks still marks its place."""
    import mappy
    out = []
    for h in mappy.Aligner(seq=R, preset="asm5").map(seq):
        if not h.is_primary:
            continue
        mine = spans if h.strand > 0 else [(len(seq) - e, len(seq) - s) for s, e in spans]
        q, r = h.q_st if h.strand > 0 else len(seq) - h.q_en, h.r_st
        for n, op in h.cigar:
            dq, dr = n if op in (0, 1, 7, 8) else 0, n if op in (0, 2, 3, 7, 8) else 0
            for s, e in mine:
                if s < q + dq and q < e and dq:
                    a, b = (r + max(s, q) - q, r + min(e, q + dq) - q) if dr else (r, r)
                    out.append((max(0, a - 1), min(len(R), b + 1)))
                elif not dq and s < q < e:   # bases of R that a marked stretch lacks
                    out.append((r, r + dr))
            q, r = q + dq, r + dr
    return merge(sorted(out))


def without(beds, cuts):
    out = []
    for s, e in beds:
        for a, b in cuts:
            if a < e and s < b:
                if s < a:
                    out.append((s, a))
                s = max(s, b)
        if s < e:
            out.append((s, e))
    return out


def main(region_fa, seq_dir, flags_dir, truth, prefix):
    from gene_benchmark.arms import read_fasta
    name, R = next(iter(read_fasta(region_fa).items()))
    start, R = int(re.fullmatch(r"GRCh38#0#[^:]+:(\d+)-\d+", name)[1]), R.upper()
    people, marked, all_bases = {}, 0, 0
    for path in glob.glob(os.path.join(glob.escape(seq_dir), "*.fa")):
        (name, seq), = read_fasta(path).items()
        who, hap, contig, back, a, b = re.fullmatch(r"([^#]+)#([12])#(.+?)(_rc)?:(\d+)-(\d+)", name).groups()
        flags = os.path.join(flags_dir, f"{who}_{hap}.bed")
        if os.path.exists(flags) and os.path.exists(f"{truth}_{who}_{hap}.vcf"):
            people.setdefault(who, {})[hap] = (seq, contig, back, int(a), int(b), flags)
    people = {w: h for w, h in people.items() if len(h) == 2}
    for who, haps in people.items():
        for hap, (seq, contig, back, a, b, flags) in haps.items():
            with open(flags) as fh:
                rows = [f for f in (line.split() for line in fh) if len(f) > 2 and f[0].split("#")[-1] == contig and f[1].isdigit()]
            spans = [(max(a, int(f[1])) - a, min(b, int(f[2])) - a) for f in rows if int(f[1]) < b and a < int(f[2])]
            if back:
                spans = [(b - a - e, b - a - s) for s, e in spans]
            cuts = [(start + s, start + e) for s, e in on_window(R, seq, spans)] if spans else []
            with open(f"{truth}_{who}_{hap}.bed") as fh:
                rows = [line.split() for line in fh]
            kept = without([(int(f[1]), int(f[2])) for f in rows], cuts)
            with open(f"{prefix}_{who}_{hap}.bed", "w") as fh:
                fh.writelines(f"{rows[0][0]}\t{s}\t{e}\n" for s, e in kept)
            shutil.copy(f"{truth}_{who}_{hap}.vcf", f"{prefix}_{who}_{hap}.vcf")
            before = sum(int(f[2]) - int(f[1]) for f in rows)
            all_bases, marked = all_bases + before, marked + before - sum(e - s for s, e in kept)
    print(f"{len(people)} people with the files, {100 * marked / all_bases if all_bases else 0:.2f}% of their truth left out")


if __name__ == "__main__":
    if len(sys.argv) != 6:
        sys.exit(__doc__)
    main(*sys.argv[1:])
