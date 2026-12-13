#!/bin/bash
# Frontier E3 (docs/frontier/FRONTIER_E3.md): the shared wfmash alignment PAF of one monolithic input and its filtered arms.
#   e3_paf.sh IN.fa P OUTDIR [ARMS]       P = 95 or 98; ARMS default "F R" (F25k F400k add the D-sensitivity arms)
# Writes OUTDIR/M.paf (pggb 4225c6c's own two wfmash passes at -p P -s 10000: -l 50000 -n 1 -k 19 -H 0.001 -Y '#'
# --hg-filter-ani-diff 30; one all-vs-all mapping since there are fewer than 50 sequences), OUTDIR/proj/ (each
# haplotype against the GRCh38 record, minimap2 asm5), OUTDIR/<arm>.paf with <arm>.json stats, offdiag.json, and
# wfmash.json (wfmash version, time and memory). Needs docker with the pinned image, minimap2 on PATH, $PY with pysam.
set -euo pipefail
IN=$(readlink -f "$1"); P=$2; OUT=$3; ARMS=${4:-F R}
T=$(dirname "$(readlink -f "$0")"); PY=${PY:-python3}
IMG=ghcr.io/pangenome/pggb@sha256:44f3563c5c3e2032c293fe309eed178b754021b07963ca4857e4ae5efda86474
mkdir -p "$OUT/proj" && OUT=$(readlink -f "$OUT")
cp "$IN" "$OUT/in.fa"
docker run --rm -v "$OUT":/w -w /w "$IMG" bash -lc "
  set -e; samtools faidx in.fa; mkdir -p tmp; wfmash --version > wfmash.version 2>&1 || true
  C='-s 10000 -l 50000 -p $P -n 1 -k 19 -H 0.001 -t 4 --tmp-base tmp'
  /usr/bin/time -v -o map.time wfmash \$C -Y '#' in.fa --hg-filter-ani-diff 30 --approx-map > map.paf
  /usr/bin/time -v -o aln.time wfmash \$C -Y '#' in.fa --lower-triangular --hg-filter-ani-diff 30 -i map.paf --invert-filtering > M.paf
  rm -rf tmp"
$PY - "$OUT" <<'PY'
import json, re, sys
out = sys.argv[1]
def tv(p):
    v = dict(l.strip().rsplit(": ", 1) for l in open(p) if ": " in l)
    return {"wall": v.get("Elapsed (wall clock) time (h:mm:ss or m:ss)"), "peak_rss_mb": int(v.get("Maximum resident set size (kbytes)", 0)) // 1024}
json.dump({"version": open(f"{out}/wfmash.version").read().strip(), "map": tv(f"{out}/map.time"), "align": tv(f"{out}/aln.time"),
           "mapping_records": sum(1 for _ in open(f"{out}/map.paf")), "alignment_records": sum(1 for _ in open(f"{out}/M.paf"))},
          open(f"{out}/wfmash.json", "w"), indent=1)
import pysam
f = pysam.FastaFile(f"{out}/in.fa")
ref = [n for n in f.references if n.startswith("GRCh38#")][0]
open(f"{out}/proj/ref.fa", "w").write(f">{ref}\n{f.fetch(ref)}\n")
for n in f.references:
    if n != ref:
        open(f"{out}/proj/hap_" + re.sub(r"[#:]", "_", n) + ".fa", "w").write(f">{n}\n{f.fetch(n)}\n")
PY
cd "$OUT/proj"
for h in hap_*.fa; do b=${h#hap_}; minimap2 -x asm5 -c --eqx -t 4 ref.fa "$h" > "${b%.fa}.paf" 2>/dev/null; rm "$h"; done
rm ref.fa; cd "$OUT"
$PY "$T/e3_offdiag.py" M.paf proj offdiag.json > /dev/null
for a in $ARMS; do
  case $a in
    F) $PY "$T/e3_paf_filter.py" positional M.paf proj F.paf F.json --d 100000 > /dev/null;;
    F25k) $PY "$T/e3_paf_filter.py" positional M.paf proj F25k.paf F25k.json --d 25000 > /dev/null;;
    F400k) $PY "$T/e3_paf_filter.py" positional M.paf proj F400k.paf F400k.json --d 400000 > /dev/null;;
    R) $PY "$T/e3_paf_filter.py" reciprocal M.paf R.paf R.json > /dev/null;;
    *) echo "unknown arm $a" >&2; exit 1;;
  esac
done
rm -f map.paf
wc -l ./*.paf
