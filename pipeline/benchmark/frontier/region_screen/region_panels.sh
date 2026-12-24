#!/bin/bash
# The four PanGenie panels of one duplicated region, from the same people (docs/frontier/FRONTIER_DUPLICATED_REGIONS_PANELS.md).
#   region_panels.sh IN.fa WORK RESULTS
# IN.fa: GRCh38#0#CHROM:START-END and one SAMPLE#HAP#CONTIG record per haplotype (region_people.py input).
# WORK/panels/NAME.vcf and NAME.alleles.tsv: standard, standard_keep, pathwalk, pathwalk_exact, mc. The first four come
#   from one PGGB graph, the last from Minigraph-Cactus. All go through heldout.py bubbles, so they differ only in the export.
# RESULTS gets totals: steps.tsv with seconds, processor seconds and the most memory in MB that every step added, taken from the
#   whole machine, so nothing else should run on it. WORK holds sequences and calls of single people and stays private.
# Needs docker, samtools, python with pysam, mappy and pyyaml ($PY), and $CACTUS, a folder with bin/ and lib/ of a Cactus
# release and a python environment with cactus-pangenome in venv/. A finished step is not repeated.
set -euo pipefail
IN=$(readlink -f "$1"); mkdir -p "$2/done" "$2/panels" "$3"; W=$(readlink -f "$2"); OUT=$(readlink -f "$3")
H=$(dirname "$(readlink -f "$0")"); F=$H/..; REPO=$(readlink -f "$H/../../../.."); PY=${PY:-python3}; THREADS=${THREADS:-$(nproc)}
MAX_STEP=${MAX_STEP:-3h}
export PY THREADS OMP_NUM_THREADS=1
IFS=$'\t' read -r CHROM START END < <(sed -n '1s/^>GRCh38#0#\([^:]*\):\([0-9]*\)-\([0-9]*\)$/\1\t\2\t\3/p' "$IN")
: "${END:?the first record of IN.fa is not GRCh38}"

busy() { awk '/^cpu / {print int(($2 + $3 + $4 + $7 + $8) / 100)}' /proc/stat; }
used() { awk '/^MemTotal/ {t = $2} /^MemAvailable/ {print int((t - $2) / 1024)}' /proc/meminfo; }
step() {   # step NAME COMMAND...: once only, with what it took
  local name=$1 t=$SECONDS c m0 watch; shift
  [ ! -e "$W/done/$name" ] || return 0
  c=$(busy); m0=$(used); echo 0 > "$W/peak"
  ( m=0; while :; do u=$(used); (( u <= m )) || { m=$u; echo $m > "$W/peak"; }; sleep 0.5; done ) & watch=$!
  "$@" > "$W/$name.log" 2>&1 || { kill $watch; tail -25 "$W/$name.log"; echo "FATAL: $name failed"; return 1; }
  kill $watch; wait $watch 2> /dev/null || true
  printf '%s\t%s\t%s\t%s\n' "$name" $((SECONDS - t)) $(($(busy) - c)) $(($(cat "$W/peak") > m0 ? $(cat "$W/peak") - m0 : 0)) | tee -a "$OUT/steps.tsv"
  touch "$W/done/$name"
}

pggb() {   # the settings of the 22q11.2, SMN and CYP2D6 graphs
  sed -e "s/minimum_identity: 90/minimum_identity: 98/" -e 's/segment_length: 5000/segment_length: 10000/' \
      -e "s/match_length: 29/match_length: 47/" "$REPO/config/pipeline.yaml" > "$W/pipeline_alt.yaml"
  grep -q "minimum_identity: 98" "$W/pipeline_alt.yaml"; grep -q "segment_length: 10000" "$W/pipeline_alt.yaml"
  grep -q "match_length: 47" "$W/pipeline_alt.yaml"
  PIPELINE_CONFIG=$W/pipeline_alt.yaml timeout "$MAX_STEP" "$PY" "$REPO/scripts/run_pggb.py" "$IN" "$W/pggb" "$THREADS"
}
export_arm() { timeout "$MAX_STEP" "$PY" "$F/gene_benchmark/arms.py" export --source "$IN" --graph "$W/pggb/final.gfa" --arms "$1" --out-dir "$W/$1"; }
long_sites() { timeout "$MAX_STEP" "$PY" "$H/region_panels.py" longsites "$W/pggb/final.gfa" "$W/long_sites.vcf" "$CHROM" "$START"; }
cactus() {
  rm -rf "$W/js" "$W/mc"; "$PY" "$H/region_panels.py" seqfile "$IN" "$W/mc_in"
  ( . "$CACTUS/venv/bin/activate"
    PATH=$CACTUS/bin:$PATH PYTHONPATH=$CACTUS/lib LD_LIBRARY_PATH=$CACTUS/lib TOIL_HOME=$W timeout "$MAX_STEP" cactus-pangenome "$W/js" "$W/mc_in/seqfile" \
      --outDir "$W/mc" --outName mc --reference GRCh38 --vcf --gfa --binariesMode local --workDir "$W" \
      --maxCores "$THREADS" --mgCores "$THREADS" --mapCores "$THREADS" --consCores "$THREADS" --indexCores "$THREADS" )
}
sites() { "$PY" "$H/region_panels.py" sites "$IN" "$W/mc/mc.vcf.gz" "$W/mc/mc.gfa.gz" "$W/cactus.vcf" > "$OUT/mc_sites.json"; }
reference() {   # a chromosome of N with the region in its place, so that positions are GRCh38's
  "$PY" - "$IN" "$CHROM" "$START" "$W/ref.fa" <<'P'
import sys
seq = open(sys.argv[1]).read().split(">")[1].split("\n", 1)[1].replace("\n", "")
open(sys.argv[4], "w").write(f">{sys.argv[2]}\n{'N' * int(sys.argv[3])}{seq}{'N' * 1000}\n")
P
  samtools faidx "$W/ref.fa"
}
panel() { "$PY" "$F/heldout.py" bubbles "$2" "$W/ref.fa" "$W/panels/$1.vcf" "$W/panels/$1.alleles.tsv" --json "$OUT/panel_$1.json" --audit "$OUT/audit_$1.json"; }
check() {   # does each export still spell the assemblies it came from?
  local r=("$PY" "$F/gene_benchmark/arms.py" reconstruct --source "$IN" --both-strands)
  "${r[@]}" --export "A=$W/A/A.vcf" --export "B=$W/B/B.vcf" --export "D=$W/D/D.vcf" --export "C=$W/cactus.vcf" \
    --covered "B=$W/B/B.covered.tsv" --covered "D=$W/D/D.covered.tsv" --out "$OUT/reconstruct.json" & local p=$!
  "${r[@]}" --export "A=$W/long_sites.vcf" --out "$OUT/reconstruct_keep.json"; wait $p
}

step graph_pggb pggb
step graph_mc cactus
step export_standard export_arm A
step export_standard_keep long_sites
step export_pathwalk export_arm B
step export_pathwalk_exact export_arm D
step export_mc sites
step reference reference
step panel_standard panel standard "$W/A/A.vcf"
step panel_standard_keep panel standard_keep "$W/long_sites.vcf"
step panel_pathwalk panel pathwalk "$W/B/B.vcf"
step panel_pathwalk_exact panel pathwalk_exact "$W/D/D.vcf"
step panel_mc panel mc "$W/cactus.vcf"
step check check
"$PY" "$H/region_panels.py" summary "$OUT" "$OUT/summary.json"
echo done
