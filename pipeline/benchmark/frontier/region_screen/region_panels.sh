#!/bin/bash
# The four PanGenie panels of one duplicated region, from the same people (docs/frontier/FRONTIER_DUPLICATED_REGIONS_PANELS.md).
#   region_panels.sh IN.fa WORK RESULTS
# IN.fa: GRCh38#0#CHROM:START-END and one SAMPLE#HAP#CONTIG record per haplotype (region_people.py input).
# WORK/panels/NAME.vcf and NAME.alleles.tsv: standard, standard_keep, pathwalk, pathwalk_exact, mc. The first four come
#   from one PGGB graph, the last from Minigraph-Cactus. All go through heldout.py bubbles, so they differ only in the export.
# RESULTS gets totals, and the time and memory of every step (steps.sh). WORK holds sequences and calls of single people and
#   stays private.
# Needs docker, samtools, python with pysam, mappy and pyyaml ($PY), and $CACTUS, a folder with bin/ and lib/ of a Cactus
# release and a python environment with cactus-pangenome in venv/. A finished step is not repeated.
set -euo pipefail
IN=$(readlink -f "$1"); mkdir -p "$2/done" "$2/panels" "$3"; W=$(readlink -f "$2"); OUT=$(readlink -f "$3")
H=$(dirname "$(readlink -f "$0")"); F=$H/..; REPO=$(readlink -f "$H/../../../.."); PY=${PY:-python3}; THREADS=${THREADS:-$(nproc)}
MAX_STEP=${MAX_STEP:-3h}
export PY THREADS OMP_NUM_THREADS=1
IFS=$'\t' read -r CHROM START END < <(sed -n '1s/^>GRCh38#0#\([^:]*\):\([0-9]*\)-\([0-9]*\)$/\1\t\2\t\3/p' "$IN")
: "${END:?the first record of IN.fa is not GRCh38}"

. "$H/steps.sh"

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
reference() { "$PY" "$H/region_panels.py" reference "$IN" "$W/ref.fa" && samtools faidx "$W/ref.fa"; }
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
