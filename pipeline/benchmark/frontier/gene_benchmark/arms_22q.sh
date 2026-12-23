#!/bin/bash
# First real run of the matched arms (B07 job 7) on the 22q11.2 development graph: rebuild the graph's input and the
# graph, export arms A, B, C and D from them, then audit and reconstruct each export.
#   arms_22q.sh PANELS CHR22.fa SEGDUPS.bed WORK RESULTS
# PANELS: the unzipped ho-panels artifact of run 46495187304. Needs docker, python with pysam, mappy and pyyaml ($PY).
# RESULTS gets totals only. WORK/keep gets the graph and exports, which hold individual calls and stay private.
set -euo pipefail
PANELS=$1; REF=$2; SD=$3; W=$4; OUT=$5
G=$(dirname "$(readlink -f "$0")"); REPO=$G/../../../..; PY=${PY:-python3}; THREADS=${THREADS:-$(nproc)}
HAPS=${HAPS:-$G/../../tier4/haps_heldout.tsv}
mkdir -p "$W/in" "$W/keep" "$OUT"
stage() { echo "$1 $SECONDS" | tee -a "$OUT/stages.txt"; }
S=$W/in/r22.fa

stage input
[ -s "$S" ] || { "$PY" "$G/arms_22q.py" fasta "$PANELS/pathwalk.log" "$HAPS" "$REF" "$S.tmp" ${REGION:-}; mv "$S.tmp" "$S"; }

stage saved_exports   # the calls of the original graph, against the sequences it was built from
"$PY" "$G/arms.py" reconstruct --source "$S" --export A="$PANELS/deconstruct.vcf" --export B="$PANELS/pathwalk.vcf" \
  --out "$OUT/reconstruct_saved.json" &
SAVED=$!

stage graph   # the settings of the original build; see ho-build in experiment.yml
sed -e "s/minimum_identity: 90/minimum_identity: 98/" -e 's/segment_length: 5000/segment_length: 10000/' \
    -e "s/match_length: 29/match_length: 47/" "$REPO/config/pipeline.yaml" > "$W/pipeline_alt.yaml"
grep -q "minimum_identity: 98" "$W/pipeline_alt.yaml"; grep -q "segment_length: 10000" "$W/pipeline_alt.yaml"
grep -q "match_length: 47" "$W/pipeline_alt.yaml"
[ -s "$W/build/final.gfa" ] || PIPELINE_CONFIG=$W/pipeline_alt.yaml "$PY" "$REPO/scripts/run_pggb.py" "$S" "$W/build" "$THREADS"
cp "$W/build/run_metadata.json" "$OUT/pggb.json"
wait $SAVED
"$PY" "$G/arms_22q.py" paths "$S" "$W/build/final.gfa" "$OUT/paths.json"

stage export
"$PY" "$G/arms.py" export --source "$S" --graph "$W/build/final.gfa" --arms A,B,C,D --out-dir "$W/keep"
cp "$W/keep/exports.json" "$OUT/"

stage check
declare -A NAME=([A]=deconstruct [B]=pathwalk)
EXPORTS=(); COVERED=(); PIDS=()
for a in A B C D; do
  read -r vcf cov < <("$PY" -c "
import json; x = json.load(open('$W/keep/exports.json'))['arms']['$a']; print(x['vcf'], x['covered'] or '-')")
  EXPORTS+=(--export "$a=$W/keep/$vcf"); [ "$cov" = - ] || COVERED+=(--covered "$a=$W/keep/$cov")
  "$PY" "$G/../heldout.py" bubbles "$W/keep/$vcf" "$REF" "$W/$a.bubbles.vcf" "$W/$a.alleles.tsv" --max-missing 1 \
    --audit "$OUT/audit_$a.json" --segdups "$SD" & PIDS+=($!)
  [ -z "${NAME[$a]:-}" ] || { "$PY" "$G/arms_22q.py" compare "$S" "$PANELS/${NAME[$a]}.vcf" "$W/keep/$vcf" "$OUT/compare_$a.json" & PIDS+=($!); }
done
"$PY" "$G/arms.py" reconstruct --source "$S" "${EXPORTS[@]}" "${COVERED[@]}" --rows "$W/keep/reconstruct_rows.tsv" --out "$OUT/reconstruct_new.json" & PIDS+=($!)
for p in "${PIDS[@]}"; do wait "$p"; done
gzip -c "$W/build/final.gfa" > "$W/keep/final.gfa.gz"; gzip -c "$S" > "$W/keep/r22.fa.gz"
stage done
