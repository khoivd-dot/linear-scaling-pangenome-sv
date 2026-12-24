#!/bin/bash
# Development pilot for SMN and CYP2D6 (B07): two graph builds per locus, arms A to D, one shared readout.
#   locus_pilot.sh main PEOPLE.tsv HAPS.tsv GENOME.fa SEGDUPS.bed WORK RESULTS    everything up to the readouts of the thresholds people
#   locus_pilot.sh input (same arguments)    only the graphs' input, to see whether every haplotype has a clear place
#   locus_pilot.sh panels (same arguments)   no reads: counts of the finished exports' panels and every answer they could give,
#                                  and one finished readout made again with this code, which must give the same rows
#   locus_pilot.sh test PEOPLE.tsv HAPS.tsv GENOME.fa SEGDUPS.bed WORK RESULTS    test people on both builds, with the rules
#                                  named in RULES_SMN and RULES_CYP2D6, such as "k51m3 k31m2" (names of WORK/rules/*.json)
# The tables are described in locus_pilot.py. Needs docker, samtools, minimap2 and python with pysam, mappy and pyyaml ($PY).
# RESULTS gets totals only. WORK holds sequences, calls and reads of single people and stays private.
# A finished step leaves WORK/done/STEP and is not repeated. A graph build that passes one of the limits below is killed
# and the run stops with RESULTS/stopped.json, exit code 3. ON_STAGE, if set, runs after every step.
# EXPECT_CUTS may name a table of an earlier run's cuts; the run stops when a haplotype is cut elsewhere now.
set -euo pipefail
MODE=$1; PEOPLE=$(readlink -f "$2"); HAPS=$(readlink -f "$3"); REF=$(readlink -f "$4"); SD=$(readlink -f "$5"); W=$6; OUT=$7
G=$(dirname "$(readlink -f "$0")"); REPO=$(readlink -f "$G/../../../.."); PY=${PY:-python3}; THREADS=${THREADS:-$(nproc)}
MAX_GRAPH_MIN=${MAX_GRAPH_MIN:-180}   # minutes one graph build may take
MAX_TOTAL_MIN=${MAX_TOTAL_MIN:-600}   # minutes the whole run may take
MIN_FREE_MEM_GB=${MIN_FREE_MEM_GB:-4}; MIN_FREE_DISK_GB=${MIN_FREE_DISK_GB:-10}
JOBS=${JOBS:-$THREADS}   # readouts at once
mkdir -p "$W/done" "$OUT"; W=$(readlink -f "$W"); OUT=$(readlink -f "$OUT")
export PY G REPO W

stop() {   # stop REASON LOCUS BUILD
  "$PY" - "$OUT/stopped.json" "$@" "$SECONDS" "$(free -g | awk '/^Mem/ {print $7}')" "$(df -BG --output=avail "$W" | tail -1 | tr -dc 0-9)" <<'P'
import json, sys
json.dump(dict(zip(("reason", "locus", "build", "seconds_since_start", "free_memory_gb", "free_disk_gb"), sys.argv[2:])), open(sys.argv[1], "w"), indent=1)
P
  echo "STOPPED: $*"; exit 3
}

step() {   # step NAME COMMAND...: once only, with its time
  local name=$1 t=$SECONDS; shift
  [ ! -e "$W/done/$name" ] || return 0
  (( SECONDS < MAX_TOTAL_MIN * 60 )) || stop total_time "$name" -
  "$@"
  printf '%s\t%s\n' "$name" $((SECONDS - t)) | tee -a "$OUT/steps.tsv"
  touch "$W/done/$name"
  ${ON_STAGE:-true}
}

wait_all() { local p code=0; for p in "$@"; do wait "$p" || code=$?; done; return $code; }

graph() {   # graph LOCUS BUILD: the settings of the 22q11.2 graph (arms_22q.sh), watched while it runs
  local l=$1 b=$2 d=$W/$1/build$2 t=$SECONDS why="" mem disk low_mem=999999 low_disk=999999 pid code=0
  if [ "$b" = 2 ]; then   # do not start what the first build says cannot finish in time
    (( SECONDS + $(cat "$W/$l/build1.seconds") * 6 / 5 < MAX_TOTAL_MIN * 60 )) || stop second_build_would_pass_total_time "$l" "$b"
  fi
  rm -rf "$d"; mkdir -p "$d"
  sed -e "s/minimum_identity: 90/minimum_identity: 98/" -e 's/segment_length: 5000/segment_length: 10000/' \
      -e "s/match_length: 29/match_length: 47/" "$REPO/config/pipeline.yaml" > "$W/pipeline_alt.yaml"
  grep -q "minimum_identity: 98" "$W/pipeline_alt.yaml"; grep -q "segment_length: 10000" "$W/pipeline_alt.yaml"
  grep -q "match_length: 47" "$W/pipeline_alt.yaml"
  PIPELINE_CONFIG=$W/pipeline_alt.yaml "$PY" "$REPO/scripts/run_pggb.py" "$W/$l/in.fa" "$d" "$THREADS" > "$d.log" 2>&1 & pid=$!
  while kill -0 $pid 2>/dev/null; do
    mem=$(free -m | awk '/^Mem/ {print $7}'); disk=$(df -BM --output=avail "$W" | tail -1 | tr -dc 0-9)
    (( mem >= low_mem )) || low_mem=$mem; (( disk >= low_disk )) || low_disk=$disk
    if (( SECONDS - t > MAX_GRAPH_MIN * 60 )); then why=graph_time
    elif (( mem < MIN_FREE_MEM_GB * 1024 )); then why=memory
    elif (( disk < MIN_FREE_DISK_GB * 1024 )); then why=disk; fi
    if [ -n "$why" ]; then
      while kill -0 $pid 2>/dev/null; do   # again and again: the container may only just be starting
        docker ps -q --filter "volume=$d" | xargs -r docker kill > /dev/null 2>&1 || true; sleep 1
      done
      wait $pid || true
      tail -5 "$d.log"; stop $why "$l" "$b"
    fi
    sleep "${WATCH_SECONDS:-15}"
  done
  wait $pid || code=$?
  (( code == 0 )) || { tail -30 "$d.log"; stop graph_failed "$l" "$b"; }
  echo $((SECONDS - t)) > "$d.seconds"
  "$PY" - "$d/run_metadata.json" "$OUT/graph_$l$b.json" $low_mem $low_disk <<'P'
import json, sys
m = json.load(open(sys.argv[1]))
json.dump({**{k: m.get(k) for k in ("image_tag", "container", "num_paths", "threads", "wall_seconds", "cpu_seconds", "peak_rss_mb", "gfa_size_bytes", "pggb_params")},
           "lowest_free_memory_mb": int(sys.argv[3]), "lowest_free_disk_mb": int(sys.argv[4])}, open(sys.argv[2], "w"), indent=1)
P
}

arms() {   # arms LOCUS BUILD: the four exports, the donor check, and each export against the assemblies it came from
  local l=$1 b=$2 d=$W/$1/arms$2 a vcf cov ex=() co=()
  "$PY" "$G/arms.py" export --source "$W/$l/in.fa" --graph "$W/$l/build$b/final.gfa" --arms A,B,C,D --out-dir "$d"
  for a in A B C D; do
    read -r vcf cov < <("$PY" -c "import json; x = json.load(open('$d/exports.json'))['arms']['$a']; print(x['vcf'], x['covered'] or '-')")
    ex+=(--export "$a=$d/$vcf"); [ "$cov" = - ] || co+=(--covered "$a=$d/$cov")
  done
  "$PY" "$G/arms.py" donors --source "$W/$l/in.fa" --graph "$W/$l/build$b/final.gfa" --roster "$PEOPLE" "${ex[@]}" --out "$OUT/donors_$l$b.json"
  "$PY" "$G/arms.py" reconstruct --source "$W/$l/in.fa" "${ex[@]}" "${co[@]}" --both-strands --rows "$d/rows.tsv" --out "$OUT/reconstruct_$l$b.json"
}

both_builds() {   # what a second build changes in the exports; the rerun noise itself comes from the test people's readouts
  local l=$1 a n
  "$PY" "$G/locus_pilot.py" same "$W/$l/build1/final.gfa" "$W/$l/build2/final.gfa" "$OUT/same_$l.json"
  for a in A B D; do
    n=$("$PY" -c "import json; print(json.load(open('$W/$l/arms1/exports.json'))['arms']['$a']['vcf'])")
    "$PY" "$G/arms_22q.py" compare "$W/$l/in.fa" "$W/$l/arms1/$n" "$W/$l/arms2/$n" "$OUT/builds_$l$a.json"
  done
}

people() { "$PY" -c "
import csv, sys
for r in csv.DictReader(open(sys.argv[1]), delimiter='\t'):
    if r['role'] == sys.argv[2]: print(r['sample'], r['reads'])" "$PEOPLE" "$1"; }

take_reads() {   # take_reads LOCUS SAMPLE READS: primary reads that passed QC and are no duplicates
  local out=$W/$1/reads/$2.fq.gz t
  [ ! -s "$out" ] || return 0
  mapfile -t regions < "$W/$1/regions.txt"
  for t in 1 2 3; do   # alts the file does not know are dropped from the list
    mapfile -t use < <(printf '%s\n' "${regions[@]}" | "$PY" -c "
import subprocess, sys
h = subprocess.run(['samtools', 'view', '-H', sys.argv[1]], capture_output=True, text=True, check=True).stdout
n = {f[3:] for x in h.splitlines() if x.startswith('@SQ') for f in x.split('\t') if f.startswith('SN:')}
print(*[r for r in map(str.strip, sys.stdin) if r.split(':')[0] in n], sep='\n')" "$3")
    if [ ${#use[@]} -gt 0 ] && samtools view -T "$REF" -u -F 0xF00 "$3" "${use[@]}" | samtools fastq - 2> /dev/null | gzip -1 > "$out.tmp"; then
      mv "$out.tmp" "$out"; return 0; fi
    sleep $((t * 20))
  done
  return 1
}
reads() {   # reads LOCUS ROLE
  local s url pids=(); mkdir -p "$W/$1/reads"
  while read -r s url; do take_reads "$1" "$s" "$url" & pids+=($!); done < <(people "$2")
  wait_all "${pids[@]}"
}

readout() {   # readout LOCUS BUILD RULE.json ROLE SAMPLE [--wanted FILE]
  local l=$1 b=$2 rule=$3 s=$5 k x=() d
  d=$W/$1/readout/$4/build$2/$(basename "$3" .json)/$5; shift 5
  k=$("$PY" -c "import json; print(json.load(open('$rule'))['k'])")
  [ $# -gt 0 ] || x=(--background-kmers "$W/$l/found/found.k$k.txt" --reads "$W/$l/reads/$s.fq.gz")
  [ ! -s "$W/$l/convertible.fa" ] || x+=(--convertible "$W/$l/convertible.fa")
  [ ! -e "$W/$l/no_veto" ] || x+=(--no-veto)
  "$PY" "$G/arms.py" readout --source "$W/$l/in.fa" --exports "$W/$l/arms$b/exports.json" --genes "$W/$l/genes.tsv" --rule "$rule" \
    --specimen "$s" --run-id "pilot-build$b" --replicate $((b - 1)) --controls "$W/$l/controls.fa" --out-dir "$d" "${x[@]}" "$@"
}
outcomes() {   # every answer the reads could give, for every arm, build and rule, before any read is opened
  local l=$1 b r p x=() pids=() bad=0 d=$W/outcomes; mkdir -p "$d"
  [ ! -s "$W/$l/convertible.fa" ] || x=(--convertible "$W/$l/convertible.fa")
  for b in 1 2; do for r in "$W"/rules/*.json; do
    "$PY" "$G/arms.py" outcomes --source "$W/$l/in.fa" --exports "$W/$l/arms$b/exports.json" --genes "$W/$l/genes.tsv" --rule "$r" \
      --controls "$W/$l/controls.fa" "${x[@]}" --out "$d/$l$b.$(basename "$r")" & pids+=($!)
    (( ${#pids[@]} % JOBS )) || { for p in "${pids[@]}"; do wait "$p" || bad=$((bad + 1)); done; pids=(); }
  done; done
  for p in "${pids[@]}"; do wait "$p" || bad=$((bad + 1)); done   # all of them first, so that one run shows every problem
  (( bad == 0 )) || { echo "FATAL: $bad of the panels could stop a readout; see the problems in WORK/outcomes"; return 1; }
  "$PY" "$G/locus_pilot.py" panels "$l" "$d" "$OUT/panels_$l.json"
  rm -f "$W/$l/no_veto"; grep -q '"unnamed_copies_keep_their_veto": true' "$OUT/panels_$l.json" || touch "$W/$l/no_veto"
}
same_rows() {   # one person and rule of the finished thresholds readouts of LOCUS, read again and compared
  local l=$1 r s url f; read -r s url < <(people thresholds)
  r=$(ls "$W"/rules/*.json | sed -n 1p)
  readout "$l" 1 "$r" again "$s"
  for f in "$W/$l/readout/again/build1/$(basename "$r" .json)/$s"/*.predictions.jsonl; do
    cmp "$f" "${f/\/readout\/again\//\/readout\/thresholds\/}" > /dev/null || { echo "FATAL: $l: this code gives other rows in $(basename "$f")"; return 1; }
  done
}
kmers() {   # what the readouts of either build look for, then where else in the genome it occurs (job 8)
  local l=$1 b r k pids=(); mkdir -p "$W/$l/wanted"
  for b in 1 2; do for r in "$W"/rules/*m2.json; do   # the list depends on k alone
    k=$(basename "$r" m2.json)
    readout "$l" "$b" "$r" wanted none --wanted "$W/$l/wanted/b$b.$k.txt" & pids+=($!)
    (( ${#pids[@]} % JOBS )) || { wait_all "${pids[@]}"; pids=(); }
  done; done
  wait_all "${pids[@]}"
  "$PY" "$G/locus_pilot.py" count "$REF" "$W/$l/found" "$W/$l"/wanted/*.txt --keep "$W/$l/keep.bed"
  cp "$W/$l/found/count.json" "$OUT/kmers_$l.json"
}
run_readouts() {   # run_readouts LOCUS ROLE "BUILDS" RULE.json...
  local l=$1 role=$2 builds=$3 b r s url pids=(); shift 3
  for r in "$@"; do for b in $builds; do while read -r s url; do
    readout "$l" "$b" "$r" "$role" "$s" & pids+=($!)
    (( ${#pids[@]} % JOBS )) || { wait_all "${pids[@]}"; pids=(); }
  done < <(people "$role"); done; done
  wait_all "${pids[@]}"
  "$PY" "$G/locus_pilot.py" totals "$W/$l/readout/$role" "$OUT/readout_${role}_$l.json"
}

input() { mkdir -p "$W/$1"; "$PY" "$G/locus_pilot.py" setup "$1" "$REF" "$SD" "$W/$1"
          "$PY" "$G/locus_pilot.py" fasta "$1" "$HAPS" "$REF" "$W/$1/contigs" "$W/$1/in.fa" ${EXPECT_CUTS:+--expect "$EXPECT_CUTS"}; }

"$PY" "$G/locus_pilot.py" check "$PEOPLE" "$HAPS"
LOCI=${LOCI:-CYP2D6 SMN}   # the small one first: a fault shows after minutes, not hours
if [ "$MODE" = main ] || [ "$MODE" = input ]; then
  "$PY" "$G/locus_pilot.py" rules "$W/rules"
  for l in $LOCI; do step input_$l input $l; done
  [ "$MODE" = main ] || { echo done; exit 0; }
  for b in 1 2; do for l in $LOCI; do
    step graph_$l$b graph $l $b
    step arms_$l$b arms $l $b
  done; done
  for l in $LOCI; do step builds_$l both_builds $l; done
  for l in $LOCI; do step outcomes_$l outcomes $l; done
  for l in $LOCI; do step markers_$l kmers $l; done   # was kmers_*; the lists changed when equal records became one change
  for l in $LOCI; do step reads_thresholds_$l reads $l thresholds; done
  for l in $LOCI; do step readout_thresholds_$l run_readouts $l thresholds 1 "$W"/rules/*.json; done
elif [ "$MODE" = panels ]; then
  CODE=$(cat "$G"/{copy_evidence,arms,variant_count}.py | sha256sum | cut -c1-8)   # done again for every version
  for l in $LOCI; do step "panels_${l}_$CODE" outcomes $l; done
  for l in CYP2D6 SMN; do [ ! -e "$W/done/readout_thresholds_$l" ] || step "same_rows_${l}_$CODE" same_rows $l; done
elif [ "$MODE" = test ]; then
  : "${RULES_SMN:?}" "${RULES_CYP2D6:?}"
  for l in $LOCI; do v=RULES_$l; for r in ${!v}; do
    [ -s "$W/rules/$r.json" ] || { echo "FATAL: $r is not one of the candidate rules"; exit 1; }
  done; done
  for l in $LOCI; do step reads_test_$l reads $l test; done
  for l in $LOCI; do
    v=RULES_$l; files=(); for r in ${!v}; do files+=("$W/rules/$r.json"); done
    step readout_test_$l run_readouts $l test "1 2" "${files[@]}"
  done
else echo "FATAL: unknown mode"; exit 1; fi
echo done
