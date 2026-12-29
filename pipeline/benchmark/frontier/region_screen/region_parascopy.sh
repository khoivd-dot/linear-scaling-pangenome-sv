#!/bin/bash
# Parascopy 1.19.2 in the regions of the duplicated-regions study: a fit on people outside the test, then each test person alone with that fit.
#   region_parascopy.sh prepare WORK RESULTS           once: what to analyse (region_parascopy.py places) and which slices of the reads that takes
#   region_parascopy.sh reads SAMPLE URL WORK RESULTS  one person's slices and background depth, WORK/reads/SAMPLE
#   region_parascopy.sh fit REGION WORK RESULTS        the fit of one region on everybody in WORK/fit_people.txt, one processor, WORK/fit/REGION
#   region_parascopy.sh person SAMPLE WORK RESULTS     copy numbers and calls of one person with the fits in WORK/fit, WORK/calls/SAMPLE
# WORK has to hold genome.fa (the reference of the CRAMs, indexed), table.bed.gz (the authors' homology table 1.7, indexed), windows.bed (their
#   background windows), genes.gtf.gz, region_screen.json, windows.json (region_people.py's totals) and regions.txt (one region per line).
# All of WORK is private. RESULTS/steps.tsv names people too: name, seconds, processor seconds, memory of the largest process in MB, exit code.
# Needs samtools, bedtools, tabix and the packages of parascopy.lock on the path, python with those libraries ($PY), Parascopy's source ($SOURCE/src)
#   and GNU time. A finished step is not repeated.
# Settings are Parascopy's defaults, except for one that was fixed before any test person was read: MIN_SAMPLES=30, not 50. A stretch or a marker
#   needs that many people with the usual number of copies. The fit has 60 people, so with 50 a stretch would be skipped as soon as eleven of them
#   have another number. 30 is where Parascopy itself warns that results may be unstable.
set -euo pipefail
CMD=$1; shift; ONE=(); case $CMD in reads) ONE=("$1" "$2"); shift 2;; fit | person) ONE=("$1"); shift;; esac
mkdir -p "$1/done" "$1/log" "$2"; W=$(readlink -f "$1"); OUT=$(readlink -f "$2")
H=$(dirname "$(readlink -f "$0")"); PY=${PY:-python3}; THREADS=${THREADS:-$(nproc)}; MIN_SAMPLES=${MIN_SAMPLES:-30}; : "${SOURCE:?}"
BASE=(-t "$W/table.bed.gz" -f "$W/genome.fa")

# quick_logsumexp.py stands in for one function of scipy: the same results in less time. The fixed hash seed keeps the order of marks in a filter field
para() { PYTHONHASHSEED=0 PYTHONPATH=$SOURCE/src "$PY" -c 'import sys; sys.path.append(sys.argv.pop(1)); import quick_logsumexp; quick_logsumexp.install()
from parascopy.entry_point import main; sys.argv[0] = "parascopy"; sys.exit(main())' "$H" "$@"; }
step() {   # NAME COMMAND...: once. Several may run at the same time, so steps.sh, which looks at the whole machine, does not fit
  local n=$1 rc=0; shift; [ ! -e "$W/done/$n" ] || return 0
  export -f para sliced; export PY SOURCE H W THREADS
  /usr/bin/time -q -o "$W/log/$n.time" -f '%e %U %S %M' bash -c 'set -euo pipefail; "$@"' - "$@" > "$W/log/$n.log" 2>&1 || rc=$?
  tail -1 "$W/log/$n.time" | awk -v n="$n" -v rc=$rc '{printf "%s\t%d\t%d\t%d\t%d\n", n, $1 + .5, $2 + $3 + .5, $4 / 1024, rc}' >> "$OUT/steps.tsv"
  [ $rc = 0 ] || { tail -25 "$W/log/$n.log"; echo "FATAL: $n failed"; return 1; }
  touch "$W/done/$n"
}
sliced() {   # URL FOLDER: the slices in eight parts at a time, as one CRAM
  local s try pids=(); rm -rf "$2"; mkdir -p "$2/parts"; curl -sSf --retry 6 --retry-all-errors -o "$2/i.crai" "$1.crai"
  split -n l/8 -d "$W/slices.bed" "$2/parts/s"
  for s in "$2"/parts/s0?; do
    [ -s "$s" ] || continue
    for try in 1 2 3 4; do
      samtools view -C -T "$W/genome.fa" -M -L "$s" -X -o "$s.cram" "$1" "$2/i.crai" && samtools quickcheck "$s.cram" && break
      [ $try -lt 4 ] || exit 1; sleep $((try * 15))
    done & pids+=($!)
  done
  for s in "${pids[@]}"; do wait "$s" || return 1; done
  samtools merge -f --reference "$W/genome.fa" -O cram -o "$2/reads.cram" "$2"/parts/s0?.cram; samtools index "$2/reads.cram"
  rm -r "$2/parts" "$2/i.crai"
}
success() { [ -n "$(find "$1" -name "$2" -size +0)" ]; }

case $CMD in
  prepare)
    [ ! -e "$W/done/prepare" ] || exit 0
    mapfile -t all < "$W/regions.txt"
    "$PY" "$H/region_parascopy.py" places "$W/windows.json" "$W/genes.gtf.gz" "$W/region_screen.json" "$W/places.json" "${all[@]}" | sort -k1,1 -k2,2n > "$W/regions.bed"
    tabix -R "$W/regions.bed" "$W/table.bed.gz" | awk '$5 ~ /^chr/' > "$W/rows.txt"
    cut -f5-7 "$W/rows.txt" | sort -k1,1 -k2,2n | bedtools merge -i - > "$W/like.bed"
    cut -f1-3 "$W/windows.bed" "$W/regions.bed" "$W/like.bed" | awk '{s = $2 - 2000; print $1 "\t" (s < 0 ? 0 : s) "\t" $3 + 2000}' |
      sort -k1,1 -k2,2n | bedtools merge -d 1000 -i - > "$W/slices.bed"
    # most work first: bases of a region with two to five places, because Parascopy skips a stretch with more than ten copies
    cut -f1-3 "$W/rows.txt" | sort -k1,1 -k2,2n | bedtools coverage -d -sorted -a "$W/regions.bed" -b - |
      awk '{n[$4] += $6 > 0 && $6 < 5} END {for (r in n) print n[r] "\t" r}' | sort -k1,1nr -k2,2 > "$W/work.tsv"
    [ "$(wc -l < "$W/work.tsv")" = ${#all[@]} ]
    for f in regions like slices; do awk -v f=$f '{n++; s += $3 - $2} END {print f "\t" n "\t" s}' "$W/$f.bed"; done | tee "$OUT/places.tsv"
    touch "$W/done/prepare";;
  reads)
    s=${ONE[0]} d=$W/reads/${ONE[0]}
    step "slices.$s" sliced "${ONE[1]}" "$d"
    echo "$d/reads.cram $s" > "$d/list"
    step "depth.$s" para depth -I "$d/list" -b "$W/windows.bed" -f "$W/genome.fa" -o "$d/depth" -@ 1;;
  fit)
    r=${ONE[0]}; d=$W/fit/$r; [ ! -e "$W/done/fit.$r" ] || exit 0
    rm -rf "$d"; mkdir -p "$d"
    awk -v r="$r" '$4 == r' "$W/regions.bed" > "$d.bed"; [ -s "$d.bed" ]
    mapfile -t who < "$W/fit_people.txt"; for s in "${who[@]}"; do echo "$W/reads/$s/reads.cram $s"; done > "$d.list"; who=("${who[@]/#/$W/reads/}")
    step "fit.$r" para cn -I "$d.list" "${BASE[@]}" -R "$d.bed" -d "${who[@]/%//depth}" -o "$d" --min-samples "$MIN_SAMPLES" --clean p -@ 1
    success "$d/model" "$r.gz" || { rm "$W/done/fit.$r"; tail -25 "$W/log/fit.$r.log"; echo "FATAL: no fit of $r"; exit 1; };;
  person)
    s=${ONE[0]}; d=$W/calls/$s; [ ! -e "$W/done/calls.$s" ] || exit 0
    rm -rf "$d" "$W/done/numbers.$s"; mkdir -p "$d"
    n=0; while read -r _ r; do f=$W/fit/$r/model/$r.gz; if [ -s "$f" ]; then echo "$f"; n=$((n + 1)); fi; done < "$W/work.tsv" > "$W/models_$s.txt"
    step "numbers.$s" para cn-using "$W/models_$s.txt" -I "$W/reads/$s/list" "${BASE[@]}" -d "$W/reads/$s/depth" -o "$d" -@ "$THREADS"
    step "calls.$s" para call -p "$d" "${BASE[@]}" -@ "$THREADS" --clean vp
    # both programs end well when a region fails
    [ "$(find "$d/loci" -name variants.vcf.gz -size +0 | wc -l)" = $n ] || { rm "$W/done/calls.$s"; echo "FATAL: calls of some regions are missing"; exit 1; };;
  *) echo "unknown command $CMD"; exit 1;;
esac
