#!/bin/bash
# Locityper with our own panel at the genes of the duplicated-regions study: what each step takes, and changes on GRCh38 (region_locityper.py).
#   region_locityper.sh prepare WORK RESULTS         once: loci, their copies elsewhere, Locityper's database
#   region_locityper.sh person SAMPLE WORK RESULTS   one person's reads, background and genotypes
#   region_locityper.sh finish WORK RESULTS          the changes on GRCh38 and RESULTS/summary.json
# WORK has to hold genome.fa (GRCh38 without alternative contigs, indexed), cram_ref.fa (the reference of the CRAMs, indexed), genes.gtf.gz,
#   region_screen.json, regions.txt (one region per line) and panels/REGION.fa. All of WORK is private. RESULTS/steps.tsv names people too.
# Needs locityper, jellyfish, strobealign, minimap2 and samtools on the path, and python with mappy ($PY). A finished step is not repeated.
# Locityper runs with its defaults, except for one: reads are also fetched from the copies of a gene elsewhere in GRCh38 (--recr-bed),
# because an aligner puts part of a gene's reads there. DEFAULT=1 runs a person once more without it, to see what it costs.
# A person with a locus that Locityper could not do has failed. SOME=1 lets it pass if nine of ten loci are done; the summary counts the others.
set -euo pipefail
CMD=$1; shift
if [ "$CMD" = person ]; then S=$1; shift; fi
mkdir -p "$1/done" "$2"; W=$(readlink -f "$1"); OUT=$(readlink -f "$2")
H=$(dirname "$(readlink -f "$0")"); PY=${PY:-python3}; THREADS=${THREADS:-$(nproc)}
. "$H/steps.sh"

count_words() { jellyfish count --canonical --lower-count 2 --out-counter-len 2 --mer-len 25 --threads "$THREADS" --size "${WORDS:-3G}" --output "$W/counts.jf" "$W/genome.fa"; }
loci() { mapfile -t r < "$W/regions.txt" && "$PY" "$H/region_locityper.py" loci "$W/panels" "$W/genes.gtf.gz" "$W/region_screen.json" "$W/loci" "${r[@]}"; }
copies() {   # one index of the whole genome (-I), or the second-best places of its parts would not be compared
  minimap2 -c -x asm20 -I 16G -N 50 -p 0.1 -t "$THREADS" "$W/genome.fa" "$W/loci/ref.fa" > "$W/loci/hits.paf" && "$PY" "$H/region_locityper.py" copies "$W/loci" "$W/loci/hits.paf"
}
target() { locityper target -o "$W/db" -r "$W/genome.fa" -j "$W/counts.jf" -L "$W/loci/loci.bed" -@ "$THREADS" && all "$W/db" success "$(wc -l < "$W/loci/loci.bed")"; }
augment() {
  locityper augment -d "$W/db" -n GRCh38 -@ "$THREADS" || return 1
  for l in "$W"/db/loci/*; do locityper paf-vcf -i "$l" -r GRCh38 || return 1; done
}
check() { mkdir -p "$W/nobody" && "$PY" "$H/region_locityper.py" calls "$W/panels" "$W/loci" "$W/db" "$W/nobody" "$W/check"; }   # every locus can be written as changes, before anybody is run
all() { local n; n=$(find "$1/loci" -name "$2" | wc -l); [ "$n" = "$3" ] || { [ -n "${SOME:-}" ] && (( n * 10 >= $3 * 9 )); } || { echo "$n of $3 loci are done"; return 1; }; }   # Locityper ends well when loci fail

fetch() {   # eight parts at once
  local url n step i pids=(); mkdir -p "$P"
  url=${READS:-$("$PY" "$H/../realistic.py" reads "$S" | cut -d' ' -f1)}; curl -sSf --retry 6 --retry-all-errors -o "$P/reads.cram.crai" "$url.crai" || return 1
  n=$(curl -sSfI --retry 5 "$url" | tr -d '\r' | awk 'tolower($1) == "content-length:" {print $2}' | tail -1); [ "${n:-0}" -gt 0 ] || return 1
  step=$((n / 8 + 1)); truncate -s "$n" "$P/reads.cram"
  for i in 0 1 2 3 4 5 6 7; do
    for try in 1 2 3 4; do
      curl -sSf -r "$((i * step))-$(((i + 1) * step - 1))" "$url" | dd of="$P/reads.cram" bs=1M seek=$((i * step)) oflag=seek_bytes conv=notrunc status=none && break
      [ $try -lt 4 ] || exit 1; sleep 20
    done & pids+=($!)
  done
  for i in "${pids[@]}"; do wait "$i" || return 1; done
  samtools quickcheck "$P/reads.cram"
}
background() { mkdir -p "$W/background" && locityper preproc -a "$P/reads.cram" "$P/reads.cram.crai" -r "$W/cram_ref.fa" -j "$W/counts.jf" -o "$W/background/$S" -@ "$THREADS" ${BACKGROUND:+-b "$BACKGROUND"}; }
genotype() {   # OUTPUT ARGUMENT...
  local o=$W/$1/$S; mkdir -p "$W/$1"; shift
  locityper genotype -a "$P/reads.cram" "$P/reads.cram.crai" -r "$W/cram_ref.fa" -p "$W/background/$S" -d "$W/db" -o "$o" -s 42 -@ "$THREADS" "$@" &&
  all "$o" res.json.gz "$(wc -l < "$W/loci/loci.bed")"
}

case $CMD in
  prepare)
    SOME=   # the database has to be whole
    step count_words count_words
    step loci loci
    step copies copies
    step target target
    step augment augment
    step check check;;
  person)
    P=$W/people/$S
    step "fetch.$S" fetch
    step "background.$S" background
    step "genotype.$S" genotype geno --recr-bed "$W/loci/copies.bed"
    [ -z "${DEFAULT:-}" ] || step "genotype_default.$S" genotype geno_default
    rm -rf "$P";;
  finish)
    rm -rf "$W/out"; other=(); [ ! -d "$W/geno_default" ] || other=(--other "$W/geno_default")
    "$PY" "$H/region_locityper.py" calls "$W/panels" "$W/loci" "$W/db" "$W/geno" "$W/out"
    "$PY" "$H/region_locityper.py" summary "$W/loci" "$W/out" "$W/geno" "$OUT/steps.tsv" "$OUT/summary.json" "${other[@]}";;
  *) echo "unknown command $CMD"; exit 1;;
esac
echo "$CMD done"
