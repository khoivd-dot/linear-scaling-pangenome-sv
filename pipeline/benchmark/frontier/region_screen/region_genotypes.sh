#!/bin/bash
# PanGenie on the panels of the duplicated regions, for people with assemblies (docs/frontier/FRONTIER_DUPLICATED_REGIONS_GENOTYPES.md).
#   region_genotypes.sh prepare WORK RESULTS         once: the words of every region, and an index for every region and panel
#   region_genotypes.sh person SAMPLE WORK RESULTS   one person's reads, genotypes, truth and Test 2's own score
# WORK has to hold, before `prepare`:
#   genome.fa (GRCh38 without alternative contigs, indexed), nygc/ (the reference that the CRAMs were written with), segdups.bed
#   regions/NAME/region.fa and regions/NAME/panels/ARM.{vcf,alleles.tsv} for every region with panels (region_panels.sh)
#   others.bed: windows of regions without panels, with a name. Their reads are extracted and counted, and then deleted.
# It then gets, per region: ref.fa, geno/SAMPLE_ARM.vcf (PanGenie's output; SAMPLE_ARM.failed after two failures),
#   truth/r_SAMPLE_HAP.{vcf,bed} and score/. All of WORK is private. RESULTS gets the time and memory of every step (steps.sh)
#   and counts of reads and words. Both hold sample names; region_genotypes.py summary leaves them out.
# ARMS names the panels (all five by default); a region without one of them, because it could not be built, goes without it.
# READS_ONLY=1 stops at PanGenie's genotypes and opens no assembly: neither truth nor score.
# REALISTIC_TABLE is the table of people, in tier4/ or with its full path.
# Needs samtools, bcftools' image of heldout.py, jellyfish, bbmap, pv, python with pysam ($PY), $RTG, $TRUVARI, and $PANGENIE, the
# command in front of PanGenie and PanGenie-index. A finished step is not repeated.
set -euo pipefail
CMD=$1; shift
if [ "$CMD" = person ]; then S=$1; shift; fi
mkdir -p "$1/done" "$2"; W=$(readlink -f "$1"); OUT=$(readlink -f "$2")
H=$(dirname "$(readlink -f "$0")"); F=$H/..; PY=${PY:-python3}; THREADS=${THREADS:-$(nproc)}
IMG=quay.io/biocontainers/pangenie:4.2.1--h077b44d_0@sha256:db24bebb23958d0ecfe765dc73bae5bfea58970552561285832c823efc02e66a
PANGENIE=${PANGENIE:-docker run --rm -v $W:$W $IMG}
SEAL=${SEAL:-/usr/share/bbmap/seal.sh}
SHARDS=${SHARDS:-8}; AT_ONCE=$(( THREADS > 3 ? THREADS / 2 : 1 ))
ARMS=${ARMS:-standard standard_keep pathwalk pathwalk_exact mc}; READS_ONLY=${READS_ONLY:-}
export ARMS W OUT H F PY PANGENIE REALISTIC_TABLE=${REALISTIC_TABLE:-haps_realistic2.tsv} BBDUK_MEMORY=${BBDUK_MEMORY:-8g}
. "$H/steps.sh"
regions() { ls "$W/regions"; }
arms() { for a in $ARMS; do [ ! -e "$W/regions/$1/panels/$a.vcf" ] || echo "$a"; done; }   # the panels that region $1 has
each() { xargs -P "$1" -I{} bash -c "set -euo pipefail; $2" _ {}; }   # one job per line of input; $1 inside is the line

# ---------------------------------------------------------------- once
references() {
  regions | each "$THREADS" '"$PY" "$H/region_panels.py" reference "$W/regions/$1/region.fa" "$W/regions/$1/ref.fa"; samtools faidx "$W/regions/$1/ref.fa"' &&
  mkdir -p "$W/words" && "$PY" "$H/region_genotypes.py" candidates "$W"
}
count_words() {   # the words of all regions, counted once in GRCh38
  cat "$W"/words/*.cand.fa > "$W/words/all.fa" &&
  jellyfish count -m 31 -C -s "${WORDS:-100M}" -t "$THREADS" --if "$W/words/all.fa" -o "$W/words/genome.jf" "$W/genome.fa"
}
pick_words() {   # each region by itself: what it recruits reads with, and which of its words occur elsewhere
  ls "$W/words" | sed -n 's/\.cand\.fa$//p' | each "$AT_ONCE" '
    x=$W/words/$1
    jellyfish query -s "$x.cand.fa" "$W/words/genome.jf" > "$x.all"
    jellyfish count -m 31 -C -s 5M -t 1 -o "$x.jf" "$x.window.fa"; jellyfish dump -c "$x.jf" > "$x.inside"
    "$PY" "$F/realistic.py" kmer-filter "$x.cand.fa" "$x.all" "$x.inside" "$x.fa" "$OUT/words_$1.json" --max-outside 10 --elsewhere "$x.elsewhere"
    rm "$x.all" "$x.inside" "$x.jf" "$x.cand.fa" "$x.window.fa"' &&
  rm "$W/words/all.fa" "$W/words/genome.jf" && cat "$W"/words/*.fa > "$W/kmers.fa"
}
index() {   # REGION: the window in a chromosome of N, and every word of it or its panels that occurs elsewhere
  local r=$W/regions/$1; mkdir -p "$r/idx" && cat "$r/ref.fa" "$W/words/$1.elsewhere" > "$r/masked.fa" && export r || return 1
  arms "$1" | each "$AT_ONCE" '$PANGENIE PanGenie-index -v "$r/panels/$1.vcf" -r "$r/masked.fa" -t 2 -e 100000000 -o "$r/idx/$1"'
}

# ---------------------------------------------------------------- one person
fetch() {
  local url i; mkdir -p "$P" && read -r url _ < <("$PY" "$F/realistic.py" reads "$S") &&
  curl -sSf --retry 6 --retry-all-errors -o "$P/reads.cram.crai" "$url.crai" || return 1
  for i in 1 2 3 4 5; do curl -sSf -C - --retry 6 --retry-all-errors -o "$P/reads.cram" "$url" && break; [ $i -lt 5 ] || return 1; sleep 20; done
  samtools quickcheck "$P/reads.cram"
}
extract() {   # as in Test 2, from the file on disk
  export READS=$P/reads.cram P S
  seq $SHARDS | each "$AT_ONCE" 'bash "$F/realistic_shard.sh" "$S" '$SHARDS' "$1" "$P/shard$1" > "$P/shard$1.log" 2>&1 || { tail -20 "$P/shard$1.log"; exit 1; }' &&
  "$PY" "$F/realistic.py" reads-merge "$S" "$OUT/reads_$S.json" "$P"/shard*/shard_*.json && rm "$P/reads.cram"
}
share() {   # every region's own reads: those with at least one of its words
  local refs; refs=$(cd "$W/words" && ls *.fa | tr '\n' ',') && mkdir -p "$P/region" &&
  ( cd "$W/words" && zcat "$P"/shard*/shard_*.fq.gz | "$SEAL" -Xmx"$BBDUK_MEMORY" in=stdin.fq int=f ref="${refs%,}" refnames=t k=31 hdist=0 mm=f \
      ambiguous=all clearzone=1000 threads="$THREADS" pattern="$P/region/%.fq" ) &&
  ( cd "$P/region" && wc -l -- *.fq | awk '$2 != "total" {print $2 "\t" $1 / 4}' > "$OUT/shared_$S.tsv" ) && rm -r "$P"/shard* &&
  for x in "$P"/region/*; do x=${x##*/}; [ -d "$W/regions/${x%.fq}" ] || rm "$P/region/$x"; done
}
truth() (   # in a folder of its own, because pysam leaves the index of a remote file where it runs
  r=$W/regions/$1; at=$(sed -n '1s/^>GRCh38#0#\([^:]*\):\([0-9]*\)-\([0-9]*\)$/\1 \2 \3/p' "$r/region.fa"); mkdir -p "$r/truth" "$P" && cd "$P" || exit 1
  for h in 1 2; do   # shellcheck disable=SC2086
    "$PY" "$F/../tier3/truth_calls.py" "$(truth_url $h)" "$r/ref.fa" $at "$r/truth/r_${S}_$h" --sample "$S" || exit 1
  done
)
truth_url() {
  local n; n=$("$PY" "$F/realistic.py" truth-samples | tr ' ' '\n' | grep "^$S:") &&
  echo "${TRUTH:-https://s3-us-west-2.amazonaws.com/human-pangenomics/working}/${n#*:}/$S/assemblies/release2/alignments/winnowmap/GRCh38_no_alt/$S.GRCh38_no_alt.hap$1.sorted.bam"
}
genotype() {   # all panels of one region; a run that fails is repeated once
  export r=$W/regions/$1 reads=$P/region/$1.fq S; mkdir -p "$r/geno"
  arms "$1" | each "$AT_ONCE" '
    o=$r/geno/${S}_$1
    for try in 1 2; do
      if $PANGENIE PanGenie -f "$r/idx/$1" -i "$reads" -s "$S" -j 2 -t 1 -e 100000000 -o "$o" > "$o.log" 2>&1 && mv "$o"_genotyping.vcf "$o.vcf"; then exit 0; fi
      tail -5 "$o.log"; echo "run $try of $1 failed"
    done
    touch "$o.failed"'
}
score() {   # as Test 2 scored: the panels' own records
  export r=$W/regions/$1 S chrom=${1%%_*}; mkdir -p "$r/score"
  [ -d "$r/sdf" ] || "$RTG" format -o "$r/sdf" "$r/ref.fa" || return 1
  arms "$1" | each "$AT_ONCE" '
    x=$r/score/${S}_$1; [ -e "$r/geno/${S}_$1.vcf" ] || exit 0
    "$PY" "$F/heldout.py" primitives "$r/geno/${S}_$1.vcf" "$r/panels/$1.alleles.tsv" "$x.calls.vcf"
    "$PY" "$F/heldout.py" score "$x.calls.vcf" "$r/panels/$1.alleles.tsv" "$x.truvari.json" --sample "$S" --truth "$r/truth/r" --truth-sv "$r/truth/r" \
      --ref "$r/ref.fa" --chrom "$chrom" --segdups "$W/segdups.bed" --truvari "$TRUVARI"
    "$PY" "$F/realistic.py" vcfeval "$x.calls.vcf" "$x.vcfeval.json" --sample "$S" --truth "$r/truth/r" --segdups "$W/segdups.bed" --chrom "$chrom" \
      --ref "$r/ref.fa" --sdf "$r/sdf" --rtg "$RTG"
    rm -r "${x}".*_work'
}

case $CMD in
  prepare)
    step references references
    step count_words count_words
    step pick_words pick_words
    for n in $(regions); do step "index.$n" index "$n"; done;;
  person)
    P=$W/people/$S
    step "fetch.$S" fetch
    step "extract.$S" extract
    step "share.$S" share
    for n in $(regions); do
      step "genotype.$n.$S" genotype "$n"
      [ -z "$READS_ONLY" ] || continue
      step "truth.$n.$S" truth "$n"
      step "score.$n.$S" score "$n"
    done
    rm -rf "$P";;
  *) echo "unknown command $CMD"; exit 1;;
esac
echo "$CMD done"
