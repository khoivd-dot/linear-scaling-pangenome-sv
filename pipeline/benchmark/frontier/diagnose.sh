#!/bin/bash
# Frontier diagnosis step 1a (docs/FRONTIER_GENOTYPING_NEXT.md): why most realistic-test people genotype badly outside SDs.
#   diagnose.sh SAMPLE
# Expects in $W: ref/chr22.fa, sdf/, panels/ (ho-panels), idx/ (re-index-* of the realistic run: chr22 + SD partners),
# truth/ and truthsv/ (re-truth), nygc/ (the NYGC GRCh38 FASTA, CRAMs only), and optionally shards/ (re-shard-SAMPLE-*).
# Arms, both panels each, PanGenie log and k-mer histogram kept (the abundance peak sets PanGenie's genotype model):
#   A  region reads: chr22:18-22 Mb plus the chr22 alt contigs, as in the region-only runs (FRONTIER_HELDOUT.md), no
#      unplaced reads; same index as the realistic test, so A vs C changes only the reads.
#   C  the realistic test's recruited reads (8 shards), if all 8 are in shards/.
# Truth check without PanGenie (1000 Genomes people only): the NYGC 30x GATK calls (3202-sample release, FILTER PASS)
# for this person, scored with the same vcfeval against the same assembly truth.
# With DIAG_FIX=1 (fix search, FRONTIER_GENOTYPING_NEXT.md step 2 prep), two candidate fixes for the coverage estimate:
#   CM  recruited reads, index on chr22 masked with N outside 18.4-21.7 Mb + SD partners + every panel k-mer seen
#       elsewhere in GRCh38 ($W/elsewhere.fa), so graph k-mers elsewhere on chr22 cannot collect stray reads;
#   Cc  recruited reads, the original index, PanGenie -c (histogram of all read k-mers, second peak = coverage);
#   AM  region reads, masked index (should match A).
# Needs samtools, bcftools, docker ($IMG), $PY with pysam + truvari, /home/runner/rtg/rtg. Writes $R.
set -euo pipefail
S=$1; F=$(dirname "$(readlink -f "$0")"); mkdir -p "$R" "$W/geno"
read -r URL SUB < <(python3 "$F/realistic.py" reads "$S")
A=(); [ "$SUB" = - ] || A=(-s "$SUB")
REF=$W/nygc/GRCh38_full_analysis_set_plus_decoy_hla.fa; [ -s "$REF" ] && A+=(-T "$REF")

ALTS=$(samtools view -H "$URL" | awk -F'\t' '$1=="@SQ" { sub("SN:", "", $2); if ($2 ~ /^chr22_.*_alt$/) print $2 }' | tr '\n' ' ')
for try in 1 2 3 4; do
  # shellcheck disable=SC2086
  samtools view -@ 3 -u -F 0xF00 "${A[@]}" "$URL" chr22:18000001-22000000 $ALTS | samtools fastq -F 0x900 - > "$W/reads_A.fq" && break
  echo "region read attempt $try failed" >&2; [ $try = 4 ] && exit 1; sleep $((try * 30))
done
ARMS=(A)
if [ "$(ls "$W"/shards/shard_"${S}"_*.fq.gz 2>/dev/null | wc -l)" = 8 ]; then
  zcat "$W"/shards/shard_"${S}"_*.fq.gz > "$W/reads_C.fq"; ARMS+=(C)
fi
for X in "${ARMS[@]}"; do echo "arm $X: $(( $(wc -l < "$W/reads_$X.fq") / 4 )) reads"; done
declare -A IDX=() OPT=() RD=()
for X in "${ARMS[@]}"; do IDX[$X]=idx; OPT[$X]=""; RD[$X]=$X; done
if [ "${DIAG_FIX:-0}" = 1 ]; then
  awk '{print $1":"$2+1"-"$3}' "$F/../tier4/r22_sd_partners.bed" > "$W/partners.reg"
  samtools faidx "$REF" -r "$W/partners.reg" | sed 's/^>\(.*\):\(.*\)-\(.*\)/>\1_\2_\3/' > "$W/partners.fa"
  python3 - "$W/ref/chr22.fa" "$W/masked.fa" <<'PY'
import sys
name, seq = None, []
for line in open(sys.argv[1]):
    if line.startswith(">"):
        name = line
    else:
        seq.append(line.strip())
s = "".join(seq); lo, hi = 18_400_000, 21_700_000
s = "N" * lo + s[lo:hi] + "N" * (len(s) - hi)
with open(sys.argv[2], "w") as o:
    o.write(name)
    for i in range(0, len(s), 60):
        o.write(s[i:i + 60] + "\n")
PY
  cat "$W/partners.fa" "$W/elsewhere.fa" >> "$W/masked.fa"; mkdir -p "$W/idxm"
  for P in deconstruct pathwalk; do
    docker run --rm -v "$W:$W" "$IMG" PanGenie-index -v "$W/panels/$P.bubbles.vcf" -r "$W/masked.fa" -t 4 -e 400000000 -o "$W/idxm/$P" \
      2> "$R/index_masked_$P.log" || { tail -30 "$R/index_masked_$P.log"; exit 1; }
  done
  NEW=(AM); IDX[AM]=idxm; OPT[AM]=""; RD[AM]=A
  if [ -s "$W/reads_C.fq" ]; then NEW+=(CM Cc); IDX[CM]=idxm; OPT[CM]=""; RD[CM]=C; IDX[Cc]=idx; OPT[Cc]="-c"; RD[Cc]=C; fi
  ARMS+=("${NEW[@]}")
fi

for X in "${ARMS[@]}"; do
  for P in deconstruct pathwalk; do
    N=${S}_${X}_$P
    # shellcheck disable=SC2086
    docker run --rm -v "$W:$W" "$IMG" PanGenie -f "$W/${IDX[$X]}/$P" -i "$W/reads_${RD[$X]}.fq" -s "$S" -j 4 -t 4 -e 400000000 ${OPT[$X]} \
      -o "$W/geno/$N" 2> "$R/pangenie_$N.log" || { tail -30 "$R/pangenie_$N.log"; exit 1; }
    grep -h -E "abundance peak|Histogram peak" "$R/pangenie_$N.log"
    cp "$W/geno/${N}_histogram.histo" "$R/" 2>/dev/null && head -41 "$R/${N}_histogram.histo" | tr '\n' ' ' && echo || true
    G=$(ls "$W/geno/${N}"_genotyping*.vcf | head -1)
    $PY "$F/heldout.py" primitives "$G" "$W/panels/$P.alleles.tsv" "$R/calls_$N.vcf" --json "$R/prim_$N.json"
    $PY "$F/heldout.py" score "$R/calls_$N.vcf" "$W/panels/$P.alleles.tsv" "$R/score_$N.json" \
      --sample "$S" --truth "$W/truth/r22" --truth-sv "$W/truthsv/r22" --ref "$W/ref/chr22.fa" --chrom chr22 \
      --segdups "$W/truth/segdups.bed" --truvari /home/runner/venv/bin/truvari
    $PY "$F/realistic.py" vcfeval "$R/calls_$N.vcf" "$R/vcfeval_$N.json" --sample "$S" --truth "$W/truth/r22" \
      --segdups "$W/truth/segdups.bed" --chrom chr22 --ref "$W/ref/chr22.fa" --sdf "$W/sdf" --rtg /home/runner/rtg/rtg
    rm -rf "$R/score_${N}_work" "$R/vcfeval_${N}_work"
  done
done

if [ "$S" != HG002 ] && [ "${DIAG_FIX:-0}" != 1 ]; then
  V=https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/working/20201028_3202_raw_GT_with_annot/20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_chr22.recalibrated_variants.vcf.gz
  for try in 1 2 3 4; do
    bcftools view -r chr22:18000001-22000000 -s "$S" -f PASS "$V" -Ou | bcftools view -i 'GT="alt"' -Ou \
      | bcftools norm -m -any -f "$W/ref/chr22.fa" -Ov -o "$W/nygc_$S.vcf" && break
    echo "NYGC VCF attempt $try failed" >&2; [ $try = 4 ] && exit 1; sleep $((try * 30))
  done
  echo "NYGC PASS records for $S: $(grep -vc '^#' "$W/nygc_$S.vcf")"
  $PY "$F/realistic.py" vcfeval "$W/nygc_$S.vcf" "$R/vcfeval_${S}_nygc.json" --sample "$S" --truth "$W/truth/r22" \
    --segdups "$W/truth/segdups.bed" --chrom chr22 --ref "$W/ref/chr22.fa" --sdf "$W/sdf" --rtg /home/runner/rtg/rtg
  rm -rf "$R/vcfeval_${S}_nygc_work"
fi
python3 -c "import json; json.dump({'sample': '$S', 'reads_url': '$URL', 'subsample': '$SUB', 'arms': '${ARMS[*]}'.split(),
  'alts': '$ALTS'.split(), 'reads': {x: sum(1 for _ in open('$W/reads_' + x + '.fq')) // 4 for x in 'AC' if x in '${ARMS[*]}'.split()}},
  open('$R/diag_$S.json', 'w'), indent=1)"
