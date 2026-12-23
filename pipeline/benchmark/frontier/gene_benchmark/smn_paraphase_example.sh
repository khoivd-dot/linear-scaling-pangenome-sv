#!/usr/bin/env bash
# B04: run Paraphase's documented SMN demo and compare its counts with the ones in its docs/demo.md.
# For Kaggle or Google Cloud, not GitHub Actions. Downloads a 0.9 GB reference. The demo names PacBio's copy of the no-ALT
# GRCh38 set; this takes the NCBI original.
#
#   smn_paraphase_example.sh WORK
#
# Do not run this until the project owner has accepted the full PacBio licence: downloading counts as acceptance.
# Paraphase's licence covers PacBio data only and asks for confidentiality: keep WORK private and out of Git. HG01175 is
# the demo sample, so its answer is known here: a software check only, never an accuracy claim.
set -euo pipefail
WORK=$(mkdir -p "${1:?usage: smn_paraphase_example.sh WORK}" && cd "$1" && pwd)
PIN=39bfb9f430b04e34c764437a3dc533477cae982a   # tag v4.1.0
TAR=paraphase-v4.1.0-x86_64-unknown-linux-gnu.tar.gz
TAR_SHA=b650fa83cbdbb4b19b1b26bd0aae923e60101919ea96494f93aa58e3abc265de
FASTA=GCA_000001405.15_GRCh38_no_alt_analysis_set.fna
NCBI=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids
cd "$WORK"
mkdir -p results
[ -d src/.git ] || git clone -q https://github.com/PacificBiosciences/paraphase src
git -C src checkout -q "$PIN"
[ -f "$TAR" ] || curl -fsSL --retry 5 -o "$TAR" "https://github.com/PacificBiosciences/paraphase/releases/download/v4.1.0/$TAR"
echo "$TAR_SHA  $TAR" | sha256sum -c -
tar -xzf "$TAR"
if [ ! -s "$FASTA" ]; then
  curl -fsS --retry 5 -o "$FASTA.gz" "$NCBI/$FASTA.gz"
  gzip -dc "$FASTA.gz" > "$FASTA.part" && mv "$FASTA.part" "$FASTA"
fi
curl -fsS --retry 5 -o "$FASTA.fai" "$NCBI/$FASTA.fai"
"$WORK/${TAR%.tar.gz}/paraphase" -b src/tests/data/bams/HG01175_smn1_extracted.bam -r "$FASTA" -o results -p HG01175 -g smn1 -t "$(nproc)"
python3 - results/HG01175.paraphase.json <<'PY'
import json, sys
got = json.load(open(sys.argv[1]))["smn1"]["region_specific_info"]
want = {"smn1_cn": 2, "smn2_cn": 1, "smn_del78_cn": 1}   # docs/demo.md at the pinned commit
got = {k: got.get(k) for k in want}
print("got", got, "documented", want)
sys.exit(got != want)
PY
