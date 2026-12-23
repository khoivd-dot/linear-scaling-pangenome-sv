#!/usr/bin/env bash
# B04: reproduce SMNCopyNumberCaller's own checks and its bundled example. For Kaggle or Google Cloud, not GitHub Actions.
#
#   smn_example.sh WORK            the caller's own unit tests (clone and pip only)
#   smn_example.sh WORK HG03458    also the caller on that public 1000 Genomes CRAM, compared with the bundled JSON
#                                  (downloads 14.9 GB of CRAM and 3.3 GB of reference; nothing is cropped)
#
# HG03458 is one of the two samples in the caller's example file, so its published answer is known here: use it for this
# software check only, never for an accuracy claim. WORK/results holds individual calls and stays out of Git.
# The caller's chart script is left out because it loads SMN_1kGP_results.tsv, that caller's results for samples that may
# end up in the final set. The file is deleted from the clone before anything runs.
set -euo pipefail
WORK=$(mkdir -p "${1:?usage: smn_example.sh WORK [HG03458]}" && cd "$1" && pwd)
SAMPLE=${2:-}
PIN=7fc5ca5a177f667a03d13f5b2f6d27cb8e0f3258   # tag v1.1.2, the last Apache-2.0 release; same code as the later PolyForm one
S3=https://1000genomes.s3.amazonaws.com
CALLER=$WORK/SMNCopyNumberCaller OUT=$WORK/results
mkdir -p "$OUT"

[ -d "$CALLER/.git" ] || git clone -q https://github.com/Illumina/SMNCopyNumberCaller "$CALLER"
git -C "$CALLER" checkout -q "$PIN"
test "$(git -C "$CALLER" rev-parse HEAD)" = "$PIN"
rm -f "$CALLER/charts/data/SMN_1kGP_results.tsv"
python3 -m pip install -q --target "$WORK/py" "numpy>=1.16" "scipy>=1.2" "pysam>=0.15.3" "statsmodels>=0.9" pytest
export PYTHONPATH=$WORK/py
python3 -m pip freeze --path "$WORK/py" > "$OUT/packages.txt"

(cd "$CALLER" && python3 -m pytest -q -rs depth_calling caller) 2>&1 | tee "$OUT/unit_tests.txt"
[ -n "$SAMPLE" ] || exit 0

# Run accession and MD5 from the 1000 Genomes high-coverage sequence index
case $SAMPLE in
  HG03458) RUN=ERR3242566 MD5=73de66b6578b2766b8cce654116bc704 ;;
  *) echo "only HG03458 is set up" >&2; exit 2 ;;
esac
get() { curl -fsS --retry 5 -C - -o "$2" "$1"; }
CRAM=$WORK/$SAMPLE.cram REF=$WORK/GRCh38_full_analysis_set_plus_decoy_hla.fa
[ -f "$CRAM.ok" ] || { get "$S3/1000G_2504_high_coverage/data/$RUN/$SAMPLE.final.cram" "$CRAM"
                       echo "$MD5  $CRAM" | md5sum -c - && touch "$CRAM.ok"; }
[ -s "$CRAM.crai" ] || get "$S3/1000G_2504_high_coverage/data/$RUN/$SAMPLE.final.cram.crai" "$CRAM.crai"
[ -f "$REF.ok" ] || { get "$S3/technical/reference/GRCh38_reference_genome/$(basename "$REF")" "$REF"
                      get "$S3/technical/reference/GRCh38_reference_genome/$(basename "$REF").fai" "$REF.fai"
                      touch "$REF.ok"; }
echo "$CRAM" > "$WORK/manifest.txt"
start=$SECONDS
python3 "$CALLER/smn_caller.py" --manifest "$WORK/manifest.txt" --genome 38 --prefix "$SAMPLE" --outDir "$OUT" \
  --threads "$(nproc)" --reference "$REF"
echo "caller seconds: $((SECONDS - start))" | tee "$OUT/time.txt"
sha256sum "$OUT/$SAMPLE.json" "$OUT/$SAMPLE.tsv" "$CALLER/charts/data/example_smn.json" > "$OUT/sha256.txt"

python3 - "$OUT/$SAMPLE.json" "$CALLER/charts/data/example_smn.json" "$SAMPLE" "$OUT/comparison.json" <<'PY'
import json, sys
ours, bundled = (json.load(open(p))[sys.argv[3]] for p in sys.argv[1:3])
fields = sorted(set(ours) | set(bundled))
differ = {f: [ours.get(f), bundled.get(f)] for f in fields if ours.get(f) != bundled.get(f)}
json.dump({"fields": len(fields), "same": len(fields) - len(differ), "differ_ours_bundled": differ},
          open(sys.argv[4], "w"), indent=1)
print(f"{len(fields) - len(differ)} of {len(fields)} fields equal the bundled example; differing: {sorted(differ)}")
PY
