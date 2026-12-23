#!/bin/bash
# B06/B09: run calibrate.py on the archived 22q11.2 Test 2 results (real calls of ten HPRC people, all exposed already).
#   calibrate_22q.sh ARCHIVE_DIR CHR22.fa WORK OUT
# ARCHIVE_DIR holds SHA256SUMS and run48834212284/. CHR22.fa is GRCh38 chr22 as used by that run. OUT gets two JSON
# files of totals that name nobody. NA12878 is left out: its truth has no phase. One CPU, Kaggle or Google Cloud only.
set -euo pipefail
[ $# = 4 ] || { sed -n 2,6p "$0"; exit 1; }
HERE=$(cd "$(dirname "$0")" && pwd)
A=$(realpath "$1"); FA=$(realpath "$2"); mkdir -p "$3" "$4"; W=$(realpath "$3"); O=$(realpath "$4"); R=$A/run48834212284
(cd "$A" && grep -E 'run48834212284/' SHA256SUMS | sha256sum -c --quiet)
unzip -qo "$R"/*.re-truth.zip -d "$W/truth"
P=()
for S in $(ls "$R" | sed -n 's/.*\.re-res-\(\(HG\|NA\)[0-9]*\)\.zip/\1/p' | sort -u | grep -v '^NA12878$'); do
  Z=$(ls "$R"/*.re-res-"$S".zip | sort -V | tail -1)      # the later attempt is the one in the committed summary
  unzip -qo "$Z" -d "$W/res"
  P+=(--person "$W/truth/truth/r22_$S" "$W/truth/truth/segdups.bed"
      "deconstruct=$W/res/calls_${S}_deconstruct.vcf" "pathwalk=$W/res/calls_${S}_pathwalk.vcf")
done
[ ${#P[@]} = 50 ] || { echo "expected 10 people, got $((${#P[@]} / 5))"; exit 1; }
python3 "$HERE/calibrate.py" constants "$FA" chr22 "$O/constants_22q.json" "${P[@]}"
# truth records found in segmental duplications per person: standard panel (a) against path-walk (b)
python3 - "$HERE/../../../../docs/results/frontier_runs/frontier_realistic_rept2.json" "$W/donors.json" <<'PY'
import json, sys
d, out = json.load(open(sys.argv[1]))["samples"], []
for i, s in enumerate(sorted(set(d) - {"NA12878"})):
    n = {p: d[s][p]["vcfeval"]["sd"] for p in ("deconstruct", "pathwalk")}
    a, b = ([v["tp_base"], v["tp_base"] + v["fn"]] for v in (n["deconstruct"], n["pathwalk"]))
    out.append({"family": i, "a": a, "b": b})
json.dump(out, open(sys.argv[2], "w"))
PY
python3 "$HERE/calibrate.py" families "$W/donors.json" "$O/families_22q.json" --events 1 3 10
