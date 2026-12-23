#!/usr/bin/env bash
# B05: check that Cyrius v1.1.1 runs and that cyp2d6.py reads its real output. For Kaggle or Google Cloud, not GitHub Actions.
#
#   cyp2d6_example.sh WORK             Cyrius's own unit tests (clone and pip only)
#   cyp2d6_example.sh WORK CRAM REF    also Cyrius on one whole-genome GRCh38 CRAM (CRAM.crai and REF.fai beside them), twice
#
# A software check, never an accuracy claim: nothing is compared with a known genotype. WORK/report.json is the only file
# meant to leave the machine; it has timings, field names and row counts, and no genotype, copy number or sample name.
# The CRAM is linked as donor1.cram because Cyrius takes the sample name from the file name.
set -euo pipefail
WORK=$(mkdir -p "${1:?usage: cyp2d6_example.sh WORK [CRAM REF]}" && cd "$1" && pwd)
CRAM=${2:-} REF=${3:-}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PIN=${CYRIUS_PIN:-7c060db889a8c62dcb1244ed55b371062af4ad9b}   # tag v1.1.1, the last Apache-2.0 commit; same Python as the later PolyForm one
URL=${CYRIUS_URL:-https://github.com/Illumina/Cyrius}
CALLER=$WORK/Cyrius THREADS=$(nproc)

rm -f "$WORK"/time?.json
report() {
python3 - "$WORK" "$PIN" "$THREADS" <<'PY'
import collections, json, os, re, sys
w, pin, threads = sys.argv[1], sys.argv[2], int(sys.argv[3])
text = lambda n: open(f"{w}/{n}").read() if os.path.isfile(f"{w}/{n}") else ""
tail = [l for l in text("unit_tests.txt").splitlines() if re.search(r"\d+ (passed|failed|error)", l)]
out = {"caller": f"Cyrius {pin}", "threads": threads, "unit_tests": tail[-1].strip() if tail else "no summary line", "runs": []}
rows = lambda i, t: [json.loads(l) for l in open(f"{w}/rows{i}/{t}.jsonl")]
EXPECTED = ("Coverage_MAD Median_depth Total_CN Spacer_CN Total_CN_raw Spacer_CN_raw Variants_called CNV_group Genotype Filter "
            "Raw_star_allele Call_info Exon9_CN CNV_consensus d67_snp_call d67_snp_raw Variant_raw_count").split()
digests = []
for i in (1, 2):
    if not os.path.isfile(f"{w}/time{i}.json"):
        continue
    out["runs"].append(json.load(open(f"{w}/time{i}.json")))
    if not os.path.isfile(f"{w}/rows{i}/native.jsonl"):   # where it stopped, without the message: that can hold a genotype
        log = text(f"cyrius{i}.log") + text(f"rows{i}.log")
        out["runs"][-1]["error"] = re.findall(r"^\w+(?:Error|Exception)\b", log, re.M)[-1:] + re.findall(r"line \d+, in \w+", log)[-3:]
        continue
    native = rows(i, "native")
    fields = {k for r in native for k in r["record"]}
    digests.append([r["native_digest"] for r in native])
    out["runs"][-1].update({"samples": len(native),
                        "fields_missing": sorted(set(EXPECTED) - fields), "fields_unexpected": sorted(fields - set(EXPECTED)),
                        "rows_by_status": collections.Counter(r["status"] for r in rows(i, "execution"))})
if len(digests) == 2:
    out["second_run_identical"] = digests[0] == digests[1]
json.dump(out, open(f"{w}/report.json", "w"), indent=1)
print(json.dumps(out, indent=1))
PY
}
trap report EXIT

[ -d "$CALLER/.git" ] || git clone -q "$URL" "$CALLER"
git -C "$CALLER" checkout -q "$PIN"
test "$(git -C "$CALLER" rev-parse HEAD)" = "$PIN"
grep -q "Apache License" "$CALLER/LICENSE.txt"
[ -f "$WORK/py.ok" ] || { python3 -m pip install -q --only-binary=:all: --target "$WORK/py" ${PACKAGES-numpy==1.26.4 scipy==1.11.4 \
  pandas==2.1.4 statsmodels==0.14.1 pysam==0.22.1 pytest==8.3.4} && touch "$WORK/py.ok"; }
export PYTHONPATH=$WORK/py

(cd "$CALLER" && python3 -m pytest -q caller depth_calling) > "$WORK/unit_tests.txt" 2>&1 || true   # reported, not fatal
if [ -n "$CRAM" ]; then
  test -s "$CRAM" -a -s "$CRAM.crai" -a -s "$REF" -a -s "$REF.fai"
  ln -sf "$(realpath "$CRAM")" "$WORK/donor1.cram"; ln -sf "$(realpath "$CRAM.crai")" "$WORK/donor1.cram.crai"
  echo "$WORK/donor1.cram" > "$WORK/manifest.txt"; printf 'donor1\tdonor1\n' > "$WORK/samples.tsv"
  # the second run shows whether the output repeats; it also reads from a warm disk cache, so time the first
  for i in 1 2; do
    rm -rf "$WORK/out$i" "$WORK/rows$i"
    timeout 45m python3 - "$WORK/time$i.json" python3 "$CALLER/star_caller.py" --manifest "$WORK/manifest.txt" --genome 38 \
      --prefix run --outDir "$WORK/out$i" --threads "$THREADS" --reference "$REF" > "$WORK/cyrius$i.log" 2>&1 <<'PY'
import json, resource, subprocess, sys, time
begun = time.time()
code = subprocess.call(sys.argv[2:])
u = resource.getrusage(resource.RUSAGE_CHILDREN)
json.dump({"exit_code": code, "wall_seconds": round(time.time() - begun, 1), "cpu_seconds": round(u.ru_utime + u.ru_stime, 1),
           "largest_process_gb": round(u.ru_maxrss / 1e6, 2)}, open(sys.argv[1], "w"))
sys.exit(code)
PY
    python3 "$HERE/cyp2d6.py" cyrius "$WORK/out$i/run.json" "$WORK/samples.tsv" "example$i" "$WORK/rows$i" 2> "$WORK/rows$i.log"
  done
fi
