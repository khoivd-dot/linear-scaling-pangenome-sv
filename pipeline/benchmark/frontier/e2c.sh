#!/usr/bin/env bash
# Frontier E2c (docs/frontier/FRONTIER_E4.md section 4): reconstruct HPRC release 2's impg partitioning from the
# release 2 tracepoint alignments on one GitHub runner.
#   e2c.sh OUT_DIR
# One genome-wide `impg partition` seeded from CHM13's chromosomes, as HPRC did.
# Gates (reported, never skipped silently): >= 60 GB free disk across / and /mnt after cleanup, >= 14 GB MemAvailable.
# impg 0.4.1 needs every assembly's sequence to turn tracepoints into CIGARs, so partitions run with --approximate
# (bed output only; coordinates at tracepoint resolution). This is a deviation recorded in the write-up.
set -uo pipefail
OUT=$(realpath -m "$1"); mkdir -p "$OUT"
IMG=ghcr.io/pangenome/pggb@sha256:44f3563c5c3e2032c293fe309eed178b754021b07963ca4857e4ae5efda86474
S3=https://s3-us-west-2.amazonaws.com/human-pangenomics
T0=$(date +%s)
J="$OUT/e2c_run.json"
note() { python3 - "$J" "$@" <<'PY'
import json, os, sys
p = sys.argv[1]; d = json.load(open(p)) if os.path.exists(p) else {}
for kv in sys.argv[2:]:
    k, v = kv.split("=", 1)
    try: v = json.loads(v)
    except ValueError: pass
    d[k] = v
json.dump(d, open(p, "w"), indent=1)
PY
}

# 1. free disk (preinstalled toolchains we never use)
sudo rm -rf /usr/share/dotnet /usr/local/lib/android /opt/ghc /usr/local/.ghcup /opt/hostedtoolcache/CodeQL /usr/local/share/boost 2>/dev/null
docker image prune -af >/dev/null 2>&1 || true
docker pull -q $IMG >/dev/null
ROOT_FREE=$(df -BG --output=avail / | tail -1 | tr -dc 0-9)
MNT_FREE=$(df -BG --output=avail /mnt 2>/dev/null | tail -1 | tr -dc 0-9); MNT_FREE=${MNT_FREE:-0}
MEM=$(awk '/MemAvailable/ {printf "%d", $2/1048576}' /proc/meminfo)
note "disk_free_root_gb=$ROOT_FREE" "disk_free_mnt_gb=$MNT_FREE" "mem_available_gb=$MEM" "nproc=$(nproc)" \
     "impg=\"$(docker run --rm $IMG impg --version)\""
if [ $((ROOT_FREE + MNT_FREE)) -lt 60 ] || [ "$MEM" -lt 14 ]; then
  note 'status="not run: resource gate failed"'; cat "$J"; exit 0
fi

# 2. TPAs on the larger disk, index next to them
if [ "$MNT_FREE" -gt "$ROOT_FREE" ]; then D=/mnt/e2c; sudo mkdir -p $D && sudo chown "$USER" $D; else D=$HOME/e2c; mkdir -p $D; fi
curl -sS "$S3?list-type=2&prefix=pangenomes/freeze/release2/impg/tpas/&max-keys=1000" \
  | grep -o '<Key>[^<]*\.tpa</Key>' | sed 's/<\/\?Key>//g' > $D/keys.txt
note "tpa_files=$(wc -l < $D/keys.txt)"
T1=$(date +%s)
xargs -P 8 -I{} sh -c 'f=$(basename {}); [ -s "$0/$f" ] || curl -sS -f --retry 6 --retry-all-errors -o "$0/$f" "$1/{}"' $D $S3 < $D/keys.txt
ls $D/*.tpa > $D/list.txt
note "tpa_downloaded=$(wc -l < $D/list.txt)" "tpa_gb=$(du -sBG $D | cut -f1 | tr -dc 0-9)" "download_s=$(( $(date +%s) - T1 ))"
T1=$(date +%s)
/usr/bin/time -v -o $OUT/index_time.txt docker run --rm -v $D:$D -w $D $IMG impg index --alignment-list $D/list.txt \
  > $OUT/index.log 2>&1
note "index_exit=$?" "index_s=$(( $(date +%s) - T1 ))" \
     "index_peak_rss_mb=$(awk -F: '/Maximum resident/ {printf "%d", $2/1024}' $OUT/index_time.txt)" \
     "disk_after_index_gb=$(df -BG --output=avail $D | tail -1 | tr -dc 0-9)"

# 3. one genome-wide partition with HPRC's flags, seeded from CHM13's chromosomes in order (impg partition keeps
#    going until every sequence is covered, so this is the whole-genome run, not a per-chromosome one)
FLAGS="-w 1000000 -m 5 --min-missing-size 10000 -d 1000000 --min-transitive-len 1000 --selection-mode total --approximate"
for c in $(seq 1 22) X Y M; do echo "CHM13#0#chr$c"; done > $D/start.txt
note "flags=\"$FLAGS\""
LEFT=$(( 320 * 60 - ($(date +%s) - T0) ))
mkdir -p $OUT/partition; T1=$(date +%s)
timeout $LEFT /usr/bin/time -v -o $OUT/partition/time.txt \
  docker run --rm -v $D:$D -v $OUT:$OUT -w $D $IMG impg partition --alignment-list $D/list.txt $FLAGS -t 4 \
    --starting-sequences-file $D/start.txt --output-folder $OUT/partition > $OUT/partition/log.txt 2>&1
RC=$?
tail -3 $OUT/partition/log.txt
note "partition_exit=$RC" "partition_s=$(( $(date +%s) - T1 ))" "partition_timeout_s=$LEFT" \
     "partition_records=$(cat $OUT/partition/partitions.bed 2>/dev/null | wc -l)" \
     "partition_peak_rss_mb=$(awk -F: '/Maximum resident/ {printf "%d", $2/1024}' $OUT/partition/time.txt 2>/dev/null)"
[ -s $OUT/partition/partitions.bed ] && gzip -f $OUT/partition/partitions.bed

# 4. fallback (section 4) if the partition did not finish: transitive query from the five GRCh38 loci
if [ $RC -ne 0 ]; then
  note 'fallback="partition did not finish: impg query -x from the GRCh38 loci"'
  python3 "$(dirname "$(realpath "$0")")/../tier4/sets.py" region-bed > $D/loci.bed
  timeout 1800 docker run --rm -v $D:$D -v $OUT:$OUT -w $D $IMG impg query --alignment-list $D/list.txt -b $D/loci.bed \
    -x -m 5 --min-transitive-len 1000 -d 1000000 --approximate -o bed -t 4 > $OUT/fallback_query.bed 2> $OUT/fallback.log
  note "fallback_exit=$?" "fallback_records=$(wc -l < $OUT/fallback_query.bed)"
fi
note "total_s=$(( $(date +%s) - T0 ))" 'status="done"'
cat "$J"
