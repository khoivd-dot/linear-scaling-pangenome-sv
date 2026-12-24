# step NAME COMMAND...: runs a command once and writes down what it took. Sourced by region_panels.sh and region_genotypes.sh.
# $W/done marks finished steps, $W/NAME.log holds the output. $OUT/steps.tsv gets the name, seconds, processor seconds and the
# most memory in MB that the step added, taken from the whole machine, so nothing else should run on it.
busy() { awk '/^cpu / {print int(($2 + $3 + $4 + $7 + $8) / 100)}' /proc/stat; }
used() { awk '/^MemTotal/ {t = $2} /^MemAvailable/ {print int((t - $2) / 1024)}' /proc/meminfo; }
step() {
  local name=$1 t0=$SECONDS cpu0 m0 watch; shift
  [ ! -e "$W/done/$name" ] || return 0
  cpu0=$(busy); m0=$(used); echo 0 > "$W/peak"
  ( m=0; while :; do u=$(used); (( u <= m )) || { m=$u; echo $m > "$W/peak"; }; sleep 0.5; done ) & watch=$!
  "$@" > "$W/$name.log" 2>&1 || { kill $watch; tail -25 "$W/$name.log"; echo "FATAL: $name failed"; return 1; }
  kill $watch; wait $watch 2> /dev/null || true
  printf '%s\t%s\t%s\t%s\n' "$name" $((SECONDS - t0)) $(($(busy) - cpu0)) $(($(cat "$W/peak") > m0 ? $(cat "$W/peak") - m0 : 0)) | tee -a "$OUT/steps.tsv"
  touch "$W/done/$name"
}
