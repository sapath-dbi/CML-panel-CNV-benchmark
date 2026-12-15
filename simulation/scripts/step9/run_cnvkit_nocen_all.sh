#!/bin/bash
set -uo pipefail
SIM_DATA=${SIM_DATA:-$HOME}
PROJ=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd); SC9=$PROJ/scripts/step9
P=${P:-8}; LG=$SIM_DATA/cn123/logs/cnvkit_nocen; mkdir -p "$LG"; R=$SIM_DATA/cn123/nocen_runs; LONG=BV173_DNA.trimmed.dedup.bqsr_sorted
fs() { df -BG --output=avail "$1" | tail -1 | tr -dc 0-9; }
complete() { [ -s "$1/times.tsv" ] && [ "$(cut -f2 "$1/times.tsv" | tail -1)" = 0 ] && [ -s "$1/collect/$LONG.call.cns" ] \
  && [ -s "$1/collect/$LONG.cnr" ] && [ -s "$1/collect/$LONG.cns" ]; }
for s in 1 2 3 4 5 6 7 8 9 10; do for d in V1_Twist25kb V1_Twist50kb V1_Twist100kb V1; do
  for g in "cdkn2a cn1" "cdkn2a cn3" "ikzf1 cn1" "ikzf1 cn3" "shared cn2"; do set -- $g
    W=$R/$1/$d/${2}_s$s
    complete "$W" && continue
    [ -d "$W" ] && docker run --rm --log-driver none -v "$R/$1/$d":/w alpine:latest rm -rf "/w/${2}_s$s"
    while [ "$(jobs -rp | wc -l)" -ge "$P" ]; do wait -n; done
    [ "$(fs /)" -ge 20 ] && [ "$(fs "$SIM_DATA")" -ge 60 ] || { echo "STOP: disk below limit"; wait; exit 9; }
    bash "$SC9/run_cnvkit_nocen.sh" $1 $2 $d $s > "$LG/$1_${d}_$2_s$s.log" 2>&1 &
  done
done; done
wait
n=0; for W in $R/*/*/*_s*; do complete "$W" && n=$((n+1)) || echo "NOT complete: $W"; done
echo "[$(date '+%F %T')] nocen runs complete $n / 200; WSL free $(fs /) GB; nocen_runs $(du -sh $R | cut -f1)"
cd "$SC9" && python3 -B s91_tables_nocen.py && python3 -B s92_export_nocen.py
