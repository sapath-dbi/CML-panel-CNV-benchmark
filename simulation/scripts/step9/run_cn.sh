#!/bin/bash
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); source "$HERE/config_cn.sh"
LG=$DC/logs; mkdir -p "$LG"
log() { echo "[$(date '+%F %T')] $*"; }
for loc in cdkn2a ikzf1; do
  for r in r1 r2; do
    [ -s "$DC/$loc/bamg/cn1_$r/md5.txt" ] || bash "$SC9/s20_bamg_cn.sh" $loc cn1 $r > "$LG/bamg_${loc}_cn1_$r.log" 2>&1 || { log "bamgineer $loc cn1_$r failed"; exit 1; }
    tail -n 1 "$LG/bamg_${loc}_cn1_$r.log"
  done
  [ "$(cut -d' ' -f1 "$DC/$loc/bamg/cn1_r1/md5.txt")" = "$(cut -d' ' -f1 "$DC/$loc/bamg/cn1_r2/md5.txt")" ] \
    || { log "$loc cn1: r1 and r2 differ (Bamgineer not deterministic for this event); stopped"; exit 1; }
done
for s in 1 2 3 4 5 6 7 8 9 10; do
  check_disk_cn || exit 9
  if [ ! -s "$DC/ikzf1/bamg/cn3_s$s/md5.txt" ]; then
    bash "$SC9/s20_bamg_cn.sh" ikzf1 cn3 s$s > "$LG/bamg_ikzf1_cn3_s$s.log" 2>&1 || { log "bamgineer ikzf1 cn3_s$s failed"; exit 1; }
    tail -n 1 "$LG/bamg_ikzf1_cn3_s$s.log"
  fi
  for job in "cdkn2a cn1 $DES4" "ikzf1 cn1 $DES4" "ikzf1 cn3 $DES4" "cdkn2a cn3 $([ $s = 1 ] && echo NONE || echo V1_Twist25kb V1_Twist50kb V1_Twist100kb)"; do
    set -- $job; loc=$1; st=$2; shift 2
    [ "$1" = NONE ] && continue
    last=${@: -1}
    [ -s "$DC/$loc/datasets/$last/${st}_s$s.bam.bai" ] && continue
    bash "$SC9/s30_dataset_cn.sh" $loc $st $s "$@" > "$LG/dataset_${loc}_${st}_s$s.log" 2>&1 || { log "dataset $loc ${st}_s$s failed"; exit 1; }
    tail -n 1 "$LG/dataset_${loc}_${st}_s$s.log"
  done
  log "seed $s done; WSL free $(fs /) GB, cn123 $(du -sh "$DC" | cut -f1)"
done
bash "$SC9/s40_check_cn.sh" > "$LG/check.log" 2>&1; tail -n 1 "$LG/check.log"
log "all done"
