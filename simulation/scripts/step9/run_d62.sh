#!/bin/bash
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); source "$HERE/config_cn.sh"
LG=$DC/logs/d62; mkdir -p "$LG"; P=${P:-8}
log() { echo "[$(date '+%F %T')] $*"; }
L=$DC/ikzf1bv
for r in r1 r2; do
  [ -s "$L/bamg/cn1_$r/md5.txt" ] || bash "$SC9/s20_bamg_cn.sh" ikzf1bv cn1 $r > "$LG/bamg_cn1_$r.log" 2>&1 || { log "bamgineer cn1_$r failed"; exit 1; }
  tail -n 1 "$LG/bamg_cn1_$r.log"
done
[ "$(cut -d' ' -f1 "$L/bamg/cn1_r1/md5.txt")" = "$(cut -d' ' -f1 "$L/bamg/cn1_r2/md5.txt")" ] || { log "cn1 r1 and r2 differ; stopped"; exit 1; }
if [ ! -s "$L/bamg/cn3_s1/md5.txt" ]; then
  G=$SIM_DATA/single_chrom/ikzf1/bamg/gain_s1; O=$L/bamg/cn3_s1; mkdir -p "$O/in"
  ln -f "$G/gain_s1.bam" "$O/cn3_s1.bam"; cp "$G/in/"* "$O/in/"
  ( cd "$O"; md5sum cn3_s1.bam > md5.txt )
  echo "reused (hard link) $G/gain_s1.bam, md5 $(cut -d' ' -f1 "$G/md5.txt"); definition and inputs identical (st3_d62_reuse.sh)" > "$O/REUSED.txt"
fi
for s in 2 3 4 5 6 7 8 9 10; do
  check_disk_cn || exit 9
  [ -s "$L/bamg/cn3_s$s/md5.txt" ] && continue
  bash "$SC9/s20_bamg_cn.sh" ikzf1bv cn3 s$s > "$LG/bamg_cn3_s$s.log" 2>&1 || { log "bamgineer cn3_s$s failed"; exit 1; }
  tail -n 1 "$LG/bamg_cn3_s$s.log"
done
for s in 1 2 3 4 5 6 7 8 9 10; do for st in cn1 cn3; do
  check_disk_cn || exit 9
  [ -s "$L/datasets/V1_Twist100kb/${st}_s$s.bam.bai" ] && continue
  bash "$SC9/s30_dataset_cn.sh" ikzf1bv $st $s > "$LG/dataset_${st}_s$s.log" 2>&1 || { log "dataset ${st}_s$s failed"; exit 1; }
  tail -n 1 "$LG/dataset_${st}_s$s.log"
done; log "seed $s data sets done; WSL free $(fs /) GB"; done
bash "$SC9/s41_check_bv.sh" > "$LG/check.log" 2>&1; tail -n 1 "$LG/check.log"
grep -q MISSING "$RESC/datasets_check_ikzf1_bv.tsv" && { log "missing data sets; stopped"; exit 1; }
