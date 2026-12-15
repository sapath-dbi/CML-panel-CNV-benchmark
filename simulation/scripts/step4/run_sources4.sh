#!/bin/bash
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); source "$HERE/config.sh"
log() { echo "[$(date '+%F %T')] $*"; }
check_disk || exit 9
[ -s "$SIM/tumour/superset.bam.bai" ] || { mkdir -p "$SIM/tumour"; bash "$HERE/s21_superset4.sh" tumour "$SIM/tumour/superset.bam" "$TUMOUR_BAM" || exit 1; }
log "tumour superset done"
for s in $NORMALS; do
  check_disk || exit 9
  [ -s "$SIM/normals/$s.superset.bam.bai" ] || bash "$HERE/s21_superset4.sh" "$s" "$SIM/normals/$s.superset.bam" \
      "$BIGDIR/normals/$s.realigned.bam" "$SIM3/normals/$s.realigned.bam" || { log "normal $s failed"; exit 1; }
  [ -s "$SIM/datasets/V2/normals/$s.bam.bai" ] || bash "$HERE/s31_datasets4.sh" "$SIM/normals/$s.superset.bam" "$s" none 1 0 normals || exit 1
  log "normal $s done"
done
log "sources done"
