#!/bin/bash
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); source "$HERE/config.sh"
log() { echo "[$(date '+%F %T')] $*"; }
LABELS=""
for s in "$@"; do
  check_disk || exit 9
  L=s${s}_p000; LABELS="$LABELS $L"
  [ -s "$SIM/datasets/V2/tumour/$L.bam.bai" ] || bash "$HERE/s31_datasets4.sh" "$SIM/tumour/superset.bam" "$L" "$s" 0.75 000 tumour || exit 1
done
log "data sets done:$LABELS"
