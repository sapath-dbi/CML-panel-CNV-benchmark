#!/bin/bash
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); source "$HERE/config7.sh"
log() { echo "[$(date '+%F %T')] $*"; }
for s in "$@"; do
  check_disk7 || exit 9
  N=gain_s$s
  if [ ! -s "$D7/datasets/V1/tumour/$N.bam.bai" ]; then
    bash "$HERE/s20_bamgineer7.sh" gain $s || { log "bamgineer $N failed"; exit 1; }
    bash "$HERE/s30_dataset7.sh" gain $s 2>&1 | grep -E "^\[|rror" || true
    [ -s "$D7/datasets/V1/tumour/$N.bam.bai" ] || { log "dataset $N failed"; exit 1; }
  fi
  log "seed $s done"
done
