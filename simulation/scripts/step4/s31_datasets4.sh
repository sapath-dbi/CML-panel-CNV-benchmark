#!/bin/bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); source "$HERE/config.sh"
SUP=$1; LABEL=$2; SEED=$3; THIN=$4; PUR=$5; GROUP=$6; MAP=${7:-}
P=$SIM/fifo/fifo_${GROUP}_$LABEL; rm -rf "$P"; mkdir -p "$P"
pids=""; outs=""
for d in $DESIGNS; do
  mkdir -p "$SIM/datasets/$d/$GROUP"; mkfifo "$P/$d.sam"; outs="$outs $P/$d.sam"
  drun $IMG_SAMTOOLS samtools view -b -@ 2 -o "$SIM/datasets/$d/$GROUP/$LABEL.bam" - < "$P/$d.sam" & pids="$pids $!"
done
drun $IMG_SAMTOOLS samtools view -h "$SUP" \
 | python3 "$HERE/s30_simulate4.py" "$SEED" "$THIN" "$PUR" "$SIM/stats/dataset_${GROUP}_$LABEL.tsv" $outs $MAP
for p in $pids; do wait $p; done
for d in $DESIGNS; do drun $IMG_SAMTOOLS samtools index "$SIM/datasets/$d/$GROUP/$LABEL.bam"; done
rm -rf "$P"
echo "[dataset] $GROUP $LABEL done"
