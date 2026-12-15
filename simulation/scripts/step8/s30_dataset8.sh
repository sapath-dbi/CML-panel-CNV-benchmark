#!/bin/bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); source "$HERE/config8.sh"
EV=$1; SEED=$2; N=${EV}_s$SEED
WS=$D7/supersets/w_orig.bam; [ "$EV" = orig ] || WS=$D7/supersets/w_$N.bam
[ -s "$WS.bai" ] || { echo "no window superset $WS"; exit 1; }
F=$(mktemp -d /tmp/s8fifo_XXXX); mkdir -p "$D8/stats"
pids=()
for d in $BB_DESIGNS; do
  mkdir -p "$D8/datasets/$d/tumour"; mkfifo "$F/$d"
  d8 $IMG_SAMTOOLS samtools sort -@ 3 -m 1G -T "$D8/work_sort_${d}_$N" -o "$D8/datasets/$d/tumour/$N.bam" - < "$F/$d" & pids+=($!)
done
{ d8 $IMG_SAMTOOLS samtools view -h "$STEP4/tumour/superset.bam" \
    | awk -v c=$WCHR -v s=$WSTART -v e=$WEND -F'\t' '/^@/ || !($3==c && $4>=s && $4<=e)'
  d8 $IMG_SAMTOOLS samtools view "$WS"; } \
 | python3 "$PROJ/scripts/step4/s30_simulate4.py" "$SEED" 0.75 0 "$D8/stats/dataset_tumour_$N.tsv" \
     /dev/null "$F/V1_Twist25kb" "$F/V1_Twist50kb" "$F/V1_Twist100kb" /dev/null
for p in "${pids[@]}"; do wait $p; done
rm -rf "$F"
for d in $BB_DESIGNS; do d8 $IMG_SAMTOOLS samtools index "$D8/datasets/$d/tumour/$N.bam"; done
echo "[dataset] $N: $(grep records_written "$D8/stats/dataset_tumour_$N.tsv" | tr '\n' ' ')"
