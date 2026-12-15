#!/bin/bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); source "$HERE/config7.sh"
EV=$1; SEED=$2; N=${EV}_s$SEED
if [ "$EV" = orig ]; then
  mkdir -p "$D7/orig_input"; IN=$D7/orig_input/chr9.bam; WS=$D7/supersets/w_orig.bam
  if [ ! -s "$IN.bai" ]; then cp "$B6/splitbams/chr9.bam" "$IN"; cp "$B6/splitbams/chr9.bam.bai" "$IN.bai"
    [ "$(md5sum < "$B6/splitbams/chr9.bam")" = "$(md5sum < "$IN")" ] || { echo copy md5 mismatch; exit 1; }; fi
else IN=$D7/bamg/$N/$N.bam; WS=$D7/supersets/w_$N.bam; fi
mkdir -p "$D7/supersets" "$D7/datasets/V1/tumour" "$D7/stats"
[ -s "$WS.bai" ] || bash "$PROJ/scripts/step4/s21_superset4.sh" "w_$N" "$WS" "$IN"
OUT=$D7/datasets/V1/tumour/$N.bam
{ d7 $IMG_SAMTOOLS samtools view -h "$STEP4/tumour/superset.bam" \
    | awk -v c=$WCHR -v s=$WSTART -v e=$WEND -F'\t' '/^@/ || !($3==c && $4>=s && $4<=e)'
  d7 $IMG_SAMTOOLS samtools view "$WS"; } \
 | python3 "$PROJ/scripts/step4/s30_simulate4.py" "$SEED" 0.75 0 "$D7/stats/dataset_tumour_$N.tsv" /dev/stdout /dev/null /dev/null /dev/null /dev/null \
 | d7 $IMG_SAMTOOLS samtools sort -@ 4 -m 1G -T "$D7/work_sort_$N" -o "$OUT" -
d7 $IMG_SAMTOOLS samtools index "$OUT"
echo "[dataset] $N: $(grep records_written_V1 "$D7/stats/dataset_tumour_$N.tsv" | head -1)"
