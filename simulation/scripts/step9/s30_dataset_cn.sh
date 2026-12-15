#!/bin/bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); source "$HERE/config_cn.sh"
LOC=$1; ST=$2; SEED=$3; shift 3; DES=${*:-$DES4}; N=${ST}_s$SEED; loc_params $LOC
L=$DC/$LOC; mkdir -p "$L/supersets" "$L/stats"
if [ $LOC = cdkn2a ] && [ $ST = cn3 ]; then WS=$D7/supersets/w_gain_s$SEED.bam
else
  if [ $ST = cn1 ]; then IN=$L/bamg/cn1_r1/cn1_r1.bam; WS=$L/supersets/w_cn1.bam
  else IN=$L/bamg/$N/$N.bam; WS=$L/supersets/w_$N.bam; fi
  [ -s "$IN.bai" ] || dc $IMG_SAMTOOLS samtools index "$IN"
  [ -s "$WS.bai" ] || bash "$PROJ/scripts/step4/s21_superset4.sh" "${LOC}_$(basename "$WS" .bam)" "$WS" "$IN"
fi
[ -s "$WS.bai" ] || { echo "no window superset $WS"; exit 1; }
F=$(mktemp -d /tmp/scnfifo_XXXX); pids=(); outs=()
for d in V1 V1_Twist25kb V1_Twist50kb V1_Twist100kb; do
  if [[ " $DES " == *" $d "* ]]; then
    mkdir -p "$L/datasets/$d"; mkfifo "$F/$d"; outs+=("$F/$d")
    dc $IMG_SAMTOOLS samtools sort -@ 3 -m 1G -T "$L/work_sort_${d}_$N" -o "$L/datasets/$d/$N.bam" - < "$F/$d" & pids+=($!)
  else outs+=(/dev/null); fi
done
{ dc $IMG_SAMTOOLS samtools view -h "$STEP4/tumour/superset.bam" \
    | awk -v c=$WCHR -v s=$WSTART -v e=$WEND -F'\t' '/^@/ || !($3==c && $4>=s && $4<=e)'
  dc $IMG_SAMTOOLS samtools view "$WS"; } \
 | python3 "$PROJ/scripts/step4/s30_simulate4.py" "$SEED" 0.75 0 "$L/stats/dataset_tumour_$N.tsv" "${outs[@]}" /dev/null
for p in "${pids[@]}"; do wait $p; done
rm -rf "$F"
for d in $DES; do dc $IMG_SAMTOOLS samtools index "$L/datasets/$d/$N.bam"; done
echo "[dataset] $LOC $N ($DES): $(grep records_written "$L/stats/dataset_tumour_$N.tsv" | head -4 | tr '\n' ' ')"
