#!/bin/bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); source "$HERE/config.sh"
NAME=$1; IN=$2; OUT=$3; HAP=${4:-}
TMP=$SIM/work/tmp_$NAME; mkdir -p "$TMP" "$(dirname "$OUT")" "$SIM/stats"
drun $IMG_SAMTOOLS samtools view -u -@ 4 -M -L "$PROJ/design/step2/union_padded1000.bed" -f 2 -F 3844 "$IN" \
 | drun $IMG_SAMTOOLS samtools collate -O -u -@ 4 - "$TMP/collate" \
 | drun $IMG_SAMTOOLS samtools view -h - \
 | python3 "$HERE/s20_superset.py" "$PROJ/design/step2" "$SIM/stats/superset_$NAME.tsv" $HAP \
 | drun $IMG_SAMTOOLS samtools sort -@ 4 -m 1G -T "$TMP/sort" -o "$OUT" -
drun $IMG_SAMTOOLS samtools index "$OUT"
rm -rf "$TMP"
echo "[superset] $NAME: $(grep -P '^kept\t' "$SIM/stats/superset_$NAME.tsv" | cut -f2) pairs kept"
