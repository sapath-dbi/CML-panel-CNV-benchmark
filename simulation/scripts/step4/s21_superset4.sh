#!/bin/bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); source "$HERE/config.sh"
NAME=$1; OUT=$2; shift 2
TMP=$SIM/work/tmp_$NAME; mkdir -p "$TMP" "$(dirname "$OUT")"
if [ $# -gt 1 ]; then
  src() { drun $IMG_SAMTOOLS samtools merge -u -c -p -@ 4 -o - "$@" \
          | drun $IMG_SAMTOOLS samtools view -u -@ 4 -L "$DESIGN/union_padded1000.bed" -f 2 -F 3844 -; }
else
  src() { drun $IMG_SAMTOOLS samtools view -u -@ 4 -M -L "$DESIGN/union_padded1000.bed" -f 2 -F 3844 "$1"; }
fi
src "$@" \
 | drun $IMG_SAMTOOLS samtools collate -O -u -@ 4 - "$TMP/collate" \
 | drun $IMG_SAMTOOLS samtools view -h - \
 | python3 "$HERE/s20_superset4.py" "$DESIGN" "$SIM/stats/superset_$NAME.tsv" \
 | drun $IMG_SAMTOOLS samtools sort -@ 4 -m 1G -T "$TMP/sort" -o "$OUT" -
drun $IMG_SAMTOOLS samtools index "$OUT"
rm -rf "$TMP"
echo "[superset] $NAME: $(grep -P '^kept\t' "$SIM/stats/superset_$NAME.tsv" | cut -f2) pairs kept"
