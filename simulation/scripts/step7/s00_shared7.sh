#!/bin/bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); source "$HERE/config7.sh"
mkdir -p "$D7/shared/normals" "$D7/logs"
SNPF=$SIM_DATA/cml/honours_cell_line/scripts_pipeline/pipeline/dbSNP151.hg38-commonSNP_minFreq5Perc_with_CHR.vcf
for f in "$STEP4"/datasets/V1/normals/*.bam "$STEP4"/datasets/V1/normals/*.bai "$SNPF"; do
  case $f in *.vcf) o=$D7/shared/$(basename "$f");; *) o=$D7/shared/normals/$(basename "$f");; esac
  [ -s "$o" ] || cp "$f" "$o"
  [ "$(md5sum < "$f")" = "$(md5sum < "$o")" ] || { echo "md5 differs: $o"; exit 1; }
done
echo "shared copies ok"
