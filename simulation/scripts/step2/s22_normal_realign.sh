#!/bin/bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); source "$HERE/config.sh"
S=$1
CRAM=$CRAMDIR/$S.final.cram; R1000=$SIM/ref/1000G/GRCh38_full_analysis_set_plus_decoy_hla.fa
OUT=$SIM/normals/$S.realigned.bam; TMP=$SIM/work/tmp_n_$S; mkdir -p "$TMP" "$SIM/normals" "$SIM/stats"
RG='@RG\tID:'$S'\tSM:'$S'\tLB:'$S'\tPL:ILLUMINA'
if [ ! -s "$OUT.bai" ]; then
  drun $IMG_SAMTOOLS samtools view -u -@ 4 -T "$R1000" -M -L "$PROJ/design/step2/union_padded1000.bed" -f 2 -F 3844 "$CRAM" \
   | drun $IMG_SAMTOOLS samtools collate -O -u -@ 4 - "$TMP/collate" \
   | drun $IMG_SAMTOOLS samtools fastq -n -1 /dev/stdout -2 /dev/stdout -0 /dev/null -s "$TMP/singletons.fq" - 2> "$SIM/stats/normal_fastq_$S.txt" \
   | drun $IMG_BWA bwa mem -p -t 26 -K 100000000 -R "$RG" "$REF" - 2> "$SIM/logs/bwa_mem_$S.log" \
   | drun $IMG_SAMTOOLS samtools sort -@ 4 -m 1G -T "$TMP/sort" -o "$OUT" -
  drun $IMG_SAMTOOLS samtools index "$OUT"
fi
rm -rf "$TMP"
bash "$HERE/s21_superset_bam.sh" "$S" "$OUT" "$SIM/normals/$S.superset.bam"
