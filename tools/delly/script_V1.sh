#!/usr/bin/env bash
TOOL=delly
ADAPT=$(cd "$(dirname "$0")/../../scripts/run/adapters" && pwd)
set -uo pipefail
ROOT=$HOME/cml
EXTRA=$ROOT/work/rerun/extra
PANEL=V1
OUT=$EXTRA/$PANEL/${TOOL}_exclude
EXCL=$(cd "$(dirname "$0")/../../scripts/run/pipeline" && pwd)/delly_human.hg38.excl.tsv
BED=$ROOT/honours_cell_line/data/cell_line_data/batch1_V1/bed/V1.bed
REF=$ROOT/ref/GRCh38_masked_v2_decoy_gene.fasta
BAMDIR=$EXTRA/_bams/$PANEL
COHORT="BV173_V1 K562_V1 KCL22_V1 OM9_22_V1"
TARGETS="BV173_V1 K562_V1 KCL22_V1 OM9_22_V1"
MOUNTS="-v $EXCL:$EXCL:ro -v $ROOT/honours_cell_line:$ROOT/honours_cell_line:ro -v $ROOT/ref:$ROOT/ref:ro -v $EXTRA:$EXTRA"
DOCKER="docker run --rm --cpus 8 --memory 8g -u $(id -u):$(id -g) -e HOME=/tmp $MOUNTS"
mkdir -p "$OUT/raw" "$OUT/events" "$BAMDIR"
S=$ROOT/honours_cell_line/data/cell_line_data/batch1_V1/bam
for pair in BV173_V1:BV173 K562_V1:K562 KCL22_V1:KCL22 OM9_22_V1:OM9_22; do
  L=${pair%%:*}; B=${pair##*:}
  ln -sfn "$S/${B}_DNA.trimmed.dedup.bqsr_sorted.bam" "$BAMDIR/$L.bam"
  ln -sfn "$S/${B}_DNA.trimmed.dedup.bqsr_sorted.bam.bai" "$BAMDIR/$L.bam.bai"
done

IMG=dellytools/delly:v1.2.6
BCF=quay.io/biocontainers/bcftools:1.21--h3a4d415_1
echo "[start] $(date) tool=$TOOL panel=$PANEL image=$IMG targets=$TARGETS (single-sample caller; run on target libraries only)"
final=0
for L in $TARGETS; do
  R="$OUT/raw/$L"; mkdir -p "$R"
  $DOCKER --name cml_extra_${PANEL}_${TOOL}_$L -e OMP_NUM_THREADS=1 "$IMG" delly call -g "$REF" -x "$EXCL" -o "$R/$L.delly.bcf" "$BAMDIR/$L.bam" > "$R/delly.log" 2>&1
  rc=$?; echo "[$L delly rc=$rc] $(date)"; tail -5 "$R/delly.log"
  [ $rc -eq 0 ] || { final=$rc; continue; }
  $DOCKER --name cml_extra_${PANEL}_${TOOL}_view_$L "$BCF" bcftools view "$R/$L.delly.bcf" > "$R/$L.delly.vcf"
  rc=$?; echo "[$L bcftools view rc=$rc]"
  python3 "$ADAPT/delly_manta.py" "$R/$L.delly.vcf" "$L" delly "$OUT/events/$L.tsv"
  echo "[$L adapter rc=$?] $(date)"
done
exit $final
