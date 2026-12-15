#!/usr/bin/env bash
TOOL=manta
ADAPT=$(cd "$(dirname "$0")/../../scripts/run/adapters" && pwd)
set -uo pipefail
ROOT=$HOME/cml
EXTRA=$ROOT/work/rerun/extra
PANEL=V1
OUT=$EXTRA/$PANEL/${TOOL}_callregions
BCF=quay.io/biocontainers/bcftools:1.21--h3a4d415_1
BED=$ROOT/honours_cell_line/data/cell_line_data/batch1_V1/bed/V1.bed
REF=$ROOT/ref/GRCh38_masked_v2_decoy_gene.fasta
BAMDIR=$EXTRA/_bams/$PANEL
COHORT="BV173_V1 K562_V1 KCL22_V1 OM9_22_V1"
TARGETS="BV173_V1 K562_V1 KCL22_V1 OM9_22_V1"
MOUNTS="-v $ROOT/honours_cell_line:$ROOT/honours_cell_line:ro -v $ROOT/ref:$ROOT/ref:ro -v $EXTRA:$EXTRA"
DOCKER="docker run --rm --cpus 8 --memory 8g -u $(id -u):$(id -g) -e HOME=/tmp $MOUNTS"
mkdir -p "$OUT/raw" "$OUT/events" "$BAMDIR"
S=$ROOT/honours_cell_line/data/cell_line_data/batch1_V1/bam
for pair in BV173_V1:BV173 K562_V1:K562 KCL22_V1:KCL22 OM9_22_V1:OM9_22; do
  L=${pair%%:*}; B=${pair##*:}
  ln -sfn "$S/${B}_DNA.trimmed.dedup.bqsr_sorted.bam" "$BAMDIR/$L.bam"
  ln -sfn "$S/${B}_DNA.trimmed.dedup.bqsr_sorted.bam.bai" "$BAMDIR/$L.bam.bai"
done

IMG=quay.io/biocontainers/manta:1.6.0--h9ee0642_1
echo "[start] $(date) tool=$TOOL panel=$PANEL image=$IMG targets=$TARGETS (single-sample caller; run on target libraries only)"
final=0
sort -k1,1 -k2,2n "$BED" | cut -f1-3 > "$OUT/raw/callregions.bed"
$DOCKER --name cml_extra_${PANEL}_${TOOL}_bgzip "$BCF" bgzip -f "$OUT/raw/callregions.bed"
$DOCKER --name cml_extra_${PANEL}_${TOOL}_tabix "$BCF" tabix -f -p bed "$OUT/raw/callregions.bed.gz"
for L in $TARGETS; do
  R="$OUT/raw/$L"; rm -rf "$R"; mkdir -p "$R"
  $DOCKER --name cml_extra_${PANEL}_${TOOL}_cfg_$L "$IMG" configManta.py --bam "$BAMDIR/$L.bam" --referenceFasta "$REF" --exome --callRegions "$OUT/raw/callregions.bed.gz" --runDir "$R/run"
  rc=$?; echo "[$L configManta rc=$rc] $(date)"
  [ $rc -eq 0 ] || { final=$rc; continue; }
  $DOCKER --name cml_extra_${PANEL}_${TOOL}_$L "$IMG" python2 "$R/run/runWorkflow.py" -m local -j 8 -g 8 > "$R/workflow.log" 2>&1
  rc=$?; echo "[$L runWorkflow rc=$rc] $(date)"; tail -3 "$R/workflow.log"
  [ $rc -eq 0 ] || { final=$rc; grep -iE "error|exception" "$R/workflow.log" | head -20; continue; }
  cp "$R/run/results/variants/diploidSV.vcf.gz" "$R/$L.diploidSV.vcf.gz"
  cp "$R/run/results/variants/candidateSV.vcf.gz" "$R/$L.candidateSV.vcf.gz"
  rm -rf "$R/run/workspace"
  python3 "$ADAPT/delly_manta.py" "$R/$L.diploidSV.vcf.gz" "$L" manta "$OUT/events/$L.tsv"
  echo "[$L adapter rc=$?] $(date)"
done
exit $final
