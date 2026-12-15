#!/usr/bin/env bash
TOOL=clincnv
ADAPT=$(cd "$(dirname "$0")/../../scripts/run/adapters" && pwd)
set -uo pipefail
ROOT=$HOME/cml
EXTRA=$ROOT/work/rerun/extra
PANEL=V1
OUT=$EXTRA/$PANEL/$TOOL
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

IMG=clincnv:1.0
W=$OUT/raw
echo "[start] $(date) tool=$TOOL panel=$PANEL image=$IMG cohort=$COHORT targets=$TARGETS"

$DOCKER --name cml_extra_${PANEL}_${TOOL}_bed -w "$W" "$IMG" bash -c "bedtools nuc -fi '$REF' -bed '$BED' > '$W/_nuc.tsv'"
head -1 "$W/_nuc.tsv"
awk -F'\t' -v OFS='\t' 'NR>1{print $1,$2,$3,$6,$4}' "$W/_nuc.tsv" > "$W/panel.bed"
rm -f "$W/_nuc.tsv"
echo "panel.bed targets: $(wc -l < "$W/panel.bed")"; head -2 "$W/panel.bed"

BAMS=""; for L in $COHORT; do BAMS="$BAMS $BAMDIR/$L.bam"; done
$DOCKER --name cml_extra_${PANEL}_${TOOL}_cov -w "$W" "$IMG" bash -c "samtools --version | head -2; samtools bedcov -Q 3 '$W/panel.bed' $BAMS > '$W/_bedcov.tsv'"
N=$(echo $COHORT | wc -w)
{ printf 'chr\tstart\tend'; for L in $COHORT; do printf '\t%s' "$L"; done; printf '\n'
  awk -F'\t' -v n="$N" '{len=$3-$2; printf "%s\t%s\t%s", $1,$2,$3; for(i=6;i<=5+n;i++) printf "\t%.4f", $i/len; printf "\n"}' "$W/_bedcov.tsv"
} > "$W/normal.cov"
rm -f "$W/_bedcov.tsv"
echo "normal.cov lines: $(wc -l < "$W/normal.cov")"; head -2 "$W/normal.cov"

mkdir -p "$W/result_default"
$DOCKER --name cml_extra_${PANEL}_${TOOL} -w "$W" "$IMG" Rscript /opt/ClinCNV/clinCNV.R \
  --normal "$W/normal.cov" --bed "$W/panel.bed" --out "$W/result_default" \
  --folderWithScript /opt/ClinCNV --numberOfThreads 8 --hg38 2>&1 | tee "$W/attempt1_default.log"
rc1=${PIPESTATUS[0]}
n1=$(find "$W/result_default" -name '*_cnvs.tsv' | wc -l)
echo "[attempt1 default] rc=$rc1 per-sample result files=$n1 $(date)"

RES="$W/result_default"
if [ "$n1" -eq 0 ]; then
  if grep -q "number of neighbors must be smaller than number of items" "$W/attempt1_default.log"; then
    echo "[attempt2] UMAP n_neighbors exceeded cohort size; rerunning with --clusterProvided (one flat cluster)"
    for L in $COHORT; do printf '%s\t0\n' "$L"; done > "$W/clusters.tsv"
    mkdir -p "$W/result"
    $DOCKER --name cml_extra_${PANEL}_${TOOL} -w "$W" "$IMG" Rscript /opt/ClinCNV/clinCNV.R \
      --normal "$W/normal.cov" --bed "$W/panel.bed" --out "$W/result" \
      --folderWithScript /opt/ClinCNV --numberOfThreads 8 --hg38 --clusterProvided "$W/clusters.tsv" 2>&1 | tee "$W/attempt2_clusterProvided.log"
    rc2=${PIPESTATUS[0]}
    echo "[attempt2] rc=$rc2 per-sample result files=$(find "$W/result" -name '*_cnvs.tsv' | wc -l) $(date)"
    RES="$W/result"
  fi
fi
echo "$RES" > "$W/result_dir_used.txt"
find "$RES" -name '*_cnvs.tsv' | sort
[ "$(find "$RES" -name '*_cnvs.tsv' | wc -l)" -gt 0 ] || { echo "[no result files]"; exit 3; }

python3 "$ADAPT/clincnv.py" "$RES" "$W/panel.bed" "$OUT/events" "$TARGETS"
echo "[adapter rc=$?] $(date)"
