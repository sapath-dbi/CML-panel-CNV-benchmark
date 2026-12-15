#!/usr/bin/env bash
TOOL=savvycnv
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

IMG=savvycnv:1.0
W=$OUT/raw
echo "[start] $(date) tool=$TOOL panel=$PANEL image=$IMG cohort=$COHORT targets=$TARGETS"
N=$(echo $COHORT | wc -w)

export DOCKER IMG W BAMDIR PANEL TOOL
printf '%s\n' $COHORT | xargs -P 4 -I{} bash -c '$DOCKER --name cml_extra_${PANEL}_${TOOL}_bin_{} -w "$W" "$IMG" java -XX:ParallelGCThreads=1 -XX:ConcGCThreads=1 -Xmx1g CoverageBinner -s {} "$BAMDIR/{}.bam" > "$W/{}.coverageBinner"; echo "[bin {} rc=$?] $(date)"'
ls -la "$W"/*.coverageBinner
BINS=""; for L in $COHORT; do BINS="$BINS $W/$L.coverageBinner"; done

$DOCKER --name cml_extra_${PANEL}_${TOOL} -w "$W" "$IMG" java -XX:ParallelGCThreads=2 -XX:ConcGCThreads=2 -Xmx7g SavvyCNV -d 400 -headers $BINS > "$W/attempt1_default.tsv" 2> "$W/attempt1_default.log"
rc=$?
echo "[attempt1 -sv 5 (default)] rc=$rc $(date)"; tail -5 "$W/attempt1_default.log"

if [ $rc -ne 0 ] && grep -q "singular vectors being removed" "$W/attempt1_default.log"; then
  SV=$((N-1))
  echo "[attempt2] hard stop because -sv 5 >= n=$N; rerunning with -sv $SV (n-1). Nothing else changed."
  $DOCKER --name cml_extra_${PANEL}_${TOOL} -w "$W" "$IMG" java -XX:ParallelGCThreads=2 -XX:ConcGCThreads=2 -Xmx7g SavvyCNV -d 400 -sv $SV -headers $BINS > "$W/cnv_list.tsv" 2> "$W/savvy.log"
  rc=$?
  echo "[attempt2 -sv $SV] rc=$rc $(date)"; grep -nE "singular vectors|Exception|Cannot" "$W/savvy.log" | head; tail -$((N+3)) "$W/savvy.log"
else
  cp "$W/attempt1_default.tsv" "$W/cnv_list.tsv"
fi
[ $rc -eq 0 ] || exit $rc

python3 "$ADAPT/savvycnv.py" "$W/cnv_list.tsv" "$OUT/events" "$TARGETS"
echo "[adapter rc=$?] $(date)"
