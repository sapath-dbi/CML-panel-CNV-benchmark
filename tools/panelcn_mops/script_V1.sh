#!/usr/bin/env bash
TOOL=panelcn_mops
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

IMG=panelcnmops:1.0
echo "[start] $(date) tool=$TOOL panel=$PANEL image=$IMG cohort=$COHORT targets=$TARGETS"

cat > "$OUT/driver.R" <<'REOF'
suppressPackageStartupMessages({library(panelcn.mops); library(GenomicRanges)})
a <- commandArgs(TRUE)
bedf <- a[1]; bamdir <- a[2]; outdir <- a[3]; tests <- strsplit(a[4], " ")[[1]]
bams <- sort(list.files(bamdir, pattern = "\\.bam$", full.names = TRUE))
samples <- sub("\\.bam$", "", basename(bams))
cat("panelcn.mops", as.character(packageVersion("panelcn.mops")), "\ncohort:", samples, "\n")
cw <- getWindows(bedf, chr = TRUE)
cat("windows:", nrow(cw), "\n")
X <- countBamListInGRanges(countWindows = cw, bam.files = bams, read.width = 150)
colnames(elementMetadata(X)) <- samples
for (s in tests) {
  i <- match(s, samples)
  r <- runPanelcnMops(X, testiv = i, countWindows = cw)
  tab <- createResultTable(resultlist = r, XandCB = X, countWindows = cw, sampleNames = s)
  d <- as.data.frame(tab[[1]], stringsAsFactors = FALSE)
  cat(sprintf("[%s] rows=%d\n", s, nrow(d)))
  print(table(d$CN, useNA = "ifany"))
  print(table(d$lowQual, useNA = "ifany"))
  write.table(d, file.path(outdir, paste0(s, ".result.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
}
cat("done\n")
REOF

$DOCKER --name cml_extra_${PANEL}_${TOOL} -w "$OUT/raw" "$IMG" Rscript "$OUT/driver.R" "$BED" "$BAMDIR" "$OUT/raw" "$TARGETS"
rc=$?
echo "[driver rc=$rc] $(date)"
[ $rc -eq 0 ] || exit $rc

python3 "$ADAPT/panelcn_mops.py" "$OUT/raw" "$OUT/events" "$TARGETS"
echo "[adapter rc=$?] $(date)"
