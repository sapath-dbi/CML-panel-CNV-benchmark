#!/usr/bin/env bash
TOOL=exomedepth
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

IMG=review-exomedepth:test
echo "[start] $(date) tool=$TOOL panel=$PANEL image=$IMG cohort=$COHORT targets=$TARGETS"

cat > "$OUT/driver.R" <<'REOF'
suppressPackageStartupMessages(library(ExomeDepth))
a <- commandArgs(TRUE)
bedf <- a[1]; bamdir <- a[2]; outdir <- a[3]; tests <- strsplit(a[4], " ")[[1]]
bams <- sort(list.files(bamdir, pattern = "\\.bam$", full.names = TRUE))
samples <- sub("\\.bam$", "", basename(bams))
cat("ExomeDepth", as.character(packageVersion("ExomeDepth")), "\ncohort:", samples, "\n")
bed <- read.delim(bedf, header = FALSE, stringsAsFactors = FALSE)[, 1:4]
counts <- getBamCounts(bed.frame = bed, bam.files = bams, include.chr = FALSE)
write.table(counts, file.path(outdir, "counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
for (s in tests) {
  test <- counts[[paste0(s, ".bam")]]
  pool <- as.matrix(counts[, paste0(setdiff(samples, s), ".bam"), drop = FALSE])
  ch <- select.reference.set(test.counts = test, reference.counts = pool,
                             bin.length = (counts$end - counts$start) / 1000)
  cat(sprintf("[%s] reference set = %s\n", s, paste(ch$reference.choice, collapse = ",")))
  print(ch$summary.stats)
  ref <- apply(pool[, ch$reference.choice, drop = FALSE], 1, sum)
  ed <- new("ExomeDepth", test = test, reference = ref, formula = "cbind(test, reference) ~ 1")
  ed <- CallCNVs(x = ed, transition.probability = 1e-4, chromosome = counts$chromosome,
                 start = counts$start, end = counts$end, name = counts$exon)
  cl <- ed@CNV.calls
  cat(sprintf("[%s] calls: %d\n", s, nrow(cl)))
  write.table(cl, file.path(outdir, paste0(s, ".calls.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
}
cat("done\n")
REOF

$DOCKER --name cml_extra_${PANEL}_${TOOL} -w "$OUT/raw" "$IMG" Rscript "$OUT/driver.R" "$BED" "$BAMDIR" "$OUT/raw" "$TARGETS"
rc=$?
echo "[driver rc=$rc] $(date)"
[ $rc -eq 0 ] || exit $rc

python3 "$ADAPT/exomedepth.py" "$OUT/raw" "$OUT/events" "$TARGETS"
echo "[adapter rc=$?] $(date)"
