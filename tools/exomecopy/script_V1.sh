#!/usr/bin/env bash
TOOL=exomecopy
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

IMG=review-exomecopy:test
echo "[start] $(date) tool=$TOOL panel=$PANEL image=$IMG cohort=$COHORT targets=$TARGETS"

cat > "$OUT/driver.R" <<'REOF'
suppressPackageStartupMessages({library(exomeCopy); library(GenomicRanges); library(Rsamtools)})
a <- commandArgs(TRUE)
bedf <- a[1]; bamdir <- a[2]; fasta <- a[3]; outdir <- a[4]; tests <- strsplit(a[5], " ")[[1]]
XY <- c("BV173_V1")
bams <- sort(list.files(bamdir, pattern = "\\.bam$", full.names = TRUE))
samples <- sub("\\.bam$", "", basename(bams))
cat("exomeCopy", as.character(packageVersion("exomeCopy")), "\ncohort:", samples, "\n")
td <- read.delim(bedf, header = FALSE, stringsAsFactors = FALSE)
target <- GRanges(seqnames = td[, 1], IRanges(start = td[, 2] + 1, end = td[, 3]))
target.sub <- subdivideGRanges(target)
cat("targets:", length(target), " windows:", length(target.sub), "\n")
counts <- target.sub
for (i in seq_along(bams)) {
  mcols(counts)[[samples[i]]] <- countBamInGRanges(bams[i], target.sub)
  cat(sprintf("[%s] reads in windows = %.0f\n", samples[i], sum(mcols(counts)[[samples[i]]])))
}
counts$GC <- getGCcontent(target.sub, fasta)
counts$GC.sq <- counts$GC^2
counts$twidth <- width(counts)
saveRDS(counts, file.path(outdir, "counts.rds"))
for (s in tests) {
  others <- setdiff(samples, s)
  g <- counts
  g$bg <- generateBackground(others, g, median)
  g$log.bg <- log(g$bg + 0.1)
  g <- g[g$bg > 0 & !is.na(g$GC), ]
  cat(sprintf("[%s] windows after bg>0: %d\n", s, length(g)))
  res <- list()
  for (chr in seqlevels(target.sub)) {
    isXY <- s %in% XY
    if (chr == "chrY" && !isXY) {
      cat(sprintf("  [%s %s] not fitted: XX donor, no valid expected copy number\n", s, chr)); next
    }
    d <- if (isXY && chr %in% c("chrX", "chrY")) 1 else 2
    gc1 <- g[seqnames(g) == chr]
    fit <- tryCatch(withCallingHandlers(
      exomeCopy(gc1, sample.name = s, X.names = c("log.bg", "GC", "GC.sq", "twidth"), S = 0:4, d = d),
      warning = function(w) { cat(sprintf("  [%s %s] warning: %s\n", s, chr, conditionMessage(w))); invokeRestart("muffleWarning") }),
      error = function(e) { cat(sprintf("  [%s %s] FIT ERROR: %s\n", s, chr, conditionMessage(e))); NULL })
    if (is.null(fit)) { cat(sprintf("  [%s %s] no fit\n", s, chr)); next }
    cs <- copyCountSegments(fit)
    res[[chr]] <- data.frame(chr = as.character(seqnames(cs)), start = start(cs), end = end(cs),
                             copy.count = cs$copy.count, d = d, log.odds = cs$log.odds,
                             nranges = cs$nranges, targeted.bp = cs$targeted.bp, stringsAsFactors = FALSE)
    cat(sprintf("  [%s %s] d=%d windows=%d segments=%d nonnormal=%d\n", s, chr, d, length(gc1), length(cs), sum(cs$copy.count != d)))
  }
  seg <- do.call(rbind, res)
  write.table(seg, file.path(outdir, paste0(s, ".segments.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
}
cat("done\n")
REOF

$DOCKER --name cml_extra_${PANEL}_${TOOL} -w "$OUT/raw" "$IMG" Rscript "$OUT/driver.R" "$BED" "$BAMDIR" "$REF" "$OUT/raw" "$TARGETS"
rc=$?
echo "[driver rc=$rc] $(date)"
[ $rc -eq 0 ] || exit $rc

python3 "$ADAPT/exomecopy.py" "$OUT/raw" "$OUT/events" "$TARGETS" "$BED" "BV173_V1"
echo "[adapter rc=$?] $(date)"
