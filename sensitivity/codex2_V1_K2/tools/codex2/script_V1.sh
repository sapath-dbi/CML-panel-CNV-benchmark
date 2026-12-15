#!/usr/bin/env bash
TOOL=codex2
ADAPT=$(cd "$(dirname "$0")/../../../../scripts/run/adapters" && pwd)
set -uo pipefail
ROOT=$HOME/cml
EXTRA=$ROOT/work/rerun/extra
PANEL=V1
OUT=$EXTRA/$PANEL/${TOOL}_targeted_K2trial
SEG=$(cd "$(dirname "$0")/../../../../scripts/run/pipeline" && pwd)/codex2_segment_targeted.R
BED=$ROOT/honours_cell_line/data/cell_line_data/batch1_V1/bed/V1.bed
REF=$ROOT/ref/GRCh38_masked_v2_decoy_gene.fasta
BAMDIR=$EXTRA/_bams/$PANEL
COHORT="BV173_V1 K562_V1 KCL22_V1 OM9_22_V1"
TARGETS="BV173_V1 K562_V1 KCL22_V1 OM9_22_V1"
MOUNTS="-v $SEG:$SEG:ro -v $ROOT/honours_cell_line:$ROOT/honours_cell_line:ro -v $ROOT/ref:$ROOT/ref:ro -v $EXTRA:$EXTRA"
DOCKER="docker run --rm --cpus 8 --memory 8g -u $(id -u):$(id -g) -e HOME=/tmp $MOUNTS"
mkdir -p "$OUT/raw" "$OUT/events" "$BAMDIR"
S=$ROOT/honours_cell_line/data/cell_line_data/batch1_V1/bam
for pair in BV173_V1:BV173 K562_V1:K562 KCL22_V1:KCL22 OM9_22_V1:OM9_22; do
  L=${pair%%:*}; B=${pair##*:}
  ln -sfn "$S/${B}_DNA.trimmed.dedup.bqsr_sorted.bam" "$BAMDIR/$L.bam"
  ln -sfn "$S/${B}_DNA.trimmed.dedup.bqsr_sorted.bam.bai" "$BAMDIR/$L.bam.bai"
done

IMG=review-codex2:test
echo "[start] $(date) tool=$TOOL panel=$PANEL image=$IMG cohort=$COHORT targets=$TARGETS"

cat > "$OUT/driver.R" <<'REOF'
suppressPackageStartupMessages({library(CODEX2); library(BSgenome.Hsapiens.UCSC.hg38); library(GenomeInfoDb)})
getgc <- function(ref, genome = NULL) {
  gc <- rep(NA, length(ref))
  for (chr in unique(seqnames(ref))) {
    chr.index <- which(as.matrix(seqnames(ref)) == chr)
    ref.chr <- IRanges(start = start(ref)[chr.index], end = end(ref)[chr.index])
    if (chr %in% c("X", "x", "chrX", "chrx")) chrtemp <- "X"
    else if (chr %in% c("Y", "y", "chrY", "chry")) chrtemp <- "Y"
    else chrtemp <- as.numeric(mapSeqlevels(as.character(chr), "NCBI")[1])
    chrm <- unmasked(genome[[paste("chr", chrtemp, sep = "")]])
    af <- alphabetFrequency(Views(chrm, ref.chr), baseOnly = TRUE, as.prob = TRUE)
    gc[chr.index] <- round((af[, "G"] + af[, "C"]) * 100, 2)
  }
  gc
}
a <- commandArgs(TRUE)
bedf <- a[1]; bamdir <- a[2]; outdir <- a[3]; segfile <- a[4]
bams <- sort(list.files(bamdir, pattern = "\\.bam$", full.names = TRUE))
samples <- sub("\\.bam$", "", basename(bams))
cat("CODEX2", as.character(packageVersion("CODEX2")), "\ncohort:", samples, "\n")
bambedObj <- getbambed(bamdir = bams, bedFile = bedf, sampname = samples, projectname = "extra")
ref <- bambedObj$ref
gc <- getgc(ref, genome = BSgenome.Hsapiens.UCSC.hg38)
mapp <- getmapp(ref, genome = BSgenome.Hsapiens.UCSC.hg38)
values(ref) <- cbind(values(ref), DataFrame(gc, mapp))
Y <- getcoverage(bambedObj, mapqthres = 20)$Y
saveRDS(list(Y = Y, ref = ref), file.path(outdir, "coverage.rds"))
qcObj <- qc(Y, samples, ref, cov_thresh = c(20, 4000), length_thresh = c(20, 2000), mapp_thresh = 0.9, gc_thresh = c(20, 80))
Y_qc <- qcObj$Y_qc; ref_qc <- qcObj$ref_qc; gc_qc <- ref_qc$gc; sampname_qc <- qcObj$sampname_qc
write.table(qcObj$qcmat, file.path(outdir, "qcmat.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("targets before qc:", nrow(Y), " after qc:", nrow(Y_qc), " samples after qc:", paste(sampname_qc, collapse = ","), "\n")
print(table(as.character(seqnames(ref_qc))))
Y.nonzero <- Y_qc[apply(Y_qc, 1, function(x) !any(x == 0)), , drop = FALSE]
pseudo <- apply(Y.nonzero, 1, function(x) prod(x)^(1 / length(x)))
N <- apply(apply(Y.nonzero, 2, function(x) x / pseudo), 2, median)
cat("library size factors:", paste(round(N, 3), collapse = " "), "\n")
bed <- read.table(bedf, sep = "\t", header = FALSE, stringsAsFactors = FALSE, quote = "")
key <- function(chr, s, e) paste(chr, s, e)
gmap <- setNames(bed$V4, key(bed$V1, bed$V2, bed$V3))
gmap1 <- setNames(bed$V4, key(bed$V1, bed$V2 + 1, bed$V3))
rk <- key(as.character(seqnames(ref_qc)), start(ref_qc), end(ref_qc))
gene <- ifelse(rk %in% names(gmap), gmap[rk], gmap1[rk])
cat("targets without a gene name:", sum(is.na(gene)), "\n")
gene[is.na(gene)] <- paste0("unnamed_", which(is.na(gene)))
gene <- paste(as.character(seqnames(ref_qc)), gene, sep = ":")
K <- 1:2
normObj <- normalize_null(Y_qc = Y_qc, gc_qc = gc_qc, K = K, N = N)
optK <- K[which.max(normObj$BIC)]
cat("BIC:", paste(round(normObj$BIC, 1), collapse = " "), " optK:", optK, "\n")
Yhat <- normObj$Yhat[[optK]]
source(segfile)
calls <- list(); st <- list()
for (g in unique(gene)) {
  gi <- which(gene == g)
  r <- tryCatch(segment_targeted(Y_qc[gi, , drop = FALSE], Yhat[gi, , drop = FALSE], sampname_qc, ref_qc[gi], sub("^[^:]*:", "", g), lmax = length(gi), mode = "fraction"),
                error = function(e) structure(conditionMessage(e), class = "failed"))
  if (inherits(r, "failed")) {
    st[[g]] <- data.frame(gene = g, targets = length(gi), ncalls = NA, error = gsub("\\s+", " ", r))
  } else {
    st[[g]] <- data.frame(gene = g, targets = length(gi), ncalls = nrow(r), error = "")
    if (nrow(r) > 0) calls[[g]] <- as.data.frame(r, stringsAsFactors = FALSE)
  }
}
status <- do.call(rbind, st)
write.table(status, file.path(outdir, "gene_status.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("genes:", nrow(status), " failed:", sum(status$error != ""), "\n")
res <- if (length(calls)) do.call(rbind, calls) else data.frame(sample_name = character(), chr = character(), gene = character(), cnv = character(), st_bp = numeric(), ed_bp = numeric(), length_kb = numeric(), st_exon = numeric(), ed_exon = numeric(), raw_cov = numeric(), norm_cov = numeric(), copy_no = numeric(), lratio = numeric(), mBIC = numeric())
write.table(res, file.path(outdir, "codex2_calls_unfiltered.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cn <- as.numeric(res$copy_no)
res <- res[cn <= 1.7 | cn >= 2.3, , drop = FALSE]
write.table(res, file.path(outdir, "codex2_calls_all.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("calls before copy-number filter:", length(cn), " after:", nrow(res), "\n")
cat("total calls:", nrow(res), "\n")
if (nrow(res)) print(table(res$sample_name, res$cnv))
cat("done\n")
REOF

$DOCKER --name cml_extra_${PANEL}_${TOOL}_targeted -w "$OUT/raw" "$IMG" Rscript "$OUT/driver.R" "$BED" "$BAMDIR" "$OUT/raw" "$SEG"
rc=$?
echo "[driver rc=$rc] $(date)"
[ $rc -eq 0 ] || exit $rc

python3 "$ADAPT/codex2_targeted.py" "$OUT/raw/codex2_calls_all.tsv" "$OUT/events" "$TARGETS"
echo "[adapter rc=$?] $(date)"
