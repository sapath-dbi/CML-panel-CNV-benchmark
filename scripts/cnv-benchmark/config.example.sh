# Copy to config.sh and edit. Event files: TSV, NO header, cols = chr start end cnv cn id (1-based).
GT="/path/to/ground_truth.tsv"        # WGS truth (answer key)
BED="/path/to/capture.bed"            # assay-detectable regions (>=3 cols)
INPUT="/path/to/caller_output.tsv"    # caller calls to be scored
OUT_DIR="/path/to/results"

TEST_CNLOH="true"   # "false" => scope to gain/loss only (drops cn-LOH & LOH from BOTH sides)
TOL="50"            # breakpoint-accuracy tolerance in bp (strict <). WES-vs-WGS: maybe 2000-5000.

# ---- gene-level event-detection mode (optional) ----
RUN_GENE_LEVEL="false"                # set "true" to also run gene-level matching
TOL_EXONS="2"                         # +/- exon tolerance for partially-covered genes
GENE_BED="/path/to/refseq_canonical_hg38.bed"        # 6-col gene-span BED
# EXON_BED also drives the shared exon-reportability gate: when set, breakpoint,
# gene AND overlap all drop non-exonic (blind-spot) truth/input identically, so
# the three metric families are directly comparable.
EXON_BED="/path/to/refseq_canonical_exons_hg38.bed"  # 8-col exon BED

# ---- overlap-percentage mode (optional) ----
RUN_OVERLAP="false"                   # set "true" to also run reciprocal-overlap matching
MIN_OVERLAP="0.5"                     # overlap fraction (0..1) to call a match; 0.5 = 50% reciprocal
