SIM_DATA=${SIM_DATA:-$HOME}
PROJ=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
SIM=${SIM:-$SIM_DATA/ikzf1_sim}
BIGDIR=$SIM_DATA/ikzf1_sim_data
CRAMDIR=$BIGDIR/normals_cram
TUMOUR_BAM=$SIM/tumour/ERR2752449.markdup.bam
REF=$SIM/ref/genome.fasta
THREADS=28

IMG_BWA=quay.io/biocontainers/bwa:0.7.19--h577a1d6_0
IMG_SAMTOOLS=quay.io/biocontainers/samtools:1.21--h50ea8bc_0
IMG_BCFTOOLS=quay.io/biocontainers/bcftools:1.21--h3a4d415_1
IMG_SRA=quay.io/biocontainers/sra-tools:3.2.1--h4304569_1
IMG_MOSDEPTH=quay.io/biocontainers/mosdepth:0.3.10--h4e814b3_1
IMG_WHATSHAP=quay.io/biocontainers/whatshap:2.8--py312h9b2995c_1
IMG_CNVKIT=target_panel_cnv_pipeline:latest
IMG_EXOMEDEPTH=review-exomedepth:test

TUMOUR_RUN=ERR2752449
DEL_CHROM=chr7; DEL_START_1=50344826; DEL_END_1=50395530

drun() { docker run --rm -i --log-driver none -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$SIM":"$SIM" -v "$SIM_DATA/cml/ref":"$SIM_DATA/cml/ref":ro -v "$BIGDIR":"$BIGDIR" -v "$PROJ":"$PROJ" "$@"; }
