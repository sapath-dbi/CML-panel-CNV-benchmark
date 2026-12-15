#!/bin/bash
set -euo pipefail
ROOT=${CML_ROOT:?CML_ROOT must name the run folder}
HON=$ROOT/honours_cell_line
ENVDIR=${CML_ENV:-$HOME/cml_env}
OUT=$ROOT/work/rerun/V1
STEP=${1:-}
mkdir -p "$OUT" "$ENVDIR"
PIPE=target_panel_cnv_pipeline:latest
DECON=decon:1.1
B=/hon/data/cell_line_data/batch1_V1/bam
BED=/hon/data/cell_line_data/batch1_V1/bed/V1.bed
REF=/ref/GRCh38_masked_v2_decoy_gene.fasta
SNP=/hon/scripts_pipeline/pipeline/dbSNP151.hg38-commonSNP_minFreq5Perc_with_CHR.vcf
SCR=/scr
PIPEDIR=$(cd "$(dirname "$0")/pipeline" && pwd)
run() { docker run --rm ${CML_DOCKER_LIMITS:-} --name "cml_v1_$STEP" -v "$HON":/hon:ro -v "$PIPEDIR":/scr:ro -v "$OUT":/out -v "$ROOT/ref":/ref:ro -v "$ENVDIR":/env "$@"; }
INIT='source /opt/conda/etc/profile.d/conda.sh; conda activate base; export PATH=/workspace/FREEC-11.6/src:$PATH; set -euo pipefail'

case "$1" in
cnvkit)
  mkdir -p "$OUT/cnvkit"
  run -w /out/cnvkit "$PIPE" bash -c "source /opt/conda/etc/profile.d/conda.sh; conda activate py37_env; set -euo pipefail
    cnvkit.py version
    cnvkit.py autobin $B/*.bam -t $BED -m amplicon
    mkdir -p flatref results
    cnvkit.py reference -o flatref/FlatReference.cnn -f $REF -t V1.target.bed -a V1.antitarget.bed
    for bam in $B/*.bam; do
      p=\$(basename \$bam .bam)
      cnvkit.py coverage \$bam V1.target.bed -o \$p.targetcoverage.cnn
      cnvkit.py coverage \$bam V1.antitarget.bed -o \$p.antitargetcoverage.cnn
      cnvkit.py fix \$p.targetcoverage.cnn \$p.antitargetcoverage.cnn flatref/FlatReference.cnn -o \$p.cnr
      cnvkit.py segment \$p.cnr -o \$p.cns
      cnvkit.py call \$p.cns -o results/\$p.call.cns
    done"
  ;;
freec)
  mkdir -p "$OUT/control_freec"
  run -w /out/control_freec "$PIPE" bash -c "$INIT
    mkdir -p chr results
    : > chrlen.bed
    n=0
    for c in \$(awk '{print \$1}' $BED | sort | uniq); do
      n=\$((n+1))
      len=\$(awk -v chr=\$c '\$1==chr {print \$2}' $REF.fai)
      printf '%s\t%s\t%s\n' \$n \$c \$len >> chrlen.bed
      samtools faidx $REF \$c > chr/\$c.fasta
    done
    for pair in BV173_DNA:XY K562_DNA:XX KCL22_DNA:XX OM9_22_DNA:XX; do
      lib=\${pair%%:*}; sex=\${pair##*:}
      bam=\$(ls $B/\$lib*.bam)
      p=\$(basename \$bam .bam)
      mkdir -p results/\$p
      cat > \$p.config <<EOF
[general]

chrLenFile = /out/control_freec/chrlen.bed
BedGraphOutput = TRUE
degree = 4
forceGCcontentNormalization = 1
intercept = 1
minCNAlength = 3
maxThreads = 8
noisyData = TRUE
outputDir = /out/control_freec/results/\$p
ploidy = 2,3,4
printNA = FALSE
readCountThreshold = 100
sex = \$sex
window = 0
breakPointThreshold = 0.8
chrFiles = /out/control_freec/chr

[sample]

mateFile = \$bam
inputFormat = BAM
mateOrientation = FR

[BAF]

makePileup = $SNP
SNPfile = $SNP
fastaFile = $REF

[target]

captureRegions = $BED
EOF
      freec -conf \$p.config
    done"
  ;;
cnvz_depth)
  mkdir -p "$OUT/cnv_z"
  cp "$(dirname "$0")/../docker/Project.toml" "$(dirname "$0")/../docker/Manifest.toml" "$OUT/cnv_z/"
  run -w /out/cnv_z -e JULIA_DEPOT_PATH=/env/julia_depot -e JULIA_PROJECT=/out/cnv_z "$PIPE" bash -c "$INIT
    julia --version
    julia -e 'import Pkg; Pkg.instantiate()'
    cp $SCR/CNV-Z.jl $SCR/header.txt .
    cp $BED hglft_ICR96target.bed
    ids=
    for bam in $B/*.bam; do
      id=\$(basename \$bam .bam)
      ln -sfn \$bam \$id.sorted.bam
      ids=\"\$ids \$id\"
    done
    julia -t 8 CNV-Z.jl \$ids > cnvz_depth.log 2>&1
    for id in \$ids; do mv Fx-\$id.csv Fx-mdepth-\$id.h.csv; done"
  ;;
cnvz_default)
  mkdir -p "$OUT/cnv_z/default_filter"
  run -w /out/cnv_z -e JULIA_DEPOT_PATH=/env/julia_depot "$PIPE" bash -c "$INIT
    julia -t 8 $SCR/cnvz_default_filter.jl $BED /out/cnv_z /out/cnv_z/default_filter > cnvz_default_filter.log 2>&1"
  ;;
decon)
  mkdir -p "$OUT/decon/plot"
  run -w /out/decon "$DECON" bash -c "export PATH=/opt/conda/envs/decon/bin:\$PATH; set -euo pipefail
    R --version | head -1
    Rscript $SCR/decon_step1.R --bams $B --bed $BED --fasta $REF --out /out/decon/output
    Rscript $SCR/decon_step2.R --RData /out/decon/output.RData --out /out/decon/decon --plot None --plotFolder /out/decon/plot"
  ;;
*) echo "unknown step: $1" >&2; exit 2 ;;
esac
