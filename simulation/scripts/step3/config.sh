SIM_DATA=${SIM_DATA:-$HOME}
PROJ=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
SIM2=$SIM_DATA/ikzf1_sim
SIM=${SIM3:-$SIM_DATA/cdkn2a_sim}
SIM3=$SIM
BIGDIR=$SIM_DATA/ikzf1_sim_data
CRAMDIR=$BIGDIR/normals_cram
REF=$SIM2/ref/genome.fasta
R1000=$SIM2/ref/1000G/GRCh38_full_analysis_set_plus_decoy_hla.fa
DESIGN=$PROJ/design/step3
NORMALS="HG00096 HG00101 HG00103 HG00105 HG00107 HG00108 HG00109 HG00112"

IMG_BWA=quay.io/biocontainers/bwa:0.7.19--h577a1d6_0
IMG_SAMTOOLS=quay.io/biocontainers/samtools:1.21--h50ea8bc_0

mkdir -p "$SIM" "$SIM/logs" "$SIM/stats"
drun() { docker run --rm -i --log-driver none -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$SIM":"$SIM" \
  -v "$SIM2/ref":"$SIM2/ref":ro -v "$SIM_DATA/cml/ref":"$SIM_DATA/cml/ref":ro -v "$CRAMDIR":"$CRAMDIR":ro -v "$PROJ":"$PROJ" "$@"; }
