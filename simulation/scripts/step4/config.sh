SIM_DATA=${SIM_DATA:-$HOME}
PROJ=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
SIM2=$SIM_DATA/ikzf1_sim
SIM3=$SIM_DATA/cdkn2a_sim
SIM=${SIM4:-$SIM_DATA/cdkn2a_grid}
BIGDIR=$SIM_DATA/ikzf1_sim_data
TUMOUR_BAM=$SIM2/tumour/ERR2752449.markdup.bam
REF=$SIM2/ref/genome.fasta
DESIGN=$PROJ/design/step4
RES4=$PROJ/results/step4_cdkn2a_grid
BENCH=$(dirname "$PROJ")
DESIGNS="V1 V1_Twist25kb V1_Twist50kb V1_Twist100kb V2"
NORMALS="HG00096 HG00101 HG00103 HG00105 HG00107 HG00108 HG00109 HG00112"

IMG_SAMTOOLS=quay.io/biocontainers/samtools:1.21--h50ea8bc_0
IMG_MOSDEPTH=quay.io/biocontainers/mosdepth:0.3.10--h4e814b3_1
IMG_CNVKIT=target_panel_cnv_pipeline:latest
IMG_EXOMEDEPTH=review-exomedepth:test

mkdir -p "$SIM" "$SIM/logs" "$SIM/stats" "$RES4"
drun() { docker run --rm -i --log-driver none -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$SIM":"$SIM" \
  -v "$SIM2/ref":"$SIM2/ref":ro -v "$SIM2/tumour":"$SIM2/tumour":ro -v "$SIM_DATA/cml/ref":"$SIM_DATA/cml/ref":ro \
  -v "$BIGDIR/normals":"$BIGDIR/normals":ro -v "$SIM3/normals":"$SIM3/normals":ro \
  -v "$PROJ":"$PROJ" -v "$BENCH":"$BENCH":ro "$@"; }
fs() { df -BG --output=avail "$1" | tail -1 | tr -dc 0-9; }
check_disk() { [ "$(fs /)" -ge 20 ] && [ "$(fs "$SIM_DATA")" -ge 60 ] || { echo "[$(date '+%F %T')] STOP: disk below limit (WSL $(fs /) GB, F $(fs "$SIM_DATA") GB)"; return 9; }; }
