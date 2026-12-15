SIM_DATA=${SIM_DATA:-$HOME}
D9=$SIM_DATA/single_chrom
export SIM4=$D9
source "$(dirname "${BASH_SOURCE[0]}")/../step4/config.sh"
D8=$SIM_DATA/ikzf1_sim_data/backbone_9callers; LD=$D9/ikzf1
D7=$SIM_DATA/ikzf1_sim_data/bamgineer_panel1
S8=$PROJ/scripts/step8
STEP4=$SIM_DATA/cdkn2a_grid
WCHR=chr7; WSTART=49180000; WEND=51560000; WIN=$WCHR:$WSTART-$WEND
ECHR=chr7; ESTART=50275254; EEND=50395530
SEG1E=50344825; SEG2E=50372481
IK_DESIGNS="V1 V1_Twist25kb V1_Twist50kb V1_Twist100kb"
IMG_BAMG=bamgineer:5cb12db
IMG_BCF=quay.io/biocontainers/bcftools:1.21--h3a4d415_1
IMG_WH=quay.io/biocontainers/whatshap:2.8--py312h9b2995c_1
d8() { docker run --rm -i --log-driver none -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$D9":"$D9" -v "$D8":"$D8":ro -v "$D7":"$D7":ro \
  -v "$SIM2/ref":"$SIM2/ref":ro -v "$SIM2/tumour":"$SIM2/tumour":ro -v "$SIM_DATA/cml/ref":"$SIM_DATA/cml/ref":ro \
  -v "$STEP4":"$STEP4":ro -v "$PROJ":"$PROJ" "$@"; }
check_disk8() { [ "$(fs /)" -ge 20 ] && [ "$(fs "$SIM_DATA")" -ge 60 ] || { echo "[$(date '+%F %T')] STOP: disk below limit (WSL $(fs /) GB, F $(fs "$SIM_DATA") GB)"; return 9; }; }
