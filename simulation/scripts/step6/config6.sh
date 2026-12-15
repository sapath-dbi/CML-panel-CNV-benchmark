SIM_DATA=${SIM_DATA:-$HOME}
export SIM4=$SIM_DATA/bamgineer_trial
source "$(dirname "${BASH_SOURCE[0]}")/../step4/config.sh"
B6=$SIM4
RES6=$PROJ/results/step6_bamgineer_trial
S6=$PROJ/scripts/step6
WCHR=chr9; WSTART=20842000; WEND=23215000
WIN=$WCHR:$WSTART-$WEND
IMG_BAMG=bamgineer:5cb12db
IMG_BCF=quay.io/biocontainers/bcftools:1.21--h3a4d415_1
IMG_WH=quay.io/biocontainers/whatshap:2.8--py312h9b2995c_1
STEP4=$SIM_DATA/cdkn2a_grid
d6() { docker run --rm -i --log-driver none -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$B6":"$B6" -v "$SIM2/ref":"$SIM2/ref":ro -v "$SIM_DATA/cml/ref":"$SIM_DATA/cml/ref":ro \
  -v "$SIM2/tumour":"$SIM2/tumour":ro -v "$STEP4":"$STEP4":ro -v "$PROJ":"$PROJ" "$@"; }
