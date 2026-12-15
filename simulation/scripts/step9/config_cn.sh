SIM_DATA=${SIM_DATA:-$HOME}
DC=$SIM_DATA/cn123
export SIM4=$DC
source "$(dirname "${BASH_SOURCE[0]}")/../step4/config.sh"
D7=$SIM_DATA/ikzf1_sim_data/bamgineer_panel1
D8=$SIM_DATA/ikzf1_sim_data/backbone_9callers
B6=$SIM_DATA/bamgineer_trial
BI=$SIM_DATA/single_chrom/ikzf1/inputs
STEP4=$SIM_DATA/cdkn2a_grid
SC9=$PROJ/scripts/step9
RESC=$PROJ/results/step9_cn123
IMG_BAMG=bamgineer:5cb12db
DES4="V1 V1_Twist25kb V1_Twist50kb V1_Twist100kb"
loc_params() { case $1 in
  cdkn2a) WCHR=chr9; WSTART=20842000; WEND=23215000; ECHR=chr9; ESTART=21861593; EEND=22007658; BIN=$B6 ;;
  ikzf1)  WCHR=chr7; WSTART=49180000; WEND=51560000; ECHR=chr7; ESTART=50344826; EEND=50395530; BIN=$BI ;;
  ikzf1bv) WCHR=chr7; WSTART=49180000; WEND=51560000; ECHR=chr7; ESTART=50275254; EEND=50395530; BIN=$BI ;;
  *) echo "unknown locus $1" >&2; return 2 ;; esac; }
dc() { docker run --rm -i --log-driver none -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$DC":"$DC" -v "$D7":"$D7":ro -v "$D8":"$D8":ro \
  -v "$B6":"$B6":ro -v "$SIM_DATA/single_chrom":"$SIM_DATA/single_chrom":ro -v "$SIM2/ref":"$SIM2/ref":ro -v "$SIM_DATA/cml/ref":"$SIM_DATA/cml/ref":ro \
  -v "$STEP4":"$STEP4":ro -v "$PROJ":"$PROJ" "$@"; }
check_disk_cn() { [ "$(fs /)" -ge 20 ] && [ "$(fs "$SIM_DATA")" -ge 60 ] || { echo "[$(date '+%F %T')] STOP: disk below limit (WSL $(fs /) GB, F $(fs "$SIM_DATA") GB)"; return 9; }; }
