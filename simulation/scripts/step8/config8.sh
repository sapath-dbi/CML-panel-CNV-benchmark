SIM_DATA=${SIM_DATA:-$HOME}
export SIM4=$SIM_DATA/ikzf1_sim_data/backbone_9callers
source "$(dirname "${BASH_SOURCE[0]}")/../step4/config.sh"
D8=$SIM4
D7=$SIM_DATA/ikzf1_sim_data/bamgineer_panel1
RES8=$PROJ/results/step8_backbone_9callers
S8=$PROJ/scripts/step8
STEP4=$SIM_DATA/cdkn2a_grid
WCHR=chr9; WSTART=20842000; WEND=23215000
BB_DESIGNS="V1_Twist25kb V1_Twist50kb V1_Twist100kb"
d8() { docker run --rm -i --log-driver none -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$D8":"$D8" -v "$D7":"$D7":ro \
  -v "$SIM2/ref":"$SIM2/ref":ro -v "$SIM_DATA/cml/ref":"$SIM_DATA/cml/ref":ro -v "$STEP4":"$STEP4":ro -v "$PROJ":"$PROJ" "$@"; }
check_disk8() { [ "$(fs /)" -ge 20 ] && [ "$(fs "$SIM_DATA")" -ge 60 ] || { echo "[$(date '+%F %T')] STOP: disk below limit (WSL $(fs /) GB, F $(fs "$SIM_DATA") GB)"; return 9; }; }
