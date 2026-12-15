SIM_DATA=${SIM_DATA:-$HOME}
export SIM4=$SIM_DATA/ikzf1_sim_data/bamgineer_panel1
source "$(dirname "${BASH_SOURCE[0]}")/../step4/config.sh"
D7=$SIM4
RES7=$PROJ/results/step7_bamgineer_panel1
S7=$PROJ/scripts/step7
B6=$SIM_DATA/bamgineer_trial
STEP4=$SIM_DATA/cdkn2a_grid
WCHR=chr9; WSTART=20842000; WEND=23215000
IMG_BAMG=bamgineer:5cb12db
d7() { docker run --rm -i --log-driver none -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$D7":"$D7" -v "$B6":"$B6":ro \
  -v "$SIM2/ref":"$SIM2/ref":ro -v "$SIM_DATA/cml/ref":"$SIM_DATA/cml/ref":ro -v "$STEP4":"$STEP4":ro -v "$PROJ":"$PROJ" "$@"; }
check_disk7() { [ "$(fs /)" -ge 20 ] && [ "$(fs "$SIM_DATA")" -ge 60 ] || { echo "[$(date '+%F %T')] STOP: disk below limit (WSL $(fs /) GB, F $(fs "$SIM_DATA") GB)"; return 9; }; }
