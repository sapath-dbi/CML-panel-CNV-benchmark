#!/bin/bash
set -uo pipefail
SIM_DATA=${SIM_DATA:-$HOME}
GRP=$1; ST=$2; DES=$3; SEED=$4
export BENCH=$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)
PROJ=$BENCH/simulation
S=$PROJ/scripts/step5/bench; STEP4=$SIM_DATA/cdkn2a_grid
NORMALS="HG00096 HG00101 HG00103 HG00105 HG00107 HG00108 HG00109 HG00112"
LONG=trimmed.dedup.bqsr_sorted
DBED=$PROJ/design/step9_nocen/$DES.nocen.bed
CHK=$PROJ/results/step9_cn123/datasets_check.tsv; LOC=cdkn2a
[ "$GRP" = ikzf1 ] && { CHK=$PROJ/results/step9_cn123/datasets_check_ikzf1_bv.tsv; LOC=ikzf1; }
TU=$(awk -F'\t' -v l=$LOC -v s=$ST -v d=$DES -v n=$SEED '$1==l && $2==s && $3==d && $4==n {print $5}' "$CHK")
case "$TU" in ikzf1_sim_data/*) TU=$SIM_DATA/cn123/nocen/staged/$(echo "$TU" | sed 's#/#__#g');; *) TU=$SIM_DATA/$TU;; esac
W=$SIM_DATA/cn123/nocen_runs/$GRP/$DES/${ST}_s$SEED
[ -s "$TU" ] && [ -s "$DBED" ] || { echo "missing input: '$TU' $DBED"; exit 2; }
rm -rf "$W"; mkdir -p "$W/collect" "$W/logs"
export S5_TAG=s13cnk_${GRP}_${DES#V1_}_${ST}_s$SEED S5_REFDIR=$SIM_DATA/cml/ref CML_ROOT=$W/root CML_ENV=$SIM_DATA/cml_env
echo "$(date '+%F %T') $0 $*  tumour=$TU bed=$DBED normals=$STEP4/datasets/$DES/normals" > "$W/cmd.txt"
HONB=$W/root/honours_cell_line/bam; mkdir -p "$HONB"
ln -f "$TU" "$HONB/BV173_DNA.$LONG.bam"; ln -f "$TU.bai" "$HONB/BV173_DNA.$LONG.bam.bai"
for n in $NORMALS; do
  ln -f "$STEP4/datasets/$DES/normals/$n.bam" "$HONB/${n}_DNA.$LONG.bam"; ln -f "$STEP4/datasets/$DES/normals/$n.bam.bai" "$HONB/${n}_DNA.$LONG.bam.bai"
done
cp "$DBED" "$W/root/honours_cell_line/V1.bed"
md5sum "$HONB/BV173_DNA.$LONG.bam" | cut -c1-32 >> "$W/cmd.txt"
OUTV1=$W/root/work/rerun/V1
T0=$(date +%s); rc=0
bash "$S/run_v1.sh" cnvkit > "$W/logs/cnvkit.log" 2>&1 || rc=$?
cp "$OUTV1/cnvkit/results/BV173_DNA.$LONG.call.cns" "$OUTV1/cnvkit/BV173_DNA.$LONG.cnr" "$OUTV1/cnvkit/BV173_DNA.$LONG.cns" "$W/collect/" 2>/dev/null || [ $rc -ne 0 ] || rc=1
echo -e "cnvkit\t$rc\t$(( $(date +%s) - T0 ))" >> "$W/times.tsv"
docker run --rm --log-driver none -v "$W":/w alpine:latest sh -c "rm -rf /w/root/honours_cell_line/bam /w/root/work/rerun/V1/cnvkit/*coverage.cnn"
echo "[$(date +%T)] nocen $GRP $DES ${ST}_s$SEED cnvkit rc=$rc $(( $(date +%s) - T0 )) s; $(du -sh "$W" | cut -f1)"
exit $rc
