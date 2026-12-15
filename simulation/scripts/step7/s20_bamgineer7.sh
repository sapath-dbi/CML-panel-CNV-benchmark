#!/bin/bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); source "$HERE/config7.sh"
EV=$1; SEED=$2; N=${EV}_s$SEED
O=$D7/bamg/$N; rm -rf "$O"; mkdir -p "$O/in"
case $EV in
  del)  printf "chr9\t21861592\t21973248\tA\t1\nchr9\t21973248\t22007658\t-\t0\n" > "$O/in/cnv.bed" ;;
  gain) printf "chr9\t21861592\t22007658\tAAB\t3\n" > "$O/in/cnv.bed" ;;
  *) echo "unknown event $EV"; exit 2 ;;
esac
cp "$PROJ/scripts/step6/config.cfg" "$B6/vcf/het_phased.vcf" "$B6/exons.bed" "$O/in/"
t0=$(date +%s); rc=0
d7 -w "$O" $IMG_BAMG -config "$O/in/config.cfg" -splitbamdir "$B6/splitbams_nodup" -cnv_bed "$O/in/cnv.bed" \
   -vcf "$O/in/het_phased.vcf" -exons "$O/in/exons.bed" -outbam "$O/$N.bam" -results "$O/res" > "$O/stdout.log" 2>&1 || rc=$?
[ -s "$O/$N.bam" ] || rc=${rc/#0/1}
( cd "$O"; md5sum "$N.bam" > md5.txt 2>/dev/null || true )
rm -rf "$O/res/tmpbams"
echo "[bamgineer] $N rc=$rc $(( $(date +%s) - t0 )) s $(cut -c1-12 "$O/md5.txt" 2>/dev/null)"
exit $rc
