#!/bin/bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); source "$HERE/config8_ikzf1.sh"
EV=$1; TAG=$2; N=${EV}_$TAG; I=$LD/inputs
O=$LD/bamg/$N; rm -rf "$O"; mkdir -p "$O/in"
case $EV in
  del)  printf "%s\t%d\t%d\tA\t1\n%s\t%d\t%d\t-\t0\n%s\t%d\t%d\tA\t1\n" $ECHR $((ESTART-1)) $SEG1E $ECHR $SEG1E $SEG2E \
          $ECHR $SEG2E $EEND > "$O/in/cnv.bed" ;;
  gain) printf "%s\t%d\t%d\tAAB\t3\n" $ECHR $((ESTART-1)) $EEND > "$O/in/cnv.bed" ;;
  *) echo "unknown event $EV"; exit 2 ;;
esac
cp "$PROJ/scripts/step6/config.cfg" "$I/vcf/het_phased.vcf" "$I/exons.bed" "$O/in/"
t0=$(date +%s); rc=0
d8 -w "$O" $IMG_BAMG -config "$O/in/config.cfg" -splitbamdir "$I/splitbams_nodup" -cnv_bed "$O/in/cnv.bed" \
   -vcf "$O/in/het_phased.vcf" -exons "$O/in/exons.bed" -outbam "$O/$N.bam" -results "$O/res" > "$O/stdout.log" 2>&1 || rc=$?
[ -s "$O/$N.bam" ] || rc=${rc/#0/1}
( cd "$O"; md5sum "$N.bam" > md5.txt 2>/dev/null || true )
rm -rf "$O/res/tmpbams"
echo "[bamgineer] $N rc=$rc $(( $(date +%s) - t0 )) s $(cut -c1-12 "$O/md5.txt" 2>/dev/null)"
exit $rc
