#!/bin/bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); source "$HERE/config_cn.sh"
LOC=$1; ST=$2; TAG=$3; N=${ST}_$TAG; loc_params $LOC
O=$DC/$LOC/bamg/$N; rm -rf "$O"; mkdir -p "$O/in"
case $ST in
  cn1) printf "%s\t%d\t%d\tA\t1\n" $ECHR $((ESTART-1)) $EEND > "$O/in/cnv.bed" ;;
  cn3) printf "%s\t%d\t%d\tAAB\t3\n" $ECHR $((ESTART-1)) $EEND > "$O/in/cnv.bed" ;;
  *) echo "unknown state $ST"; exit 2 ;;
esac
cp "$PROJ/scripts/step6/config.cfg" "$BIN/vcf/het_phased.vcf" "$BIN/exons.bed" "$O/in/"
t0=$(date +%s); rc=0
dc -w "$O" $IMG_BAMG -config "$O/in/config.cfg" -splitbamdir "$BIN/splitbams_nodup" -cnv_bed "$O/in/cnv.bed" \
   -vcf "$O/in/het_phased.vcf" -exons "$O/in/exons.bed" -outbam "$O/$N.bam" -results "$O/res" > "$O/stdout.log" 2>&1 || rc=$?
[ -s "$O/$N.bam" ] || rc=${rc/#0/1}
( cd "$O"; md5sum "$N.bam" > md5.txt 2>/dev/null || true )
rm -rf "$O/res/tmpbams"
[ -s "$O/$N.bam.bai" ] || dc $IMG_SAMTOOLS samtools index "$O/$N.bam"
echo "[bamgineer] $LOC $N rc=$rc $(( $(date +%s) - t0 )) s $(cut -c1-12 "$O/md5.txt" 2>/dev/null)"
exit $rc
