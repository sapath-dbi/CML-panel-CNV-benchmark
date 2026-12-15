#!/bin/bash
set -euo pipefail
SIM_DATA=${SIM_DATA:-$HOME}
PROJ=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd); BENCH=$(dirname "$PROJ")
EX=$BENCH/scripts/run/pipeline/delly_human.hg38.excl.tsv
O=$PROJ/design/step9_nocen; mkdir -p $O; RG=$O/nocen_excl_regions.bed
awk -F'\t' -v OFS='\t' '$4=="centromere"||$4=="heterochromatin"||$4=="hetrochromatin" {s=$2-5000000; if(s<0)s=0; print $1,s,$3+5000000,$4}' $EX | sort -k1,1V -k2,2n > $RG
BT=$PROJ/results/step9_cn123/nocen_beds.tsv
echo -e "design\tsource_bed\tn_targets\tn_panel\tn_backbone\tremoved_panel\tremoved_backbone\tkept_targets\tnocen_bed\tmd5" > $BT
for d in V1 V1_Twist25kb V1_Twist50kb V1_Twist100kb; do
  src=$PROJ/design/step4/$d.bed; [ $d = V1 ] && src=$BENCH/truth/panels/V1.bed
  out=$O/$d.nocen.bed
  awk -F'\t' -v OFS='\t' 'NR==FNR{c[NR]=$1; s[NR]=$2; e[NR]=$3; n=NR; next}
    {hit=0; for(i=1;i<=n;i++) if(c[i]==$1 && $2<e[i] && $3>s[i]){hit=1; break}
     bb=($4~/^BB_/); if(hit){ if(bb) rb++; else rp++ } else print > "/dev/stderr"; if(bb) nb++; else np++}
    END{printf "%d\t%d\t%d\t%d\t%d", np+nb, np, nb, rp, rb > "/dev/stdout"}' $RG $src 2> $out > $O/.counts
  echo -e "$d\t${src#$BENCH/}\t$(cat $O/.counts)\t$(wc -l < $out)\t${out#$BENCH/}\t$(md5sum < $out | cut -c1-32)" >> $BT
done
rm -f $O/.counts
for ev in "cdkn2a chr9 21861593 22007658" "ikzf1 chr7 50275254 50395530"; do set -- $ev
  echo "$1 $2:$3-$4 overlapping regions: $(awk -F'\t' -v c=$2 -v a=$3 -v b=$4 '$1==c && $2<b && $3>=a' $RG | wc -l); nearest on $2: $(awk -F'\t' -v c=$2 '$1==c' $RG | tr '\t' ':' | tr '\n' ' ')"
done
S=$SIM_DATA/cn123/nocen/staged; mkdir -p $S
awk -F'\t' 'NR>1 && $5 ~ /^ikzf1_sim_data\// {print $5}' $PROJ/results/step9_cn123/datasets_check.tsv | sort -u | while read -r f; do
  o=$S/$(echo "$f" | sed 's#/#__#g')
  [ -s "$o.bai" ] || { cp "$SIM_DATA/$f" "$o.tmp" && mv "$o.tmp" "$o" && cp "$SIM_DATA/$f.bai" "$o.bai"; }
done
echo "staged: $(ls $S/*.bam | wc -l) BAMs, $(du -sh $S | cut -f1)"
column -t $BT | cut -c1-220
