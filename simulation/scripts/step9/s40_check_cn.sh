#!/bin/bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); source "$HERE/config_cn.sh"
SEEDS=${*:-1 2 3 4 5 6 7 8 9 10}
mkdir -p "$RESC"; OUTF=$RESC/datasets_check.tsv
echo -e "locus\tstate\tdesign\tseed\tbam\tmd5\trecords\tpanel_targets_in_interval\tbackbone_targets_in_interval\tdepth_ratio_interval\tdepth_ratio_left_flank_1Mb\tdepth_ratio_right_flank_1Mb\tsource" > "$OUTF"
bam_of() {
  local loc=$1 st=$2 d=$3 s=$4
  case $st in
    cn2) echo "$STEP4/datasets/$d/tumour/s${s}_p000.bam reused_step4_no_event" ;;
    cn1) echo "$DC/$loc/datasets/$d/cn1_s$s.bam new" ;;
    cn3) if [ $loc = cdkn2a ] && [ $d = V1 ]; then echo "$D7/datasets/V1/tumour/gain_s$s.bam reused_step7"
         elif [ $loc = cdkn2a ] && [ $s = 1 ]; then echo "$D8/datasets/$d/tumour/gain_s1.bam reused_step8"
         else echo "$DC/$loc/datasets/$d/cn3_s$s.bam new"; fi ;;
  esac; }
for loc in cdkn2a ikzf1; do
  loc_params $loc
  R=$DC/$loc/check_regions.bed
  printf "%s\t%d\t%d\n%s\t%d\t%d\n%s\t%d\t%d\n" $ECHR $((ESTART-1)) $EEND $ECHR $((ESTART-1000001)) $((ESTART-1)) $ECHR $EEND $((EEND+1000000)) > "$R"
  for d in $DES4; do
    bed=$PROJ/design/step4/$d.bed
    np=$(awk -v c=$ECHR -v a=$ESTART -v b=$EEND '$1==c && $2+1<=b && $3>=a && $4!~/^BB_/' "$bed" | wc -l)
    nb=$(awk -v c=$ECHR -v a=$ESTART -v b=$EEND '$1==c && $2+1<=b && $3>=a && $4~/^BB_/' "$bed" | wc -l)
    for s in $SEEDS; do
      ref=$(bam_of $loc cn2 $d $s | cut -d' ' -f1)
      rc=$(dc $IMG_SAMTOOLS samtools bedcov "$R" "$ref" | cut -f4 | tr '\n' ' ')
      for st in cn1 cn2 cn3; do
        read -r b src <<< "$(bam_of $loc $st $d $s)"
        if [ ! -s "$b" ]; then echo -e "$loc\t$st\t$d\t$s\t${b#$SIM_DATA/}\tMISSING" >> "$OUTF"; continue; fi
        bc=$(dc $IMG_SAMTOOLS samtools bedcov "$R" "$b" | cut -f4 | tr '\n' ' ')
        ratios=$(awk -v x="$bc" -v y="$rc" 'BEGIN{n=split(x,a," "); split(y,r," "); for(i=1;i<=n;i++) printf "%s%.3f", (i>1?"\t":""), (r[i]>0? a[i]/r[i] : -1)}')
        nrec=$(dc $IMG_SAMTOOLS samtools idxstats "$b" | awk '{m+=$3+$4} END{print m}')
        m=$(md5sum < "$b" | cut -c1-32)
        echo -e "$loc\t$st\t$d\t$s\t${b#$SIM_DATA/}\t$m\t$nrec\t$np\t$nb\t$ratios\t$src" >> "$OUTF"
      done
    done
  done
done
echo "[check] $(($(wc -l < "$OUTF")-1)) rows -> $OUTF"
