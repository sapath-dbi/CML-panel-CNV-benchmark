#!/bin/bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); source "$HERE/config8_ikzf1.sh"
I=$LD/inputs; SB=$I/splitbams; SN=$I/splitbams_nodup; V=$I/vcf
mkdir -p "$SB" "$SN" "$V"
if [ ! -s "$SB/chr7.byname.bam" ]; then
  d8 $IMG_SAMTOOLS samtools view -b -o "$SB/chr7.bam" "$TUMOUR_BAM" "$WIN"
  d8 $IMG_SAMTOOLS samtools index "$SB/chr7.bam"
  d8 $IMG_SAMTOOLS samtools sort -n -@ 4 -o "$SB/chr7.byname.bam" "$SB/chr7.bam"
fi
if [ ! -s "$SN/chr7.byname.bam" ]; then
  d8 $IMG_SAMTOOLS samtools view -b -F 1024 -o "$SN/chr7.bam" "$SB/chr7.bam"
  d8 $IMG_SAMTOOLS samtools index "$SN/chr7.bam"
  d8 $IMG_SAMTOOLS samtools sort -n -@ 4 -o "$SN/chr7.byname.bam" "$SN/chr7.bam"
fi
printf "%s\t%d\t%d\n" $WCHR $((WSTART-1)) $WEND > "$I/exons.bed"
d8 $IMG_BCF sh -c "bcftools mpileup -f $REF -r $WIN -a AD,DP -q 20 -Q 20 -Ou $SB/chr7.bam 2> $V/mpileup.log \
  | bcftools call -m -v -V indels -Ou \
  | bcftools view -i 'GT=\"het\" && QUAL>=30 && INFO/DP>=10 && INFO/DP<=120' -m2 -M2 -Ov -o $V/het.vcf"
d8 $IMG_WH whatshap phase --reference "$REF" --ignore-read-groups -o "$V/het_phased_raw.vcf" "$V/het.vcf" "$SB/chr7.bam" > "$V/whatshap.log" 2>&1
python3 - "$V/het_phased_raw.vcf" "$V/het_phased.vcf" <<'PY'
import sys
out = open(sys.argv[2], "w")
for l in open(sys.argv[1]):
    if l.startswith("#"):
        out.write(l); continue
    f = l.rstrip("\n").split("\t")
    d = dict(zip(f[8].split(":"), f[9].split(":")))
    f[6] = "PASS"; f[8] = "GT:PS"; f[9] = d["GT"] + ":" + d.get("PS", ".")
    out.write("\t".join(f) + "\n")
PY
grep -v '^#' "$V/het_phased.vcf" | awk -v a=$ESTART -v b=$SEG1E -v c=$SEG2E -v d=$EEND -v OFS='\t' '
  { r = ($2<a || $2>d) ? "window_outside_span" : ($2<=b ? "segment1_cn1" : ($2<=c ? "segment2_cn0" : "segment3_cn1"))
    n[r]++; if ($10 ~ /\|/) p[r]++ }
  END { print "region", "het_snps", "phased", "unphased"
        split("segment1_cn1 segment2_cn0 segment3_cn1 window_outside_span", R, " ")
        for (i = 1; i <= 4; i++) print R[i], n[R[i]]+0, p[R[i]]+0, n[R[i]]-p[R[i]] }' > "$I/snp_counts.tsv"
cat "$I/snp_counts.tsv"
