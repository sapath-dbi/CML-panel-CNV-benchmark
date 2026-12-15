#!/bin/bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); source "$HERE/config6.sh"
mkdir -p "$B6/splitbams" "$B6/vcf" "$B6/logs"
SB=$B6/splitbams
if [ ! -s "$SB/chr9.byname.bam" ]; then
  d6 $IMG_SAMTOOLS samtools view -b -o "$SB/chr9.bam" "$TUMOUR_BAM" "$WIN"
  d6 $IMG_SAMTOOLS samtools index "$SB/chr9.bam"
  d6 $IMG_SAMTOOLS samtools sort -n -@ 4 -o "$SB/chr9.byname.bam" "$SB/chr9.bam"
fi
printf "%s\t%d\t%d\n" $WCHR $((WSTART-1)) $WEND > "$B6/exons.bed"
V=$B6/vcf
d6 $IMG_BCF sh -c "bcftools mpileup -f $REF -r $WIN -a AD,DP -q 20 -Q 20 -Ou $SB/chr9.bam 2> $V/mpileup.log \
  | bcftools call -m -v -V indels -Ou \
  | bcftools view -i 'GT=\"het\" && QUAL>=30 && INFO/DP>=10 && INFO/DP<=120' -m2 -M2 -Ov -o $V/het.vcf"
d6 $IMG_WH whatshap phase --reference "$REF" --ignore-read-groups -o "$V/het_phased_raw.vcf" "$V/het.vcf" "$SB/chr9.bam" > "$V/whatshap.log" 2>&1
d6 $IMG_WH whatshap stats --tsv "$V/whatshap_stats.tsv" "$V/het_phased_raw.vcf" >> "$V/whatshap.log" 2>&1 || true
python3 - "$V/het_phased_raw.vcf" "$V/het_phased.vcf" <<'PY'
import sys
out = open(sys.argv[2], "w")
for l in open(sys.argv[1]):
    if l.startswith("#"):
        out.write(l); continue
    f = l.rstrip("\n").split("\t")
    keys, vals = f[8].split(":"), f[9].split(":")
    d = dict(zip(keys, vals))
    f[6] = "PASS"
    f[8] = "GT:PS"
    f[9] = d["GT"] + ":" + d.get("PS", ".")
    out.write("\t".join(f) + "\n")
PY
echo "het SNPs: $(grep -vc '^#' $V/het.vcf); phased: $(grep -v '^#' $V/het_phased.vcf | grep -c '|')"
SN=$B6/splitbams_nodup; mkdir -p "$SN"
if [ ! -s "$SN/chr9.byname.bam" ]; then
  d6 $IMG_SAMTOOLS samtools view -b -F 1024 -o "$SN/chr9.bam" "$SB/chr9.bam"
  d6 $IMG_SAMTOOLS samtools index "$SN/chr9.bam"
  d6 $IMG_SAMTOOLS samtools sort -n -@ 4 -o "$SN/chr9.byname.bam" "$SN/chr9.bam"
fi
