#!/bin/bash
NAMES=${CML_WGS_NAMES:?CML_WGS_NAMES must name the table of WGS names and file names}
cd "${CML_WGS_CRAM:?CML_WGS_CRAM must name the folder of the WGS CRAM files}" || exit 1
for name in BV173_WGS K562_WGS KCL22_WGS OM9_22_WGS; do
  f=$(awk -F'\t' -v n="$name" '$1 == n {print $2}' "$NAMES")
  echo "== $name"
  samtools view -H $f.cram > /tmp/h.txt
  echo "SQ lines: $(grep -c '^@SQ' /tmp/h.txt)"
  grep '^@HD' /tmp/h.txt
  grep '^@RG' /tmp/h.txt | sed -E 's/\t(ID|SM|LB):[^\t]*/\t\1:<masked>/g' | head -4
  grep '^@PG' /tmp/h.txt | sed -E 's#(/[A-Za-z0-9._-]+)+/##g; s/[0-9]{2}_(BV173|K562|KCL22|OM9_22)[a-z]/<sample>/g' | cut -c1-1500 | head -6
  grep '^@SQ' /tmp/h.txt | head -1 | cut -c1-300
  grep '^@CO' /tmp/h.txt | head -3 | cut -c1-300
  samtools view --input-fmt-option required_fields=0x1 $f.cram 2>/dev/null | head -200000 | cut -d: -f1-4 | sort | uniq -c | sort -k1,1nr | head -4
done
