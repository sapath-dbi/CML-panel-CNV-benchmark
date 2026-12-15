#!/bin/bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); source "$HERE/config.sh"
FQ=$SIM/tumour/fastq; PB=$SIM/tumour/pieces; OUT=$TUMOUR_BAM
mkdir -p "$PB" "$SIM/logs/align" "$(dirname "$OUT")"
RG='@RG\tID:'$TUMOUR_RUN'\tSM:COLO829R\tLB:'$TUMOUR_RUN'\tPL:ILLUMINA'
date '+start %F %T' >> "$SIM/logs/tumour_align.log"
for fq in $(ls "$FQ"/*.interleaved.fq.gz 2>/dev/null | sort); do
  p=$(basename "$fq" .interleaved.fq.gz); b=$PB/$p.bam; L=$SIM/logs/align/$p
  [ -f "$b.ok" ] && continue
  want=$(cut -f4 "$fq.done")
  zcat "$fq" | drun $IMG_BWA bwa mem -p -t 28 -K 100000000 -R "$RG" "$REF" - 2> "$L.bwa.log" \
    | drun $IMG_SAMTOOLS samtools fixmate -m -u - - 2> "$L.fixmate.log" \
    | drun $IMG_SAMTOOLS samtools sort -@ 4 -m 2G -T "$PB/$p.tmp" -o "$b" - 2> "$L.sort.log"
  drun $IMG_SAMTOOLS samtools quickcheck "$b"
  got=$(drun $IMG_SAMTOOLS samtools view -c -F 0x900 -@ 4 "$b")
  if [ "$got" != "$want" ]; then echo "piece $p: $got primary records, expected $want" >> "$SIM/logs/tumour_align.log"; exit 1; fi
  printf '%s\t%s\n' "$p" "$got" > "$b.ok"; rm -f "$fq"
  echo "$(date '+%F %T') $p ok ($got reads)" >> "$SIM/logs/tumour_align.log"
done
if [ ! -s "$OUT.bai" ]; then
  drun $IMG_SAMTOOLS samtools merge -u -@ 8 -o - $(ls "$PB"/*.bam | sort) \
    | drun $IMG_SAMTOOLS samtools markdup -@ 8 -s -f "$SIM/logs/tumour_markdup_stats.txt" - "$OUT.tmp.bam" 2>> "$SIM/logs/tumour_align.log"
  mv "$OUT.tmp.bam" "$OUT"
  drun $IMG_SAMTOOLS samtools index -@ 8 "$OUT"
fi
drun $IMG_SAMTOOLS samtools flagstat -@ 8 "$OUT" > "$SIM/logs/tumour_flagstat.txt"
total=$(awk -F'\t' '{s+=$2} END{print s}' "$PB"/*.ok)
prim=$(drun $IMG_SAMTOOLS samtools view -c -F 0x900 -@ 8 "$OUT")
[ "$prim" = "$total" ] || { echo "final BAM: $prim primary records, pieces $total" >> "$SIM/logs/tumour_align.log"; exit 1; }
rm -f "$PB"/*.bam
date '+end %F %T' >> "$SIM/logs/tumour_align.log"
