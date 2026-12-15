#!/bin/bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); source "$HERE/config.sh"
D=$SIM/tumour/$TUMOUR_RUN; FQ=$SIM/tumour/fastq; mkdir -p "$FQ"
CHUNKS=${CHUNKS:-28}; PAR=${PAR:-14}
drun $IMG_SRA vdb-validate "$D/$TUMOUR_RUN.sra" > "$SIM/logs/vdb_validate.log" 2>&1 || { echo "vdb-validate failed"; tail -5 "$SIM/logs/vdb_validate.log"; exit 1; }
SPOTS=$(drun $IMG_SRA vdb-dump --id_range "$D/$TUMOUR_RUN.sra" | sed 's/,//g' | awk '{for(i=1;i<=NF;i++) if($i=="row-count") print $(i+2)}')
echo "spots: $SPOTS" | tee "$SIM/logs/tumour_fastq.log"
STEP=$(( (SPOTS + CHUNKS - 1) / CHUNKS ))
dump() {
  i=$1; a=$(( i * STEP + 1 )); b=$(( a + STEP - 1 )); [ $b -gt $SPOTS ] && b=$SPOTS
  out=$(printf '%s/%s.part%03d.interleaved.fq.gz' "$FQ" "$TUMOUR_RUN" "$i")
  [ -f "$out.done" ] && return 0
  drun $IMG_SRA fastq-dump -N $a -X $b --split-spot --skip-technical --defline-seq '@$ac.$si' --defline-qual '+' -Z "$D/$TUMOUR_RUN.sra" 2> "$out.log" | pigz -1 -p 2 > "$out.tmp"
  n=$(zcat "$out.tmp" | awk 'NR%4==1' | wc -l)
  mv "$out.tmp" "$out"; printf '%s\t%d\t%d\t%d\n' "$(basename "$out")" $a $b $n > "$out.done"
}
export -f dump drun; export STEP SPOTS FQ D TUMOUR_RUN IMG_SRA SIM PROJ CRAMDIR
seq 0 $(( CHUNKS - 1 )) | xargs -P "$PAR" -I{} bash -c "dump {}"
cat "$FQ"/*.done > "$SIM/logs/tumour_fastq_pieces.tsv"
awk -F'\t' '{r+=$4; s+=$3-$2+1} END{print "spots dumped: " s "; reads written: " r}' "$SIM/logs/tumour_fastq_pieces.tsv" | tee -a "$SIM/logs/tumour_fastq.log"
