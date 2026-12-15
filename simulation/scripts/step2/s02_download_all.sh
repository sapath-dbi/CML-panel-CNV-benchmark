#!/bin/bash
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); source "$HERE/config.sh"
LOG=$SIM/logs/downloads.tsv
mkdir -p "$SIM/tumour/$TUMOUR_RUN" "$SIM/ref/1000G"
curl -s "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=$TUMOUR_RUN&accept-alternate-locations=yes" > "$SIM/meta/$TUMOUR_RUN.ncbi_locator.json"
python3 - "$SIM/meta/$TUMOUR_RUN.ncbi_locator.json" > "$SIM/meta/$TUMOUR_RUN.sra_files.tsv" <<'PY'
import json, sys
d = json.load(open(sys.argv[1]))
for r in d["result"]:
    for f in r["files"]:
        if f["name"] in (r["bundle"], r["bundle"] + ".vdbcache"):
            link = [l["link"] for l in f["locations"] if l.get("service") == "s3"][0]
            print(f["name"], link, f["md5"], f["size"], sep="\t")
PY
while IFS=$'\t' read -r name link md5 size; do
  dest=$SIM/tumour/$TUMOUR_RUN/$TUMOUR_RUN.sra; [[ $name == *.vdbcache ]] && dest=$dest.vdbcache
  bash "$HERE/fetch.sh" "$link" "$dest" "$md5" 12 || echo "FAILED $name"
done < "$SIM/meta/$TUMOUR_RUN.sra_files.tsv"
R=$SIM/ref/1000G/GRCh38_full_analysis_set_plus_decoy_hla.fa
B=https://1000genomes.s3.amazonaws.com/technical/reference/GRCh38_reference_genome
if [ ! -s "$R.fai" ]; then
  curl -s --retry 10 -C - -o "$R" "$B/GRCh38_full_analysis_set_plus_decoy_hla.fa" && curl -s --retry 10 -o "$R.fai" "$B/GRCh38_full_analysis_set_plus_decoy_hla.fa.fai"
fi
tail -n +2 "$PROJ/results/step2/normals_selected.tsv" | while IFS=$'\t' read -r s pop sex run inst rc bc md5 url ena; do
  bash "$HERE/fetch.sh" "$url" "$CRAMDIR/$s.final.cram" "$md5" 12 || echo "FAILED $s"
  [ -s "$CRAMDIR/$s.final.cram.crai" ] || curl -s --retry 10 -o "$CRAMDIR/$s.final.cram.crai" "$url.crai"
done
cat "$SIM/tumour/$TUMOUR_RUN"/*.md5ok "$CRAMDIR"/*.md5ok > "$LOG" 2>/dev/null
echo "downloads finished $(date '+%F %T')"; cat "$LOG" | cut -f1,3,4,5
