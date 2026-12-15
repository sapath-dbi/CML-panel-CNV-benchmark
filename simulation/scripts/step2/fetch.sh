#!/bin/bash
set -euo pipefail
URL=$1; DEST=$2; MD5=$3; N=${4:-8}
[ -f "$DEST.md5ok" ] && { echo "[fetch] present: $DEST"; exit 0; }
SIZE=$(curl -sI "$URL" | tr -d '\r' | awk 'tolower($1)=="content-length:"{print $2}' | tail -1)
[ -n "$SIZE" ] || { echo "[fetch] no size for $URL" >&2; exit 1; }
P="$DEST.parts"; mkdir -p "$P"
CH=268435456
NP=$(( (SIZE + CH - 1) / CH ))
echo "[fetch] $(date '+%F %T') $URL -> $DEST, $SIZE bytes, $NP pieces, $N connections"
piece() {
  i=$1; a=$(( i * CH )); b=$(( a + CH - 1 )); [ $b -ge $SIZE ] && b=$(( SIZE - 1 ))
  f=$(printf '%s/%05d' "$P" "$i"); want=$(( b - a + 1 ))
  for try in 1 2 3 4 5 6 7 8 9 10; do
    have=0; [ -f "$f" ] && have=$(stat -c %s "$f")
    [ "$have" -eq "$want" ] && return 0
    [ "$have" -gt "$want" ] && { rm -f "$f"; have=0; }
    curl -s --connect-timeout 30 --speed-limit 20000 --speed-time 60 -r $(( a + have ))-$b "$URL" >> "$f" || true
  done
  have=$(stat -c %s "$f"); [ "$have" -eq "$want" ]
}
export -f piece; export P CH SIZE URL
seq 0 $(( NP - 1 )) | xargs -P "$N" -I{} bash -c 'piece {}'
cat "$P"/* > "$DEST.tmp"
GOT=$(md5sum "$DEST.tmp" | cut -d' ' -f1)
if [ "$GOT" != "$MD5" ]; then echo "[fetch] MD5 MISMATCH $DEST: got $GOT, expected $MD5" >&2; exit 1; fi
mv "$DEST.tmp" "$DEST"; rm -rf "$P"
printf '%s\t%s\t%s\t%s\t%s\n' "$(basename "$DEST")" "$URL" "$SIZE" "$GOT" "$(date '+%F %T')" > "$DEST.md5ok"
echo "[fetch] $(date '+%F %T') md5 ok: $DEST"
