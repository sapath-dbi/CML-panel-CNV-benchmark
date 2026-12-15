#!/bin/bash
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
PROD=$(dirname "$HERE")
T=${CML_TIMING:?}
DATA=${CML_DATA:-$HOME/cml}
INTERVAL=${CML_SAMPLE_INTERVAL:-1}
LIMITS="--cpus 8 --memory 8g"
OUT=$T/usage
TABLE=$OUT/caller_usage.tsv
ADDED="exomedepth panelcn_mops exomecopy clincnv savvycnv codex2 manta delly"

mkdir -p "$OUT" "$T/cml/work"
[ -e "$T/cml/honours_cell_line" ] || ln -s "$DATA/honours_cell_line" "$T/cml/honours_cell_line"
[ -e "$T/cml/ref" ] || ln -s "$DATA/ref" "$T/cml/ref"
[ -f "$TABLE" ] || printf 'panel\tcaller\tstart\tend\twall_s\tpeak_anon_mib\tsamples\texit\n' > "$TABLE"

sample() {
  local prefix=$1 file=$2 total id f
  while :; do
    total=0
    for id in $(docker ps --no-trunc --filter "name=^${prefix}" --format '{{.ID}}' 2>/dev/null); do
      f=/sys/fs/cgroup/system.slice/docker-$id.scope/memory.stat
      [ -r "$f" ] && total=$((total + $(awk '$1=="anon"{print $2}' "$f" 2>/dev/null || echo 0)))
    done
    printf '%s\t%s\n' "$(date +%s.%N)" "$total" >> "$file"
    sleep "$INTERVAL"
  done
}

timed() {
  local panel=$1 caller=$2 prefix=$3
  shift 3
  awk -F'\t' -v p="$panel" -v c="$caller" '$1==p && $2==c && $8==0 {found=1} END{exit !found}' "$TABLE" && return 0
  local stats=$OUT/${panel}_$caller.samples.tsv log=$OUT/${panel}_$caller.log sampler t0 t1 rc
  : > "$stats"
  sample "$prefix" "$stats" &
  sampler=$!
  t0=$(date +%s)
  "$@" > "$log" 2>&1
  rc=$?
  t1=$(date +%s)
  kill "$sampler" 2>/dev/null
  wait "$sampler" 2>/dev/null
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$panel" "$caller" "$(date -d "@$t0" '+%F %T')" "$(date -d "@$t1" '+%F %T')" "$((t1 - t0))" \
    "$(awk '$2>m{m=$2} END{printf "%d", m/1048576}' "$stats")" "$(awk '$2>0' "$stats" | wc -l)" "$rc" >> "$TABLE"
  echo "$panel $caller exit=$rc wall=$((t1 - t0))s"
}

for panel in "$@"; do
  lower=$(echo "$panel" | tr 'A-Z' 'a-z')
  cat "$DATA"/honours_cell_line/data/cell_line_data/batch1_V1/bam/*.bam > /dev/null
  for step in cnvkit freec decon cnvz_depth; do
    timed "$panel" "$step" "cml_${lower}_$step" env CML_ROOT="$T/cml" CML_DOCKER_LIMITS="$LIMITS" bash "$HERE/run_$lower.sh" "$step"
  done
  for tool in $ADDED; do
    timed "$panel" "$tool" "cml_extra_${panel}_${tool}" env HOME="$T" bash "$PROD/BV173_$panel/$tool/run.sh"
  done
done
