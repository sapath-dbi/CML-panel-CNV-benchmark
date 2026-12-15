#!/bin/bash
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
IMAGE=cml_panel_cnv_benchmark_analysis
WORK=$(mktemp -d)
trap 'docker run --rm --network none -v "$WORK":/w "$IMAGE" rm -rf /w/copy; rmdir "$WORK"' EXIT
docker build -q -t "$IMAGE" -f "$HERE/Dockerfile" "$ROOT/scripts"
cp -r "$ROOT" "$WORK/copy"
chmod -R u+w "$WORK/copy"
docker run --rm --network none -v "$WORK/copy":/work -w /work "$IMAGE" python -B scripts/build.py
docker run --rm --network none -v "$ROOT":/reference:ro -v "$WORK/copy":/rebuilt:ro "$IMAGE" python -B /rebuilt/scripts/verify/compare.py /reference /rebuilt
