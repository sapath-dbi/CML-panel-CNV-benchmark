#!/bin/bash
set -eu
bash "$(dirname "$0")/../../scripts/run/run_v1.sh" decon
python3 "$(dirname "$0")/../../scripts/run/split_decon.py" "${CML_ROOT:?CML_ROOT must name the run folder}/work/rerun/V1/decon/decon_all.txt" "$(dirname "$0")/results/decon_OM9_22_V1.txt" OM9_22_DNA.trimmed.dedup.bqsr_sorted
