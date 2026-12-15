#!/bin/bash
set -eu
bash "$(dirname "$0")/../../scripts/run/run_v1.sh" cnvz_depth
bash "$(dirname "$0")/../../scripts/run/run_v1.sh" cnvz_default
