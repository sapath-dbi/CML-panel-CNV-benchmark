#!/usr/bin/env bash
# =============================================================================
#  CNV benchmark pipeline.
#
#  Three ways to pass parameters (CLI flags always override a config file):
#    1) flags only      ./run_benchmark.sh --gt F --bed F --input F --out-dir D ...
#    2) config file      ./run_benchmark.sh config.sh        (legacy positional)
#    3) config + override ./run_benchmark.sh --config config.sh --tol 2000 ...
#
#  Two evaluation modes (separate metric families):
#    * breakpoint accuracy (+/- TOL bp)            -> eval_breakpoint/
#    * event detection (gene-level, +/-N exon)     -> eval_gene/
# =============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RUN_ARGV="$*"          # original invocation args, captured before parsing
RUN_START="$(date '+%Y-%m-%d %H:%M:%S %z')"

usage() {
    cat <<USAGE
Usage:
  run_benchmark.sh --gt FILE --bed FILE --input FILE --out-dir DIR [options]
  run_benchmark.sh CONFIG.sh                  # read all vars from a config file
  run_benchmark.sh --config FILE [options]    # config + CLI overrides

Required (unless supplied via a config file):
  --gt FILE           ground-truth events TSV (chr start end cnv cn id, 1-based)
  --bed FILE          capture / callable BED (>=3 cols)
  --input FILE        caller output TSV (same 6-col format)
  --out-dir DIR       output directory

Options:
  --tol BP            breakpoint-accuracy tolerance in bp (default 50)
  --test-cnloh BOOL   true|false; false scopes to gain/loss only (default true)
  --gene-level        enable gene-level event-detection mode
  --tol-exons N       gene-level exon tolerance, +/-N exons (default 2)
  --gene-bed FILE     canonical gene-span BED   (required with --gene-level)
  --exon-bed FILE     canonical exon BED (required with --gene-level; when set it
                      ALSO enables the shared exon-reportability gate so all three
                      metric families preprocess the truth/input identically)
  --overlap-level     enable overlap-percentage (reciprocal-overlap) mode
  --min-overlap FRAC  overlap fraction to call a match, 0..1 (default 0.5)
  --overlap-raw-truth
  --by-type           ALSO score each CNV type separately (gain / loss / cn-LOH),
                      re-running the enabled metric(s) once per type into
                      <out-dir>/by_type/<type>/ + a combined summary.by_type.*.tsv.
                      (cn-LOH row groups cn-LOH+LOH. Aggregate output is unchanged.)
  --config FILE       source a config file first; CLI flags below it override
  -h, --help          show this help
USAGE
}

# ---- defaults ----
TOL="${TOL:-50}"
TEST_CNLOH="${TEST_CNLOH:-true}"
RUN_GENE_LEVEL="${RUN_GENE_LEVEL:-false}"
TOL_EXONS="${TOL_EXONS:-2}"
RUN_OVERLAP="${RUN_OVERLAP:-false}"
MIN_OVERLAP="${MIN_OVERLAP:-0.5}"
OVERLAP_RAW="${OVERLAP_RAW:-false}"
BY_TYPE="${BY_TYPE:-false}"
GT="${GT:-}"; BED="${BED:-}"; INPUT="${INPUT:-}"; OUT_DIR="${OUT_DIR:-}"
GENE_BED="${GENE_BED:-}"; EXON_BED="${EXON_BED:-}"
CFG=""

[[ $# -eq 0 ]] && { usage; exit 1; }

# legacy positional config (first arg is an existing file, not a flag)
if [[ $# -ge 1 && "$1" != -* && -f "$1" ]]; then CFG="$1"; shift; fi
# pre-scan for --config so it is sourced BEFORE flag overrides
prev=""
for a in "$@"; do [[ "$prev" == "--config" ]] && CFG="$a"; prev="$a"; done
if [[ -n "$CFG" ]]; then
    [[ -f "$CFG" ]] || { echo "config not found: $CFG" >&2; exit 1; }
    # A config file is just sourced, so a misspelt key (TOLERANCE instead of TOL)
    # used to be silently ignored and the run quietly used the default. Diff the
    # variable names it defines against the recognised set and say so.
    _KNOWN_KEYS=" GT BED INPUT OUT_DIR TOL TEST_CNLOH RUN_GENE_LEVEL GENE_BED EXON_BED
TOL_EXONS RUN_OVERLAP MIN_OVERLAP OVERLAP_RAW BY_TYPE PYTHON CFG "
    _before="$(compgen -v | sort)"
    # shellcheck disable=SC1090
    source "$CFG"
    _after="$(compgen -v | sort)"
    while read -r _k; do
        [[ -z "$_k" ]] && continue
        [[ "$_KNOWN_KEYS" == *" $_k "* ]] || \
            echo "[cnvbench] WARNING: config $CFG sets unknown key '$_k' -- ignored. Typo?" >&2
    done < <(comm -13 <(printf '%s\n' "$_before") <(printf '%s\n' "$_after") | grep -v '^_')
fi

# ---- parse flags (override config) ----
while [[ $# -gt 0 ]]; do
    case "$1" in
        --gt)         GT="$2"; shift 2;;
        --bed)        BED="$2"; shift 2;;
        --input)      INPUT="$2"; shift 2;;
        --out-dir)    OUT_DIR="$2"; shift 2;;
        --tol)        TOL="$2"; shift 2;;
        --test-cnloh) TEST_CNLOH="$2"; shift 2;;
        --gene-level) RUN_GENE_LEVEL="true"; shift;;
        --tol-exons)  TOL_EXONS="$2"; shift 2;;
        --gene-bed)   GENE_BED="$2"; shift 2;;
        --exon-bed)   EXON_BED="$2"; shift 2;;
        --overlap-level) RUN_OVERLAP="true"; shift;;
        --min-overlap)   MIN_OVERLAP="$2"; shift 2;;
        --overlap-raw-truth) OVERLAP_RAW="true"; shift;;
        --by-type)       BY_TYPE="true"; shift;;
        --force)         FORCE="true"; shift;;
        --config)     shift 2;;                       # already sourced above
        -h|--help)    usage; exit 0;;
        *) echo "unknown argument: $1" >&2; usage; exit 1;;
    esac
done

# ---- validate ----
: "${GT:?missing --gt (or set GT in config)}"
: "${BED:?missing --bed (or set BED in config)}"
: "${INPUT:?missing --input (or set INPUT in config)}"
: "${OUT_DIR:?missing --out-dir (or set OUT_DIR in config)}"

# Only the exact strings true/false are accepted. The old test was
# [[ "$TEST_CNLOH" == "true" ]], so True / TRUE / yes / 1 all silently meant
# FALSE -- which silently deletes cn-LOH and LOH from BOTH truth and input.
case "$TEST_CNLOH" in
    true)  CNV_TYPES="gain,loss,cn-LOH,LOH" ;;
    false) CNV_TYPES="gain,loss" ;;
    *) echo "[cnvbench] ERROR: TEST_CNLOH must be exactly 'true' or 'false', got '$TEST_CNLOH'." >&2
       echo "            Anything else used to be treated as false, silently dropping" >&2
       echo "            cn-LOH/LOH from both sides of the comparison." >&2
       exit 1 ;;
esac
for _b in RUN_GENE_LEVEL RUN_OVERLAP OVERLAP_RAW; do
    case "${!_b}" in
        true|false) ;;
        *) echo "[cnvbench] ERROR: $_b must be exactly 'true' or 'false', got '${!_b}'." >&2; exit 1 ;;
    esac
done

# Pre-flight: every required input must exist BEFORE any step runs. Previously a
# missing --gene-bed was only caught after bedify + breakpoint + diagnose had
# completed, leaving a half-populated but plausible-looking result directory --
# in a loop over samples that is ten such directories.
for _f in "$GT" "$BED" "$INPUT"; do
    [[ -f "$_f" ]] || { echo "[cnvbench] ERROR: input file not found: $_f" >&2; exit 1; }
done
if [[ "$RUN_GENE_LEVEL" == "true" ]]; then
    : "${GENE_BED:?--gene-level needs --gene-bed}"
    : "${EXON_BED:?--gene-level needs --exon-bed}"
    for _f in "$GENE_BED" "$EXON_BED"; do
        [[ -f "$_f" ]] || { echo "[cnvbench] ERROR: file not found: $_f" >&2; exit 1; }
    done
fi

# Stale-output guard. Re-using a non-empty --out-dir used to leave the previous
# caller's eval_gene/ and eval_overlap/ in place while only the families that ran
# this time were overwritten -- so one directory held two callers' results, the
# manifest claimed a single run, and the exit code was 0. A harvester globbing
# summary files would then publish another tool's score.
if [[ -e "$OUT_DIR" ]] && [[ -n "$(ls -A "$OUT_DIR" 2>/dev/null)" ]]; then
    if [[ "${FORCE:-false}" == "true" ]]; then
        echo "[cnvbench] NOTE: --force: clearing previous results in $OUT_DIR" >&2
        rm -rf "$OUT_DIR"/eval_* "$OUT_DIR"/by_type "$OUT_DIR"/gt_bedified \
               "$OUT_DIR"/logs "$OUT_DIR"/run_manifest.txt \
               "$OUT_DIR"/STATUS.ok "$OUT_DIR"/STATUS.failed 2>/dev/null || true
    else
        echo "[cnvbench] ERROR: --out-dir is not empty: $OUT_DIR" >&2
        echo "            Re-using it would mix this run's results with the previous" >&2
        echo "            run's (only the metric families you enable now get rewritten)." >&2
        echo "            Use a fresh directory, or pass --force to clear it." >&2
        exit 1
    fi
fi

# Shared exon-reportability gate: when an exon BED is available, ALL THREE metric
# families (breakpoint / gene / overlap) use it so their preprocessing is
# identical -- bedify pre-filters the truth to reportable, and each evaluator
# gates the input the same way. Without an exon BED, none of them filter (still
# consistent). EXON_BED is set by --exon-bed (also used by gene-level).
REP_ARGS=()
if [[ -n "$EXON_BED" ]]; then REP_ARGS=(--exon-bed "$EXON_BED"); fi
RAW_ARGS=()
if [[ "$OVERLAP_RAW" == "true" ]]; then RAW_ARGS=(--raw-truth "$GT"); fi

BEDIFY_DIR="$OUT_DIR/gt_bedified"
EVAL_BP_DIR="$OUT_DIR/eval_breakpoint"
EVAL_GENE_DIR="$OUT_DIR/eval_gene"
EVAL_OVERLAP_DIR="$OUT_DIR/eval_overlap"
mkdir -p "$OUT_DIR" "$BEDIFY_DIR" "$EVAL_BP_DIR" "$OUT_DIR/logs"

# ---- run manifest: a full, reproducible record of THIS run -----------------
# Written to OUT_DIR/run_manifest.txt (and echoed). Captures every input, output,
# parameter, the environment, and the cnvbench code version, plus a fingerprint
# (size / line count / mtime) of each input file so a result is self-describing.
# Pick an interpreter that actually runs. Hard-coding python3 aborted every step
# on Windows/Git-Bash, where the only interpreter is `python` (and a bare
# `python3` resolves to the Microsoft Store stub, which exits non-zero).
# $PYTHON still overrides.
pick_python() {
    local c
    for c in "${PYTHON:-}" python3 python py; do
        [[ -z "$c" ]] && continue
        if "$c" -c 'import sys; sys.exit(0 if sys.version_info >= (3,8) else 1)' \
             >/dev/null 2>&1; then
            printf '%s\n' "$c"; return 0
        fi
    done
    echo "[cnvbench] ERROR: no working Python >= 3.8 found (tried \$PYTHON, python3, python, py)." >&2
    exit 1
}
PYBIN="$(pick_python)"
export PYTHON="$PYBIN"
abspath() { [[ -e "$1" ]] && (cd "$(dirname "$1")" && printf '%s/%s\n' "$(pwd)" "$(basename "$1")") || echo "$1"; }
fingerprint() {  # path -> "abs | bytes | lines | mtime"  (NA if missing)
    local p="$1"
    if [[ -f "$p" ]]; then
        printf '%s | %s bytes | %s lines | %s\n' "$(abspath "$p")" \
            "$(wc -c <"$p" | tr -d ' ')" "$(wc -l <"$p" | tr -d ' ')" \
            "$(date -r "$p" '+%Y-%m-%d %H:%M:%S' 2>/dev/null || echo '?')"
    else echo "MISSING: $p"; fi
}
GIT_VER="$(git -C "$HERE" rev-parse --short HEAD 2>/dev/null || echo 'no-git')"
[[ -n "$(git -C "$HERE" status --porcelain 2>/dev/null)" ]] && GIT_VER="${GIT_VER}-dirty"
PYVER="$("$PYBIN" --version 2>&1 || echo 'python: NOT FOUND')"
MANIFEST="$OUT_DIR/run_manifest.txt"
{
  echo "================ CNV BENCHMARK — RUN MANIFEST ================"
  echo "timestamp        : $RUN_START"
  echo "host / user      : $(hostname 2>/dev/null || echo '?') / ${USER:-${USERNAME:-?}}"
  echo "working dir      : $(pwd)"
  echo "invocation       : $0 $RUN_ARGV"
  echo "config sourced   : ${CFG:-<none>}"
  echo "cnvbench version : $GIT_VER   (dir: $HERE)"
  echo "python           : $PYBIN  ($PYVER)"
  echo "--- parameters ---"
  echo "TEST_CNLOH       : $TEST_CNLOH   -> cnv scope: $CNV_TYPES"
  echo "TOL (bp)         : $TOL"
  echo "RUN_GENE_LEVEL   : $RUN_GENE_LEVEL   (tol = +/-$TOL_EXONS exons)"
  echo "RUN_OVERLAP      : $RUN_OVERLAP   (min overlap = $MIN_OVERLAP)"
  echo "OVERLAP_RAW      : $OVERLAP_RAW"
  echo "EXON_REPORT      : $([[ -n "$EXON_BED" ]] && echo "ON (shared gate -> all 3 metrics)" || echo "OFF (no exon BED)")"
  echo "--- paths ---"
  echo "OUT_DIR          : $(abspath "$OUT_DIR")"
  echo "--- input fingerprints ---"
  echo "GT    (truth)    : $(fingerprint "$GT")"
  echo "BED   (capture)  : $(fingerprint "$BED")"
  echo "INPUT (caller)   : $(fingerprint "$INPUT")"
  [[ -n "$GENE_BED" ]] && echo "GENE_BED         : $(fingerprint "$GENE_BED")"
  [[ -n "$EXON_BED" ]] && echo "EXON_BED         : $(fingerprint "$EXON_BED")"
  echo "============================================================"
} | tee "$MANIFEST"

echo; echo "===== Step 1: bedify ground truth ====="
"${PYTHON:-python3}" "$HERE/cnvbench/bedify.py" \
    --gt "$GT" --bed "$BED" --out-dir "$BEDIFY_DIR" --cnv-types "$CNV_TYPES" \
    "${REP_ARGS[@]}" \
    2>&1 | tee "$OUT_DIR/logs/step1.bedify.log"

echo; echo "===== Step 2: breakpoint-accuracy evaluation (+/-$TOL bp) ====="
"${PYTHON:-python3}" "$HERE/cnvbench/evaluate.py" \
    --truth "$BEDIFY_DIR/bedified.tsv" --input "$INPUT" \
    --out-dir "$EVAL_BP_DIR" --tol "$TOL" --cnv-types "$CNV_TYPES" \
    "${REP_ARGS[@]}" \
    2>&1 | tee "$OUT_DIR/logs/step2.breakpoint.log"

echo; echo "===== Step 3: diagnose (near-miss / chr-build) ====="
"${PYTHON:-python3}" "$HERE/cnvbench/diagnose.py" \
    --truth "$BEDIFY_DIR/bedified.tsv" --input "$INPUT" \
    --out "$EVAL_BP_DIR/near_miss.tsv" \
    2>&1 | tee "$OUT_DIR/logs/step3.diagnose.log"

if [[ "$RUN_GENE_LEVEL" == "true" ]]; then
    : "${GENE_BED:?missing --gene-bed (required with gene-level)}"
    : "${EXON_BED:?missing --exon-bed (required with gene-level)}"
    mkdir -p "$EVAL_GENE_DIR"
    echo; echo "===== Step 4: gene-level event-detection evaluation (+/-$TOL_EXONS exons) ====="
    "${PYTHON:-python3}" "$HERE/cnvbench/evaluate_gene.py" \
        --truth "$BEDIFY_DIR/bedified.tsv" --input "$INPUT" \
        --gene-bed "$GENE_BED" --exon-bed "$EXON_BED" \
        --out-dir "$EVAL_GENE_DIR" --tol "$TOL_EXONS" --cnv-types "$CNV_TYPES" \
        2>&1 | tee "$OUT_DIR/logs/step4.gene.log"
else
    echo; echo "(gene-level skipped: pass --gene-level with --gene-bed/--exon-bed)"
fi

if [[ "$RUN_OVERLAP" == "true" ]]; then
    mkdir -p "$EVAL_OVERLAP_DIR"
    echo; echo "===== Step 5: overlap-percentage evaluation (>=$MIN_OVERLAP reciprocal) ====="
    "${PYTHON:-python3}" "$HERE/cnvbench/evaluate_overlap.py" \
        --truth "$BEDIFY_DIR/bedified.tsv" --input "$INPUT" \
        --out-dir "$EVAL_OVERLAP_DIR" --min-overlap "$MIN_OVERLAP" --cnv-types "$CNV_TYPES" \
        "${REP_ARGS[@]}" "${RAW_ARGS[@]}" \
        2>&1 | tee "$OUT_DIR/logs/step5.overlap.log"
else
    echo; echo "(overlap-percentage skipped: pass --overlap-level [--min-overlap FRAC])"
fi

# ---- by-type breakdown: score each CNV type separately -----------------------
# Non-invasive: re-runs the SAME enabled metric(s) with a single-type --cnv-types
# scope (which bedify + every evaluator already honour) into <out>/by_type/<type>/,
# then tabulates. Type groups: gain, loss, cnLOH(=cn-LOH+LOH), intersected with
# the run's scope (so --test-cnloh false skips the cnLOH group). Aggregate outputs
# above are untouched.
_grab() {  # $1 summary file -> "TP FP FN precision recall f1"
    awk '/^TP \(input-side\)/{tp=$NF} /^FP \(input-side\)/{fp=$NF} /^FN \(truth-side\)/{fn=$NF}
         /^precision/{p=$NF} /^recall/{r=$NF} /^f1/{f=$NF}
         END{printf "%s %s %s %s %s %s", tp,fp,fn,p,r,f}' "$1"
}
if [[ "$BY_TYPE" == "true" ]]; then
    BT_DIR="$OUT_DIR/by_type"; mkdir -p "$BT_DIR"
    declare -A GROUP_TYPES=( [gain]="gain" [loss]="loss" [cnLOH]="cn-LOH,LOH" )
    SCOPE_GROUPS=()
    [[ "$CNV_TYPES" == *gain* ]] && SCOPE_GROUPS+=("gain")
    [[ "$CNV_TYPES" == *loss* ]] && SCOPE_GROUPS+=("loss")
    { [[ "$CNV_TYPES" == *cn-LOH* ]] || [[ "$CNV_TYPES" == *LOH* ]]; } && SCOPE_GROUPS+=("cnLOH")
    echo; echo "===== By-type breakdown: ${SCOPE_GROUPS[*]} ====="
    BT_FAILED=()

    GENE_TBL="$BT_DIR/summary.by_type.gene.tsv"
    OV_TBL="$BT_DIR/summary.by_type.overlap.tsv"
    [[ "$RUN_GENE_LEVEL" == "true" ]] && printf 'type\ttruth\tTP\tFP\tFN\tprecision\trecall\tf1\n' > "$GENE_TBL"
    [[ "$RUN_OVERLAP" == "true" ]]    && printf 'type\ttruth\tTP\tFP\tFN\tprecision\trecall\tf1\n' > "$OV_TBL"

    for g in "${SCOPE_GROUPS[@]}"; do
        types="${GROUP_TYPES[$g]}"; gdir="$BT_DIR/$g"; mkdir -p "$gdir"
        # A failing sub-run must never leave a table that merely LOOKS complete:
        # "no cn-LOH in this sample" and "the cn-LOH run crashed" used to produce
        # byte-identical output (stderr went into a log nobody opens, and set -e
        # aborted the script after the table was half written). Each group is now
        # allowed to fail, says so on stderr, and gets an explicit FAILED row.
        if ! "$PYBIN" "$HERE/cnvbench/bedify.py" --gt "$GT" --bed "$BED" \
                --out-dir "$gdir/gt_bedified" --cnv-types "$types" "${REP_ARGS[@]}" \
                >"$gdir/bedify.log" 2>&1; then
            echo "[cnvbench] WARNING: by_type/$g bedify FAILED -- see $gdir/bedify.log" >&2
            sed 's/^/    /' "$gdir/bedify.log" >&2 || true
            [[ "$RUN_GENE_LEVEL" == "true" ]] && printf '%s\tFAILED\tNA\tNA\tNA\tNA\tNA\tNA\n' "$g" >> "$GENE_TBL"
            [[ "$RUN_OVERLAP" == "true" ]]    && printf '%s\tFAILED\tNA\tNA\tNA\tNA\tNA\tNA\n' "$g" >> "$OV_TBL"
            BT_FAILED+=("$g")
            continue
        fi
        tn=$(grep -oiE 'kept \(bedified\)[^0-9]*[0-9]+' "$gdir/bedify.log" | grep -oE '[0-9]+$' | head -1)
        if [[ "$RUN_GENE_LEVEL" == "true" ]]; then
            if "$PYBIN" "$HERE/cnvbench/evaluate_gene.py" \
                    --truth "$gdir/gt_bedified/bedified.tsv" --input "$INPUT" \
                    --gene-bed "$GENE_BED" --exon-bed "$EXON_BED" \
                    --out-dir "$gdir/eval_gene" --tol "$TOL_EXONS" --cnv-types "$types" \
                    >"$gdir/gene.log" 2>&1; then
                printf '%s\t%s\t%s\n' "$g" "${tn:-0}" "$(_grab "$gdir/eval_gene/summary.gene.txt" | tr ' ' '\t')" >> "$GENE_TBL"
            else
                echo "[cnvbench] WARNING: by_type/$g gene-level FAILED -- see $gdir/gene.log" >&2
                sed 's/^/    /' "$gdir/gene.log" >&2 || true
                printf '%s\t%s\tFAILED\tNA\tNA\tNA\tNA\tNA\n' "$g" "${tn:-0}" >> "$GENE_TBL"
                BT_FAILED+=("$g/gene")
            fi
        fi
        if [[ "$RUN_OVERLAP" == "true" ]]; then
            if "$PYBIN" "$HERE/cnvbench/evaluate_overlap.py" \
                    --truth "$gdir/gt_bedified/bedified.tsv" --input "$INPUT" \
                    --out-dir "$gdir/eval_overlap" --min-overlap "$MIN_OVERLAP" --cnv-types "$types" \
                    "${REP_ARGS[@]}" "${RAW_ARGS[@]}" >"$gdir/overlap.log" 2>&1; then
                printf '%s\t%s\t%s\n' "$g" "${tn:-0}" "$(_grab "$gdir/eval_overlap/summary.overlap.txt" | tr ' ' '\t')" >> "$OV_TBL"
            else
                echo "[cnvbench] WARNING: by_type/$g overlap FAILED -- see $gdir/overlap.log" >&2
                sed 's/^/    /' "$gdir/overlap.log" >&2 || true
                printf '%s\t%s\tFAILED\tNA\tNA\tNA\tNA\tNA\n' "$g" "${tn:-0}" >> "$OV_TBL"
                BT_FAILED+=("$g/overlap")
            fi
        fi
    done
    if [[ "$RUN_GENE_LEVEL" == "true" ]]; then echo "--- gene-level, by type ---"; column -t -s$'\t' "$GENE_TBL"; fi
    if [[ "$RUN_OVERLAP" == "true" ]];    then echo "--- overlap, by type ---";    column -t -s$'\t' "$OV_TBL"; fi
    if (( ${#BT_FAILED[@]} )); then
        printf '%s\n' "${BT_FAILED[@]}" > "$BT_DIR/STATUS.failed"
        echo "[cnvbench] WARNING: ${#BT_FAILED[@]} by-type sub-run(s) FAILED: ${BT_FAILED[*]}" >&2
        echo "[cnvbench] WARNING: rows marked FAILED/NA above are NOT results." >&2
    else
        echo "all by-type sub-runs OK" > "$BT_DIR/STATUS.ok"
    fi

    # Per-type precision excludes cross-type FPs: a gain call sitting on a loss
    # truth is "out of scope" inside the loss group and invisible inside the gain
    # group, so a tool that confuses direction looks better per type than it does
    # in the aggregate. The two tables are therefore not reconcilable by design.
    echo "NOTE: per-type precision excludes opposite-type calls (they are out-of-scope" >&2
    echo "      within each group), so it is NOT reconcilable with the aggregate table." >&2
fi

# ---- manifest completion footer: outputs produced + finish time ----
{
  echo "--- outputs ---"
  echo "bedify summary   : $BEDIFY_DIR/summary.bedify.txt"
  echo "breakpoint eval  : $EVAL_BP_DIR/summary.eval.txt"
  [[ "$RUN_GENE_LEVEL" == "true" ]] && echo "gene eval        : $EVAL_GENE_DIR/summary.gene.txt"
  [[ "$RUN_OVERLAP" == "true" ]]    && echo "overlap eval     : $EVAL_OVERLAP_DIR/summary.overlap.txt"
  echo "step logs        : $OUT_DIR/logs/"
  echo "finished         : $(date '+%Y-%m-%d %H:%M:%S %z')  (started $RUN_START)"
  echo "============================================================"
} >> "$MANIFEST"

echo; echo "[done] results in: $OUT_DIR"
echo "[done] run manifest: $MANIFEST"
