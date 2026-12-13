#!/bin/bash
#SBATCH -J PreprintFigures
#SBATCH -p cpu_p
#SBATCH --qos=cpu_normal
#SBATCH -c 1
#SBATCH --mem=2G
#SBATCH -t 1-00:00:00
#SBATCH -o Logs/RunAllFigures_%j.log
#SBATCH -e Logs/RunAllFigures_%j.err

# Rebuild every preprint figure, in the order DataPrePrep/Scripts/RunAll.sh documents.
# Pure orchestration: it submits the per-figure runners and waits between stages.
#
# Which preprocessing run the figures are built from is set entirely by the three
# roots in config.sh, so a second build needs no edits here:
#
#   export SNMC_PREPRINT=${SNMC_FIGS}/Preprint_V2
#   export SNMC_USPREP=${SNMC_PIPE}/PP_USPrep_V2
#   export SNMC_ANALYSIS=${SNMC_PIPE}/Analysis_Combined_V2
#   sbatch RunAllFigures.sh
#
# S5MC is not included: Spatial5MC comes from PP_CGPrep, which these roots do not cover.
#
#   sbatch RunAllFigures.sh            everything
#   sbatch RunAllFigures.sh panels     only the stages that draw panels
#
# "panels" skips the two DataPrePrep stages, which build shared data and draw nothing.
# Use it to re-emit the figures from data already on disk, e.g. to add SVG output.

source ~/.bashrc
set -euo pipefail
: "${SNMC_ROOT:?source the repository config.sh first}"

export TMPDIR="${SNMC_TMP}"
mkdir -p "$TMPDIR"

MODE=${1:-all}
case "$MODE" in all|panels) ;; *) echo "usage: RunAllFigures.sh [all|panels]" >&2; exit 2;; esac

P=${SNMC_ROOT}/Scripts/Figures/Preprint

echo "PREPRINT = ${SNMC_PREPRINT}"
echo "USPREP   = ${SNMC_USPREP}"
echo "ANALYSIS = ${SNMC_ANALYSIS}"

# Job ids are the whitespace-only-then-digits lines the runners echo.
run() {  # run <dir>  -- .sh runners submit and return; .sbatch runners are the job
    local d=$1 f
    f=$(ls "$P/$d/Scripts/RunAll."{sh,sbatch} 2>/dev/null | head -1)
    case "$f" in
        *.sh)     bash "$f" ;;
        *.sbatch) (cd "$P" && sbatch --parsable "$f") ;;
    esac | tee /dev/stderr | { grep -oE '^[[:space:]]*[0-9]+[[:space:]]*$' || true; } \
        | tr -d ' \t' | tr '\n' ' '
}

wait_for() {  # wait_for <id>...
    local ids="$*"
    [ -z "$ids" ] && return 0
    echo ">> waiting on: $ids"
    while squeue -u "$USER" -h -j "${ids// /,}" 2>/dev/null | grep -q .; do sleep 60; done
    for j in $ids; do
        local st
        st=$(sacct -j "$j" --format=State -X -n 2>/dev/null | head -1 | tr -d ' ')
        [ "$st" = COMPLETED ] || echo "!! job $j ended $st"
    done
}

echo "=== stage 0: figures with no QC or DataPrePrep dependency ==="
S0=$(run ReadCountHistogram; run UsableReads)

if [ "$MODE" = all ]; then
  echo "=== stage 1: DataPrePrep pre-qc ==="
  S1=$(bash "$P/DataPrePrep/Scripts/RunAll.sh" pre-qc | tee /dev/stderr \
       | { grep -oE '^[[:space:]]*[0-9]+[[:space:]]*$' || true; } | tr -d ' \t' | tr '\n' ' ')
  wait_for $S1
else
  echo "=== stage 1 skipped (panels mode): DataPrePrep draws no figures ==="
fi

echo "=== stage 2: QC ==="
S2=$(run QC)
wait_for $S2

if [ "$MODE" = all ]; then
  echo "=== stage 3: DataPrePrep post-qc ==="
  S3=$(bash "$P/DataPrePrep/Scripts/RunAll.sh" post-qc | tee /dev/stderr \
       | { grep -oE '^[[:space:]]*[0-9]+[[:space:]]*$' || true; } | tr -d ' \t' | tr '\n' ' ')
  wait_for $S3
else
  echo "=== stage 3 skipped (panels mode) ==="
fi

echo "=== stage 4: the figure directories ==="
S4=""
for d in AssayComparison CellTypeCounts CovBoxplots CorrHeatmaps ExpressionData MarkerGenes \
         Microarray PubSeq SpikeIn; do
    S4="$S4 $(run "$d")"
done
wait_for $S0 $S4

echo "=== done ==="
