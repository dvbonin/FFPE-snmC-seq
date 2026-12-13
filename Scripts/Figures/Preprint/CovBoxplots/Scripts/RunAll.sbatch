#!/bin/bash
#SBATCH -p cpu_p
#SBATCH --qos=cpu_normal
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 00:20:00
#SBATCH -o Logs/RunAll_%j.log
#SBATCH -e Logs/RunAll_%j.log
set -euo pipefail
: "${SNMC_ROOT:?source the repository config.sh first}"

# R and python both put scratch files under TMPDIR; without this they fall back to
# /tmp on the compute node, which fills up and fails the job with errors like
# "cannot create 'R_TempDir'".
export TMPDIR="${SNMC_TMP}"
mkdir -p "$TMPDIR"

# NOTE: SLURM opens the -o/-e log file before this script runs, so
# Scripts/Figures/Preprint/Logs must already exist (RunAllFigures.sh submits from there).
#
# Reads the well_stats copies with passes_cpg_qc filled in, which the QC directory
# writes to QC/Data/WellStats (QC/Scripts/ApplyQCToWellStats.R).

ROOT=${SNMC_PREPRINT}/CovBoxplots
SCRIPTS=${SNMC_ROOT}/Scripts/Figures/Preprint/CovBoxplots/Scripts
R_ENV=${SNMC_ENV_R}

"$R_ENV/bin/Rscript" "$SCRIPTS/PlotCovBoxplots.R" \
  --output-qc-passed "$ROOT/Output/CovBoxplots_FirstPrep_QCPassed.png" \
  --output-all-wells "$ROOT/Output/CovBoxplots_FirstPrep_AllWells.png"

echo "Done."
