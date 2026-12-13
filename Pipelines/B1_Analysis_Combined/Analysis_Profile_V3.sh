#!/bin/bash
#SBATCH -J SNMC_B1_Analysis_V3
#SBATCH -p cpu_p
#SBATCH --qos=cpu_normal
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 24:00:00
#SBATCH -o Logs/controller_analysis_v3.out
#SBATCH -e Logs/controller_analysis_v3.err

source ~/.bashrc
set -euo pipefail
: "${SNMC_ROOT:?source the repository config.sh first}"

export TMPDIR="${SNMC_TMP}"
mkdir -p "$TMPDIR"

conda activate snakemake

snakemake \
  --directory ${SNMC_PIPE}/Analysis_Combined_V3 \
  --snakefile ${SNMC_ROOT}/Pipelines/B1_Analysis_Combined/Analysis.smk \
  --configfile ${SNMC_ROOT}/Pipelines/B1_Analysis_Combined/Configs/Config_Analysis_V3.yaml \
  --workflow-profile ${SNMC_ROOT}/Pipelines/B1_Analysis_Combined \
  --slurm-logdir ${SNMC_ROOT}/Pipelines/B1_Analysis_Combined/Logs/ \
  --cores 512 \
  --rerun-incomplete \
  --retries 3 \
  --rerun-triggers mtime \
  --latency-wait 60 \
  --scheduler greedy "$@"
