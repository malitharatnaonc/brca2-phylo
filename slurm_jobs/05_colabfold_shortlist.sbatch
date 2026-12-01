#!/bin/bash
#SBATCH --job-name=brca2-cf-shortlist
#SBATCH --partition=ga100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/colabfold/%x-%A_%a.out
#SBATCH --error=logs/colabfold/%x-%A_%a.err

# One array task = one chunk of the ColabFold shortlist (see
# scripts/build_colabfold_shortlist.py). Submit through
# scripts/submit_colabfold_shortlist.sh, which sets --array, --time and
# --mem per length tier - don't sbatch this directly unless you know which
# task ids you want.
#
# MSAs come from the public ColabFold MMseqs2 server (colabfold_batch's
# default), so the GPU node needs outbound HTTPS to api.colabfold.com - check
# that first (runbook). Re-running a task is safe: colabfold_batch skips
# queries that already have a .done.txt in the output directory.

set -euo pipefail

PROJECT_DIR="${SLURM_SUBMIT_DIR}"
cd "${PROJECT_DIR}"

COLABFOLD_MODULE="${COLABFOLD_MODULE:-ColabFold/1.5.2-foss-2022a-CUDA-11.7.0}"
SHORTLIST_DIR="${SHORTLIST_DIR:-data/processed/colabfold_shortlist}"
OUT_ROOT="${OUT_ROOT:-results/structures/colabfold_shortlist}"
NUM_MODELS="${NUM_MODELS:-3}"
NUM_RECYCLE="${NUM_RECYCLE:-3}"

line="$(awk -F'\t' -v id="${SLURM_ARRAY_TASK_ID}" 'NR > 1 && $1 == id' "${SHORTLIST_DIR}/manifest.tsv")"
if [[ -z "${line}" ]]; then
  echo "No task ${SLURM_ARRAY_TASK_ID} in ${SHORTLIST_DIR}/manifest.tsv" >&2
  exit 1
fi
chunk="$(cut -f2 <<<"${line}")"
tier="$(cut -f3 <<<"${line}")"
max_len="$(cut -f5 <<<"${line}")"
IN="${SHORTLIST_DIR}/chunks/${chunk}.fasta"
OUT="${OUT_ROOT}/${chunk}"
mkdir -p "${OUT}"

echo "Job ${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}  chunk ${chunk}  tier ${tier}  max_len ${max_len}"
echo "Host: $(hostname)  Started: $(date)  models: ${NUM_MODELS}  recycles: ${NUM_RECYCLE}"
grep "^>" "${IN}"

# Long sequences don't fit in GPU memory alone; ColabFold's documented
# workaround lets JAX spill into host RAM (hence the larger --mem for these
# tiers in the submit script).
if [[ "${tier}" != "short" ]]; then
  export TF_FORCE_UNIFIED_MEMORY=1
  export XLA_PYTHON_CLIENT_MEM_FRACTION=4.0
fi

ml purge
ml "${COLABFOLD_MODULE}"
nvidia-smi --query-gpu=name,memory.total --format=csv

colabfold_batch \
  --model-type alphafold2_ptm \
  --num-models "${NUM_MODELS}" \
  --num-recycle "${NUM_RECYCLE}" \
  "${IN}" "${OUT}"

echo "Finished: $(date)"
echo "Efficiency: seff ${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
