#!/bin/bash
#SBATCH --job-name=brca2-cf-setup
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/colabfold/%x-%j.out
#SBATCH --error=logs/colabfold/%x-%j.err

# One-off: fetch the official ColabFold container and the AlphaFold2 weights
# into lab space. Needed because Nemo's ColabFold/1.5.2-foss-2022a-CUDA-11.7.0
# module is broken (depends on AlphaFold/2.3.4-foss-2022a-CUDA-11.7.0-ColabFold,
# which doesn't exist - checked on a ga100 node, Dec 2026).
#
# A batch job rather than the login node: the image is several GB and the
# login node kills interactive commands after 60s. Compute nodes have outbound
# internet (confirmed: ga103 reached api.colabfold.com).
#
#   sbatch slurm_jobs/00_setup_colabfold_container.sbatch
#
# Safe to re-run: skips the pull / download if already present.

set -euo pipefail

PROJECT_DIR="${SLURM_SUBMIT_DIR}"
cd "${PROJECT_DIR}"

APPTAINER_MODULE="${APPTAINER_MODULE:-Apptainer/1.4.2}"
CF_IMAGE="${CF_IMAGE:-docker://ghcr.io/sokrypton/colabfold:1.5.5-cuda12.2.2}"
CF_DIR="${CF_DIR:-${PROJECT_DIR}/tools/colabfold}"
SIF="${CF_DIR}/colabfold_1.5.5-cuda12.2.2.sif"
CACHE="${CF_DIR}/cache"   # AF2 weights end up in ${CACHE}/colabfold

# Apptainer's cache/tmp default to $HOME - 5GB quota, too small for this image.
export APPTAINER_CACHEDIR="${CF_DIR}/apptainer_cache"
export APPTAINER_TMPDIR="${CF_DIR}/apptainer_tmp"
mkdir -p "${CF_DIR}" "${CACHE}" "${APPTAINER_CACHEDIR}" "${APPTAINER_TMPDIR}"

echo "Host: $(hostname)  Started: $(date)"
ml purge
ml "${APPTAINER_MODULE}"
apptainer --version

if [[ -s "${SIF}" ]]; then
  echo "Image already present: ${SIF}"
else
  apptainer pull "${SIF}" "${CF_IMAGE}"
fi

# Weights: XDG_CACHE_HOME is where colabfold looks for them, both here and in
# 05_colabfold_shortlist.sbatch, so the two always agree.
apptainer exec -B "${CACHE}:/cache" --env XDG_CACHE_HOME=/cache "${SIF}" \
  python -m colabfold.download

apptainer exec "${SIF}" colabfold_batch --help | head -3
echo
echo "Weights:"
ls -la "${CACHE}/colabfold" | head -20
du -sh "${CF_DIR}"
echo "Finished: $(date)"
