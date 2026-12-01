#!/bin/bash
# Submit the ColabFold shortlist as one job array per length tier, each with
# its own time/memory. Run from the project root on Nemo:
#
#   MODE=pilot bash scripts/submit_colabfold_shortlist.sh   # 3 tasks, 1 model each
#   MODE=full  bash scripts/submit_colabfold_shortlist.sh   # everything
#
# Pilot = the first short chunk, the median mid task, and human BRCA2 (long
# tier, and needed anyway as the reference) - run it first and check
# `seff` on each before spending GPU time on the rest. Full re-submits the
# pilot tasks too; colabfold_batch skips anything already finished, but
# note the pilot ran 1 model, so those get topped up to NUM_MODELS.
#
# MAX_PARALLEL caps concurrently running tasks per tier (ga100 is open
# access - be a good neighbour).

set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${PROJECT_DIR}"

MODE="${MODE:?Set MODE=pilot or MODE=full}"
SHORTLIST_DIR="${SHORTLIST_DIR:-data/processed/colabfold_shortlist}"
MANIFEST="${SHORTLIST_DIR}/manifest.tsv"
MAX_PARALLEL="${MAX_PARALLEL:-4}"
HUMAN="P51587"

if [[ ! -s "${MANIFEST}" ]]; then
  echo "Manifest not found: ${MANIFEST}" >&2
  echo "Build it on the laptop (scripts/build_colabfold_shortlist.py) and rsync" >&2
  echo "${SHORTLIST_DIR}/ up first - see the runbook." >&2
  exit 1
fi

resources() {  # tier -> "time mem"
  case "$1" in
    short) echo "12:00:00 64G" ;;
    mid) echo "24:00:00 128G" ;;
    long) echo "72:00:00 256G" ;;
  esac
}

ids_for_tier() {
  awk -F'\t' -v t="$1" 'NR > 1 && $3 == t {print $1}' "${MANIFEST}" | paste -sd, -
}

submit() {  # tier, comma-separated task ids, num_models
  local tier="$1" ids="$2" models="$3"
  read -r time mem <<<"$(resources "${tier}")"
  local jobid
  jobid="$(sbatch --parsable --array="${ids}%${MAX_PARALLEL}" --time="${time}" --mem="${mem}" \
    --export=ALL,NUM_MODELS="${models}",SHORTLIST_DIR="${SHORTLIST_DIR}" \
    slurm_jobs/05_colabfold_shortlist.sbatch)"
  echo "Submitted ${tier} tier: array job ${jobid}, tasks ${ids}, ${models} model(s), ${time}, ${mem}"
}

case "${MODE}" in
  pilot)
    short_id="$(awk -F'\t' 'NR > 1 && $3 == "short" {print $1; exit}' "${MANIFEST}")"
    mid_ids=($(awk -F'\t' 'NR > 1 && $3 == "mid" {print $1}' "${MANIFEST}"))
    mid_id="${mid_ids[$(( ${#mid_ids[@]} / 2 ))]}"
    human_chunk="$(grep -l "^>${HUMAN}$" "${SHORTLIST_DIR}"/chunks/*.fasta | xargs -n1 basename | sed 's/.fasta$//')"
    human_id="$(awk -F'\t' -v c="${human_chunk}" 'NR > 1 && $2 == c {print $1}' "${MANIFEST}")"
    submit short "${short_id}" 1
    submit mid "${mid_id}" 1
    submit long "${human_id}" 1
    ;;
  full)
    models="${NUM_MODELS:-3}"
    for tier in short mid long; do
      ids="$(ids_for_tier "${tier}")"
      [[ -n "${ids}" ]] && submit "${tier}" "${ids}" "${models}"
    done
    ;;
  *)
    echo "MODE must be pilot or full" >&2
    exit 1
    ;;
esac

echo
echo "Monitor: squeue -u ${USER}    Logs: logs/colabfold/"
echo "After each task: seff <jobid>_<taskid>  (wall time + memory -> sizing for the full run)"
