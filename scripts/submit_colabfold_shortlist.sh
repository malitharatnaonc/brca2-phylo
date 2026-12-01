#!/bin/bash
# Submit the ColabFold shortlist as one job array per length tier, each with
# its own time/memory. Run from the project root on Nemo:
#
#   MODE=pilot bash scripts/submit_colabfold_shortlist.sh   # 3 tasks, 1 model each
#   MODE=full  bash scripts/submit_colabfold_shortlist.sh   # everything
#
# Pilot = the first short chunk, the median mid task, and human BRCA2 (long
# tier, and needed anyway as the reference), 1 model each, written to
# results/structures/colabfold_pilot/ - colabfold_batch skips any query with
# a .done.txt, so pilot outputs in the main directory would never be topped
# up to NUM_MODELS.
#
# Time limits come from the 1 Dec 2026 pilot (A100-80GB, 3 recycles, per
# model): ~1.5 min at ~900 aa, 14 min at 2391 aa, 32 min at 3418 aa (human
# fits with unified memory). Scaled to NUM_MODELS=5 and the longest sequence
# per tier (3901 aa) with ~2x headroom. Peak host memory (seff): 21 GB at
# 965 aa, 29 GB at 2391 aa, 39 GB at 3418 aa. Pair activations grow ~L^2 and
# beyond the GPU's 80 GB the overflow lands in host RAM (unified memory), so
# the long tier keeps extra headroom for the 3901 aa task.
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
    short) echo "06:00:00 64G" ;;
    mid) echo "06:00:00 64G" ;;
    long) echo "12:00:00 128G" ;;
  esac
}

ids_for_tier() {
  awk -F'\t' -v t="$1" 'NR > 1 && $3 == t {print $1}' "${MANIFEST}" | paste -sd, -
}

submit() {  # tier, comma-separated task ids, num_models, output root
  local tier="$1" ids="$2" models="$3" out_root="$4"
  read -r time mem <<<"$(resources "${tier}")"
  local jobid
  jobid="$(sbatch --parsable --array="${ids}%${MAX_PARALLEL}" --time="${time}" --mem="${mem}" \
    --export=ALL,NUM_MODELS="${models}",SHORTLIST_DIR="${SHORTLIST_DIR}",OUT_ROOT="${out_root}" \
    slurm_jobs/05_colabfold_shortlist.sbatch)"
  echo "Submitted ${tier} tier: array job ${jobid}, tasks ${ids}, ${models} model(s), ${time}, ${mem} -> ${out_root}"
}

case "${MODE}" in
  pilot)
    short_id="$(awk -F'\t' 'NR > 1 && $3 == "short" {print $1; exit}' "${MANIFEST}")"
    mid_ids=($(awk -F'\t' 'NR > 1 && $3 == "mid" {print $1}' "${MANIFEST}"))
    mid_id="${mid_ids[$(( ${#mid_ids[@]} / 2 ))]}"
    human_chunk="$(grep -l "^>${HUMAN}$" "${SHORTLIST_DIR}"/chunks/*.fasta | xargs -n1 basename | sed 's/.fasta$//')"
    human_id="$(awk -F'\t' -v c="${human_chunk}" 'NR > 1 && $2 == c {print $1}' "${MANIFEST}")"
    submit short "${short_id}" 1 results/structures/colabfold_pilot
    submit mid "${mid_id}" 1 results/structures/colabfold_pilot
    submit long "${human_id}" 1 results/structures/colabfold_pilot
    ;;
  full)
    models="${NUM_MODELS:-5}"
    out_root="results/structures/colabfold_shortlist"
    # Pilot outputs from before the pilot got its own directory would be
    # skipped (not topped up) - refuse rather than silently keep 1 model.
    stale="$(grep -l '"num_models": 1,' "${out_root}"/*/config.json 2>/dev/null || true)"
    if [[ -n "${stale}" && "${models}" != "1" ]]; then
      echo "1-model (pilot) outputs found in ${out_root}:" >&2
      echo "${stale}" >&2
      echo "Move them aside first: mv ${out_root} results/structures/colabfold_pilot" >&2
      exit 1
    fi
    for tier in short mid long; do
      ids="$(ids_for_tier "${tier}")"
      [[ -n "${ids}" ]] && submit "${tier}" "${ids}" "${models}" "${out_root}"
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
