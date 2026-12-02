#!/bin/bash
# Submit the full v1 standardization on Stampede3: tests first, then one job per dataset that starts only
# if the tests job succeeded (afterok). Run on a login node from allele_perturbation_data/.
#   bash scripts/standardize/tacc/submit_all.sh TG-BIO250244 [dataset ...]
# Default datasets: ursu perturb_multiome pepseq gata1 superbseq crispr_multiome gotcha
set -euo pipefail
ALLOC="${1:?usage: submit_all.sh <allocation> [datasets...]}"; shift
DATASETS=("$@"); [ ${#DATASETS[@]} -eq 0 ] && DATASETS=(ursu perturb_multiome pepseq gata1 superbseq crispr_multiome gotcha)
cd "$(dirname "$0")/../../.."
mkdir -p metadata/slurm
J=scripts/standardize/tacc/convert.sbatch

# TACC's sbatch filter prints a banner on stdout even with --parsable: keep only the job id
submit() {
  local out id
  out=$(sbatch --parsable "$@")
  id=$(printf '%s\n' "$out" | grep -E '^[0-9]+(;.*)?$' | tail -n1 | cut -d';' -f1)
  [[ "$id" =~ ^[0-9]+$ ]] || { echo "could not parse a job id from sbatch output:" >&2; printf '%s\n' "$out" >&2; exit 1; }
  echo "$id"
}

TID=$(submit -A "$ALLOC" -p skx-dev -t 00:20:00 -J std_tests "$J" tests)
echo "tests job $TID"
JIDS=()
for d in "${DATASETS[@]}"; do
  case "$d" in pepseq) T=04:00:00 ;; superbseq) T=03:00:00 ;; *) T=02:00:00 ;; esac
  JID=$(submit -A "$ALLOC" -t "$T" -J "std_$d" --dependency=afterok:"$TID" "$J" "$d")
  JIDS+=("$JID")
  echo "$d job $JID (after $TID, limit $T)"
done
# link check + summary tables once every conversion succeeded (reports go to $SCRATCH/std_v1_reports)
LID=$(submit -A "$ALLOC" --dependency=afterok:$(IFS=:; echo "${JIDS[*]}") scripts/standardize/tacc/links.sbatch)
echo "links job $LID (after all dataset jobs)"
echo "monitor: squeue -u \$USER ; logs: metadata/slurm/std_v1_std_<dataset>_<jobid>.log"
