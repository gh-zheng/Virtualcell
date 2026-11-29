#!/bin/bash
# Stampede3 batch job: run one v1 standardization converter on a compute node.
#   sbatch -A TG-BIO250244 scripts/standardize/tacc/convert.sbatch <dataset>
#   <dataset> = tests | ursu | perturb_multiome | pepseq
# Inputs : $ROOT/raw (existing downloads, read-only)    Outputs: $ROOT/standardized/v1/<dataset_id>/
# Env    : conda env created by scripts/standardize/tacc/setup_env.sh (path in $ALLELE_ENV)
#SBATCH -J std_v1
#SBATCH -p skx
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 08:00:00
#SBATCH -o metadata/slurm/std_v1_%x_%j.log
set -euo pipefail
DATASET="${1:?usage: sbatch convert.sbatch <tests|ursu|perturb_multiome|pepseq>}"
ROOT="${ROOT:-$SLURM_SUBMIT_DIR}"
OUT="${OUT:-$ROOT/standardized/v1}"
ENV="${ALLELE_ENV:-$WORK/envs/allele_audit}"
cd "$ROOT"
mkdir -p "$OUT" metadata/slurm
source "$(conda info --base 2>/dev/null || echo "$WORK/miniforge3")/etc/profile.d/conda.sh"
conda activate "$ENV"
export OMP_NUM_THREADS=4 HDF5_USE_FILE_LOCKING=FALSE
TIMECMD=""; [ -x /usr/bin/time ] && TIMECMD="/usr/bin/time -v"   # peak RSS in log when available
echo "host=$(hostname) dataset=$DATASET root=$ROOT out=$OUT env=$ENV commit=$(git rev-parse --short HEAD 2>/dev/null)"
$TIMECMD python -I scripts/standardize/tests/run_tests.py
case "$DATASET" in
  tests) ;;
  ursu) $TIMECMD python -I scripts/standardize/convert_ursu.py "$ROOT" "$OUT" --genes KRAS TP53 ;;
  perturb_multiome) $TIMECMD python -I scripts/standardize/convert_perturb_multiome.py "$ROOT" "$OUT" ;;
  pepseq) $TIMECMD python -I scripts/standardize/convert_pepseq.py "$ROOT" "$OUT" ;;
  *) echo "unknown dataset $DATASET"; exit 2 ;;
esac
echo "finished $(date -u +%FT%TZ)"
