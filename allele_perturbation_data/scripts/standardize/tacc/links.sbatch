#!/bin/bash
# Stampede3 batch job: end-to-end link check + summary tables over all standardized v1 outputs (read-only on them).
#   sbatch -A TG-BIO250244 [--dependency=afterok:<ids>] scripts/standardize/tacc/links.sbatch
# Writes to $REPORT_ROOT (default $SCRATCH/std_v1_reports), outside the git checkout so `git pull` stays clean.
# Exits non-zero if an expected dataset is missing, a validation failed, or any link is broken.
#SBATCH -J std_links
#SBATCH -p skx
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 01:00:00
#SBATCH -o metadata/slurm/std_v1_%x_%j.log
set -eo pipefail
ROOT="${ROOT:-$SLURM_SUBMIT_DIR}"
OUT="${OUT:-$ROOT/standardized/v1}"
REPORT_ROOT="${REPORT_ROOT:-$SCRATCH/std_v1_reports}"
ENV="${ALLELE_ENV:-$WORK/envs/allele_audit}"
cd "$ROOT"
mkdir -p "$REPORT_ROOT/reports/standardization_v1"
set +u
source "$(conda info --base 2>/dev/null || echo "${MINIFORGE_DIR:-$WORK/miniforge3}")/etc/profile.d/conda.sh"
conda activate "$ENV"
echo "host=$(hostname) commit=$(git rev-parse --short HEAD 2>/dev/null) out=$OUT reports=$REPORT_ROOT"
python -I scripts/standardize/build_reports.py "$REPORT_ROOT" "$OUT"
/usr/bin/time -v python -I scripts/standardize/validate_links.py "$REPORT_ROOT/reports/standardization_v1" "$OUT"
echo "finished $(date -u +%FT%TZ)"
