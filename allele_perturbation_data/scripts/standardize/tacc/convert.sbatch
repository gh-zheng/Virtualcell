#!/bin/bash
# Stampede3 batch job: run one v1 standardization converter on a compute node.
#   sbatch -A TG-BIO250244 scripts/standardize/tacc/convert.sbatch <dataset>
#   <dataset> = tests | ursu | perturb_multiome | pepseq | gata1 | superbseq | crispr_multiome | gotcha
# Inputs : $ROOT/raw (existing downloads, read-only)    Outputs: $ROOT/standardized/v1/<dataset_id>/
# Env    : conda env created by scripts/standardize/tacc/setup_env.sh (path in $ALLELE_ENV)
# Each job re-runs the synthetic tests first and exits non-zero if they or the converter's validation fail.
#SBATCH -J std_v1
#SBATCH -p skx
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 08:00:00
#SBATCH -o metadata/slurm/std_v1_%x_%j.log
set -euo pipefail
DATASET="${1:?usage: sbatch convert.sbatch <tests|ursu|perturb_multiome|pepseq|gata1|superbseq|crispr_multiome|gotcha>}"
ROOT="${ROOT:-$SLURM_SUBMIT_DIR}"
OUT="${OUT:-$ROOT/standardized/v1}"
ENV="${ALLELE_ENV:-$WORK/envs/allele_audit}"
cd "$ROOT"
mkdir -p "$OUT" metadata/slurm
# conda activation hooks of some installs (e.g. TACC's Intel oneAPI conda: mpivars.*.sh) reference unset
# variables, so strict mode is relaxed only around activation
set +u
source "$(conda info --base 2>/dev/null || echo "${MINIFORGE_DIR:-$WORK/miniforge3}")/etc/profile.d/conda.sh"
conda activate "$ENV"
set -u
python -c "import sys; print('python', sys.executable)"
export OMP_NUM_THREADS=4 HDF5_USE_FILE_LOCKING=FALSE
TIMECMD=""; [ -x /usr/bin/time ] && TIMECMD="/usr/bin/time -v"   # peak RSS in log when available
echo "host=$(hostname) dataset=$DATASET root=$ROOT out=$OUT env=$ENV commit=$(git rev-parse --short HEAD 2>/dev/null)"
echo "node memory: $(free -g | awk '/Mem:/{print $2" GB total, "$7" GB available"}')  cores: $(nproc)"
$TIMECMD python -I scripts/standardize/tests/run_tests.py
PY="$TIMECMD python -I scripts/standardize"
case "$DATASET" in
  tests) ;;
  ursu)             $PY/convert_ursu.py "$ROOT" "$OUT" --genes KRAS TP53 ;;
  perturb_multiome) $PY/convert_perturb_multiome.py "$ROOT" "$OUT" ;;
  pepseq)           $PY/convert_pepseq.py "$ROOT" "$OUT" ;;
  gata1)            $PY/convert_gata1_gse215253.py "$ROOT" "$OUT" ;;
  crispr_multiome)  $PY/convert_crispr_multiome_gse288996.py "$ROOT" "$OUT" ;;
  gotcha)           $PY/convert_gotcha_gse203251.py "$ROOT" "$OUT" ;;
  superbseq)
    # extract the GEO archive outside raw/ (raw stays read-only); idempotent
    EXT=processed/Superbseq_extracted
    if [ ! -f "$EXT/.complete" ]; then
      mkdir -p "$EXT" && tar -xf raw/Superbseq/GSE314191_RAW.tar -C "$EXT" && touch "$EXT/.complete"
    fi
    SUPERB_EXTRACTED="$EXT" $PY/convert_superbseq_gse314191.py "$ROOT" "$OUT" ;;
  *) echo "unknown dataset $DATASET"; exit 2 ;;
esac
echo "finished $(date -u +%FT%TZ)"
