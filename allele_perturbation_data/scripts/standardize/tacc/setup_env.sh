#!/bin/bash
# One-time Python environment for the standardization code on Stampede3 (run on a LOGIN node; light work).
# Creates $WORK/envs/allele_audit from allele_perturbation_data/environment.yml.
# If conda is not available, installs Miniforge into $WORK/miniforge3 (official conda-forge installer).
#   bash scripts/standardize/tacc/setup_env.sh
set -euo pipefail
cd "$(dirname "$0")/../../.."          # allele_perturbation_data/
ENV="${ALLELE_ENV:-$WORK/envs/allele_audit}"
if ! command -v conda >/dev/null 2>&1; then
  if [ ! -x "$WORK/miniforge3/bin/conda" ]; then
    curl -fsSL -o "$WORK/Miniforge3.sh" https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
    bash "$WORK/Miniforge3.sh" -b -p "$WORK/miniforge3"
  fi
  source "$WORK/miniforge3/etc/profile.d/conda.sh"
else
  source "$(conda info --base)/etc/profile.d/conda.sh"
fi
if [ -d "$ENV" ]; then
  conda env update -p "$ENV" -f environment.yml
else
  conda env create -p "$ENV" -f environment.yml
fi
conda activate "$ENV"
python -c "import anndata, mudata, pyarrow, h5py, scipy, pandas, yaml; print('env ok', anndata.__version__, mudata.__version__)"
echo "export ALLELE_ENV=$ENV   # add to ~/.bashrc if you like"
