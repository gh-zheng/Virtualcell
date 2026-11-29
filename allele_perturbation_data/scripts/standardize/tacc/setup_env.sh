#!/bin/bash
# One-time Python environment for the standardization code on Stampede3 (run on a LOGIN node; light work).
# Creates the conda env from allele_perturbation_data/environment.yml at $ALLELE_ENV
# (default $WORK/envs/allele_audit). If conda is not available, installs Miniforge at $MINIFORGE_DIR
# (default $WORK/miniforge3; official conda-forge installer). Package caches go next to Miniforge
# (or to $CONDA_PKGS_DIRS if you set it), so nothing large lands in $HOME.
#
# To keep everything on $SCRATCH (no $WORK file-count use; move it after the runs finish):
#   export ALLELE_ENV=$SCRATCH/envs/allele_audit MINIFORGE_DIR=$SCRATCH/miniforge3
#   bash scripts/standardize/tacc/setup_env.sh
# Note: $SCRATCH is purged when files go unaccessed; recreate with this script if needed.
set -euo pipefail
cd "$(dirname "$0")/../../.."          # allele_perturbation_data/
ENV="${ALLELE_ENV:-$WORK/envs/allele_audit}"
MF="${MINIFORGE_DIR:-$WORK/miniforge3}"
if ! command -v conda >/dev/null 2>&1; then
  if [ ! -x "$MF/bin/conda" ]; then
    mkdir -p "$(dirname "$MF")"
    curl -fsSL -o "$(dirname "$MF")/Miniforge3.sh" https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
    bash "$(dirname "$MF")/Miniforge3.sh" -b -p "$MF"
  fi
  set +u; source "$MF/etc/profile.d/conda.sh"; set -u
  export CONDA_PKGS_DIRS="${CONDA_PKGS_DIRS:-$MF/pkgs}"
else
  set +u; source "$(conda info --base)/etc/profile.d/conda.sh"; set -u
  export CONDA_PKGS_DIRS="${CONDA_PKGS_DIRS:-$(dirname "$ENV")/.conda_pkgs}"
fi
mkdir -p "$(dirname "$ENV")"
if [ -d "$ENV" ] && [ "${UPDATE_ENV:-0}" != "1" ]; then
  echo "env exists at $ENV - not re-solving (set UPDATE_ENV=1 to update it)"
elif [ -d "$ENV" ]; then
  conda env update -p "$ENV" -f environment.yml
else
  conda env create -p "$ENV" -f environment.yml
fi
# activation hooks of some conda installs (TACC Intel oneAPI: mpivars.*.sh) use unset variables
set +u; conda activate "$ENV"; set -u
python -c "import anndata, mudata, pyarrow, h5py, scipy, pandas, yaml; print('env ok', anndata.__version__, mudata.__version__)"
echo "env: $ENV   miniforge (if installed here): $MF"
echo "for jobs and later shells:  export ALLELE_ENV=$ENV MINIFORGE_DIR=$MF   (e.g. add to ~/.bashrc)"
