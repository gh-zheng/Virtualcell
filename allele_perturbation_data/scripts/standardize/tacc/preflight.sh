#!/bin/bash
# Pre-submission checks on Stampede3 (login node; read-only, seconds).
#   bash scripts/standardize/tacc/preflight.sh
# Prints: git state, Python env, inputs present with expected sizes, scratch/work space, allocation, queue limits.
set -uo pipefail
cd "$(dirname "$0")/../../.."
ok() { echo "  OK   $*"; }; bad() { echo "  FAIL $*"; FAILS=$((FAILS+1)); }
FAILS=0
echo "== git"
git log --oneline -1; [ -z "$(git status --porcelain -- scripts/standardize)" ] && ok "standardize code clean" || bad "uncommitted changes in scripts/standardize"
echo "== python env (${ALLELE_ENV:-$WORK/envs/allele_audit})"
ENV="${ALLELE_ENV:-$WORK/envs/allele_audit}"
if [ -x "$ENV/bin/python" ]; then
  "$ENV/bin/python" -c "import anndata, mudata, pyarrow, h5py, scipy, yaml; print('  OK   anndata', anndata.__version__, 'mudata', mudata.__version__)" || bad "env import failed"
else bad "env missing: run scripts/standardize/tacc/setup_env.sh"; fi
echo "== inputs (sizes vs manifest)"
tail -n +2 metadata/manifest_tacc_all.tsv | tr -d '\r' | while IFS=$'\t' read -r ds url dest exp; do
  [ -f "$dest" ] && [ "$(stat -c %s "$dest")" = "$exp" ] || echo "  MISSING/PARTIAL $dest"
done | head -20
echo "  (no MISSING lines = all 267 inputs complete)"
echo "== storage"
df -h "$SCRATCH" | tail -1
du -sh raw 2>/dev/null; du -sh standardized 2>/dev/null || echo "  standardized/ not yet created"
/usr/local/etc/taccinfo 2>/dev/null | sed -n '1,12p'
echo "  expected v1 output: ~35 GB (pilots ~27 GB + remaining datasets ~8 GB); \$SCRATCH has no quota but is purged"
echo "== queues"
sinfo -p skx,skx-dev -o "%P %l %D %c %m" 2>/dev/null | head -4
echo "== result: $FAILS failure(s)"
