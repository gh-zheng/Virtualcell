#!/usr/bin/env bash
# =============================================================================
# TACC (Lonestar6 / Vista) download + transfer plan for allele_perturbation_data
# -----------------------------------------------------------------------------
# NOT executed from the local session: TACC requires password + 6-digit MFA token,
# so every remote step must be started by you in an interactive login.
# No credentials or tokens are stored here.
#
# Sections:
#   0. one-time: get the scripts/metadata onto TACC (git or rsync)
#   1. storage / quota / network checks on TACC
#   2. large-file downloads directly on TACC (fragments, optional 13 GB h5ad)
#   3. integrity checks (byte size, sha256, gzip/bgzip test, submitter MD5)
#   4. optional: copy already-downloaded local processed files to TACC
# =============================================================================
set -uo pipefail

TACC_USER=ghzheng
TACC_HOST=ls6.tacc.utexas.edu                 # or vista.tacc.utexas.edu
REMOTE_ROOT=/scratch/10119/ghzheng/allele_perturbation_data
# LOCAL_ROOT is only used by section 4 (run on the local Windows machine in Git Bash)
LOCAL_ROOT=/d/Stephen_lab/virtualcell/allele_perturbation_data

# -----------------------------------------------------------------------------
# 0. Put code + metadata on TACC (run ONE of these)
# -----------------------------------------------------------------------------
# (a) git: the repo should track scripts/, metadata/, audits/, reports/ only
#     (.gitignore excludes raw/ and processed/). On TACC:
#       cd /scratch/10119/ghzheng && git clone <your-repo-url> allele_perturbation_data
# (b) rsync from the local machine (prompts for password + token once):
#       rsync -av --progress -e ssh \
#         --include='scripts/***' --include='metadata/***' --exclude='*' \
#         "$LOCAL_ROOT/" "$TACC_USER@$TACC_HOST:$REMOTE_ROOT/"
#     Git Bash has no rsync by default; alternative: scp -r scripts metadata $TACC_USER@$TACC_HOST:$REMOTE_ROOT/

# -----------------------------------------------------------------------------
# 1. On TACC: storage, quota and network checks (login node is fine for these)
# -----------------------------------------------------------------------------
tacc_checks() {
  /usr/local/etc/taccinfo 2>/dev/null || echo "taccinfo not found"
  df -h "$SCRATCH" | tail -1
  lfs quota -u "$USER" "$SCRATCH" 2>/dev/null | head -5
  mkdir -p "$REMOTE_ROOT" && ls -la "$REMOTE_ROOT"
  # network: GEO must answer HTTP 200
  curl -sI https://ftp.ncbi.nlm.nih.gov/geo/series/GSE274nnn/GSE274113/suppl/filelist.txt | head -1
  echo "Needed for the full TACC manifest: ~111 GB (98 GB fragments + 13 GB optional h5ad)."
  echo "Scratch is purged by TACC after inactivity: keep scripts/metadata in git; data can be re-fetched."
}

# -----------------------------------------------------------------------------
# 2. Large downloads on TACC.
#    TACC asks that long-running transfers not monopolise login nodes. Run them as a batch job
#    (verify first that compute nodes have outbound internet: run `curl -sI https://ftp.ncbi.nlm.nih.gov`
#    inside an `idev` session). The downloader is resumable, so a killed job can simply be resubmitted.
# -----------------------------------------------------------------------------
write_sbatch() {
cat > "$REMOTE_ROOT/scripts/download_tacc.sbatch" <<EOF
#!/bin/bash
#SBATCH -J allele_dl
#SBATCH -o $REMOTE_ROOT/metadata/download_tacc.%j.log
#SBATCH -p normal
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 12:00:00
##SBATCH -A <your_allocation>
cd $REMOTE_ROOT
# one dataset group per job keeps provenance files separate; merge afterwards
FILTER=\${1:-.}
TAG=\${2:-all}
PROV_FILE=metadata/download_provenance.tacc_\$TAG.tsv \\
  bash scripts/download_manifest.sh metadata/manifest_tacc.tsv . "\$FILTER"
EOF
  echo "wrote $REMOTE_ROOT/scripts/download_tacc.sbatch"
}
# Submit (on TACC), highest value first:
#   sbatch scripts/download_tacc.sbatch '^PerturbMultiome_fragments$' multiome   # 45.4 GB
#   sbatch scripts/download_tacc.sbatch '^CAT_ATAC_fragments$' catatac           # 12.5 GB
#   sbatch scripts/download_tacc.sbatch '^GoT_ChA_fragments$' gotcha             # 39.8 GB
#   sbatch scripts/download_tacc.sbatch '^PEPseq_QC_h5ad_optional$' pepqc        # 13.3 GB, optional
# Small/quick alternative on a login node for a single file group (be considerate):
#   PROV_FILE=metadata/download_provenance.tacc_catatac.tsv \
#     bash scripts/download_manifest.sh metadata/manifest_tacc.tsv . '^CAT_ATAC_fragments$'

# -----------------------------------------------------------------------------
# 3. Integrity checks on TACC (after downloads)
# -----------------------------------------------------------------------------
integrity_checks() {
  cd "$REMOTE_ROOT" || return 1
  bash scripts/merge_provenance.sh .
  bash scripts/verify_checksums.sh .              # sha256 recorded at download time
  # gzip stream test for fragment files (catches truncated/corrupt archives)
  find raw -name '*fragments.tsv.gz' -print0 | xargs -0 -n1 -P4 sh -c 'gzip -t "$0" && echo "OK $0" || echo "BAD $0"'
  # submitter MD5 for the PEP-seq h5ad files (values from GSE349414_update_metadata.xlsx)
  echo "2459ec429f39631fc024121311db89a8  raw/PEPseq/GSE349414_PEPseq_HEK293T_PE7_singlecell_QC_filtered_normalized.h5ad" | md5sum -c - 2>/dev/null
}

# -----------------------------------------------------------------------------
# 4. Optional: copy local processed downloads to TACC (run LOCALLY in Git Bash)
#    Only needed if analysis moves to TACC; re-downloading on TACC is usually as fast.
# -----------------------------------------------------------------------------
push_local_processed() {
  # one SSH master connection => one MFA prompt for all transfers
  ssh -M -S ~/.ssh/tacc_cm -fN "$TACC_USER@$TACC_HOST"
  tar -C "$LOCAL_ROOT" -cf - raw/PEPseq raw/Ursu_KRAS_TP53 raw/Jorge_GATA1 raw/Superbseq \
      raw/PerturbMultiome raw/CAT_ATAC raw/GoT_ChA metadata/download_provenance.tsv \
    | ssh -S ~/.ssh/tacc_cm "$TACC_USER@$TACC_HOST" "mkdir -p $REMOTE_ROOT && tar -C $REMOTE_ROOT -xf -"
  ssh -S ~/.ssh/tacc_cm "$TACC_USER@$TACC_HOST" "cd $REMOTE_ROOT && bash scripts/verify_checksums.sh ."
  ssh -S ~/.ssh/tacc_cm -O exit "$TACC_USER@$TACC_HOST"
}

case "${1:-help}" in
  checks)    tacc_checks ;;
  sbatch)    write_sbatch ;;
  integrity) integrity_checks ;;
  push)      push_local_processed ;;
  *) echo "usage: bash TACC_TRANSFER_AND_DOWNLOAD.sh {checks|sbatch|integrity|push}"
     echo "  checks/sbatch/integrity: run on TACC;  push: run locally (Git Bash)";;
esac
