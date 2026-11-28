#!/usr/bin/env bash
# =============================================================================
# TACC transfer plan for allele_perturbation_data  (target: Stampede3)
# -----------------------------------------------------------------------------
# Not executed from the local agent session: TACC needs password + 6-digit token,
# so remote steps are started by you after an interactive login. No credentials here.
#
# Recommended path (no local->TACC copy needed):
#   ssh ghzheng@stampede3.tacc.utexas.edu
#   cd $SCRATCH && git clone https://github.com/gh-zheng/Virtualcell.git
#   cd Virtualcell/allele_perturbation_data
#   bash scripts/tacc_download_all.sh check
#   bash scripts/tacc_download_all.sh submit <allocation>
#   bash scripts/tacc_download_all.sh status
#   bash scripts/tacc_download_all.sh verify
#
# Optional path: push files already downloaded locally (run LOCALLY in Git Bash):
#   bash scripts/TACC_TRANSFER_AND_DOWNLOAD.sh push
# One SSH master connection => one password/token prompt for the whole transfer.
# Afterwards, on TACC, `verify` compares every file with the sha256 recorded locally
# (metadata/download_provenance.tsv is committed to git).
# =============================================================================
set -uo pipefail
TACC="${TACC:-ghzheng@stampede3.tacc.utexas.edu}"
# remote checkout location; $SCRATCH is expanded on the remote side
REMOTE_ROOT="${REMOTE_ROOT:-\$SCRATCH/Virtualcell/allele_perturbation_data}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LOCAL_ROOT="${LOCAL_ROOT:-$(dirname "$SCRIPT_DIR")}"

push_local() {
  local cm="$HOME/.ssh/cm-tacc-$$"
  ssh -o ControlMaster=yes -o ControlPath="$cm" -o ControlPersist=2h -fN "$TACC" || {
    echo "ControlMaster failed (Windows OpenSSH lacks it); falling back to a single tar|ssh stream"; cm=""; }
  local opt=(); [ -n "$cm" ] && opt=(-o ControlPath="$cm")
  # stream complete local files only (one ssh session -> one MFA prompt)
  ( cd "$LOCAL_ROOT" && tar -cf - raw metadata/download_provenance.tsv ) \
    | ssh "${opt[@]}" "$TACC" "mkdir -p $REMOTE_ROOT && tar -C $REMOTE_ROOT -xf - && cd $REMOTE_ROOT && bash scripts/tacc_download_all.sh status"
  [ -n "$cm" ] && ssh -o ControlPath="$cm" -O exit "$TACC"
}

case "${1:-help}" in
  push) push_local ;;
  *) sed -n '2,22p' "$0" ;;
esac
