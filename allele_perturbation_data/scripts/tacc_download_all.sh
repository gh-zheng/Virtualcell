#!/usr/bin/env bash
# =============================================================================
# Download EVERYTHING in metadata/manifest_tacc_all.tsv (267 files, ~131 GB) directly on TACC.
#   = all processed files from manifest_local.tsv (~20 GB)
#   + ATAC fragment archives and the optional 13 GB PEP-seq QC h5ad (~111 GB)
#
# Target system: Stampede3 (ssh ghzheng@stampede3.tacc.utexas.edu); also works on LS6/Vista
# with PARTITION set accordingly. No credentials are stored here.
#
#   cd $SCRATCH && git clone https://github.com/gh-zheng/Virtualcell.git
#   cd Virtualcell/allele_perturbation_data
#   bash scripts/tacc_download_all.sh check            # storage / quota / network / tools
#   bash scripts/tacc_download_all.sh submit <ALLOC>   # one Slurm job per dataset group
#   squeue -u $USER                                    # watch jobs
#   bash scripts/tacc_download_all.sh status           # per-dataset OK / not-OK summary
#   bash scripts/tacc_download_all.sh verify           # merge provenance + integrity checks
# Resubmitting is safe: finished files are skipped, partial files resume.
#
# ROOT defaults to the allele_perturbation_data directory containing this script,
# so the data land next to the cloned code (raw/ and processed/ are git-ignored).
# =============================================================================
set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="${ROOT:-$(dirname "$SCRIPT_DIR")}"
MAN=metadata/manifest_tacc_all.tsv
# Stampede3 CPU queues: skx (48 h max), icx, spr; skx-dev for <=2 h tests.
# LS6: normal / development.  Vista: gg.
PARTITION="${PARTITION:-skx}"
WALLTIME="${WALLTIME:-24:00:00}"
# dataset groups -> one job each (disjoint filters, so provenance files never collide)
GROUPS_=(
  "pepseq:^(PEPseq|PEPseq_gDNA)$"
  "ursu:^Ursu$"
  "gata1:^(GATA1|Superbseq)$"
  "multiome:^(PerturbMultiome|CAT_ATAC|GoT_ChA)$"
  "frag_multiome:^PerturbMultiome_fragments$"
  "frag_catatac:^CAT_ATAC_fragments$"
  "frag_gotcha:^GoT_ChA_fragments$"
  "pepseq_qc:^PEPseq_QC_h5ad_optional$"
)

check() {
  cd "$ROOT" || exit 1
  echo "ROOT=$ROOT  host=$(hostname)"
  case "$ROOT" in "$SCRATCH"*) ;; *) echo "WARNING: ROOT is not under \$SCRATCH ($SCRATCH); ~131 GB will not fit in \$HOME/\$WORK quotas";; esac
  echo "== allocations / quotas"; /usr/local/etc/taccinfo 2>/dev/null || echo "(taccinfo unavailable)"
  echo "== scratch filesystem"; df -h "$SCRATCH" | tail -1
  echo "== need: $(awk -F'\t' 'NR>1{s+=$4} END{printf "%.1f GB", s/1e9}' $MAN) total, $(awk -F'\t' 'NR>1 && $1!~/fragments|optional/{s+=$4} END{printf "%.1f GB", s/1e9}' $MAN) without fragments/optional"
  echo "== GEO reachable from this node?"; curl -sI --max-time 20 https://ftp.ncbi.nlm.nih.gov/geo/ | head -1 || echo "NO network"
  echo "== tools"; for t in curl sha256sum md5sum gzip sbatch; do command -v $t >/dev/null && echo "ok $t" || echo "MISSING $t"; done
  echo "Confirm compute nodes have outbound internet before 'submit':"
  echo "  idev -p skx-dev -N 1 -n 1 -t 00:10:00     then:  curl -sI https://ftp.ncbi.nlm.nih.gov/geo/ | head -1 ; exit"
  echo "Scratch is purged when files go unaccessed (TACC policy); code/metadata live in git."
}

submit() {
  local alloc="${1:?usage: submit <allocation/project, see taccinfo>}"
  cd "$ROOT" || exit 1; mkdir -p metadata/slurm
  for g in "${GROUPS_[@]}"; do
    tag=${g%%:*}; filt=${g#*:}
    sbatch -J dl_$tag -p "$PARTITION" -N 1 -n 1 -t "$WALLTIME" -A "$alloc" \
      -o metadata/slurm/dl_$tag.%j.log \
      --wrap "cd $ROOT && PROV_FILE=metadata/download_provenance.tacc_$tag.tsv bash scripts/download_manifest.sh $MAN . '$filt'"
  done
}

verify() {
  cd "$ROOT" || exit 1
  # TACC rows go to the git-ignored metadata/tacc_provenance.tsv; the tracked
  # metadata/download_provenance.tsv is only read, so `git pull --ff-only` stays conflict-free.
  bash scripts/merge_provenance.sh . metadata/tacc_provenance.tsv
  bash scripts/verify_checksums.sh . metadata/tacc_provenance.tsv
  echo "== cross-machine check: TACC sha256 vs locally recorded sha256 (same file, two downloads)"
  awk -F'\t' 'NR==FNR{if($6=="OK") l[$3]=$7; next} $6=="OK" && ($3 in l){n++; if(l[$3]!=$7){bad++; print "DIFFERS " $3}}
    END{printf "compared=%d differing=%d\n", n, bad+0}' metadata/download_provenance.tsv metadata/tacc_provenance.tsv
  [ -z "$(git status --porcelain -- . 2>/dev/null)" ] && echo "git checkout clean (pull will fast-forward)" \
    || { echo "WARNING: tracked files changed on this machine:"; git status --short -- .; }
  echo "== submitter MD5 (PEP-seq h5ad)"
  awk -F'\t' 'NR>1{print $2"  "$1}' metadata/expected_md5.tsv | while read -r line; do
    f=${line#*  }; [ -f "$f" ] && echo "$line" | md5sum -c -; done
  [ -f raw/PEPseq/GSE349414_PEPseq_HEK293T_PE7_singlecell_QC_filtered_normalized.h5ad ] && \
    echo "2459ec429f39631fc024121311db89a8  raw/PEPseq/GSE349414_PEPseq_HEK293T_PE7_singlecell_QC_filtered_normalized.h5ad" | md5sum -c -
  echo "== gzip stream test (all .gz under raw/)"
  local bad
  bad=$(find raw -name '*.gz' -print0 | xargs -0 -n1 -P4 sh -c 'gzip -t "$0" 2>/dev/null || echo "BAD $0"')
  [ -n "$bad" ] && echo "$bad"
  echo "gzip BAD files: $(printf '%s' "$bad" | grep -c '^BAD' || true)"
  echo "(known: GSM8443612_rep2_atac_fragments.tsv.gz is truncated in the GEO source itself)"
}

status() {
  # judged from files actually on THIS machine (byte size == manifest), not from the provenance
  # table, which is committed to git and therefore also lists files downloaded elsewhere
  cd "$ROOT" || exit 1
  printf "%-28s %6s %9s %8s %9s\n" dataset files complete missing partial
  tail -n +2 $MAN | tr -d '\r' | while IFS=$'\t' read -r ds url dest exp; do
    if [ ! -f "$dest" ]; then echo "$ds missing"
    elif [ "$(stat -c %s "$dest")" = "$exp" ]; then echo "$ds complete"
    else echo "$ds partial"; fi
  done | awk '{n[$1]++; c[$1,$2]++} END{for(d in n) printf "%-28s %6d %9d %8d %9d\n",d,n[d],c[d,"complete"],c[d,"missing"],c[d,"partial"]}' | sort
}

case "${1:-}" in
  check) check ;; submit) submit "${2:-}" ;; verify) verify ;; status) status ;;
  *) sed -n '2,22p' "$0" ;;
esac
