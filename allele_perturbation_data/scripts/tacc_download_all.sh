#!/usr/bin/env bash
# =============================================================================
# Download EVERYTHING in metadata/manifest_tacc_all.tsv (267 files, ~131 GB) directly on TACC.
#   = all processed files from manifest_local.tsv (~20 GB)
#   + ATAC fragment archives and the optional 13 GB PEP-seq QC h5ad (~111 GB)
#
# Run ON TACC (LS6 or Vista) after an interactive login (password + TACC token).
# No credentials are stored here. Steps:
#   bash scripts/tacc_download_all.sh check            # storage / quota / network
#   bash scripts/tacc_download_all.sh submit <ALLOC>   # one Slurm job per dataset group
#   squeue -u $USER                                    # watch jobs
#   bash scripts/tacc_download_all.sh verify           # merge provenance + all integrity checks
#   bash scripts/tacc_download_all.sh status           # per-dataset OK / missing summary
# Resubmitting is safe: finished files are skipped, partial files resume.
# =============================================================================
set -uo pipefail
ROOT="${ROOT:-/scratch/10119/ghzheng/allele_perturbation_data}"
MAN=metadata/manifest_tacc_all.tsv
PARTITION="${PARTITION:-normal}"      # LS6: normal / development; Vista: gg (Grace CPU)
# dataset groups -> one job each (disjoint filters so provenance files never collide)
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
  cd "$ROOT" || { echo "missing $ROOT (clone/copy the repo there first)"; exit 1; }
  echo "== quota"; /usr/local/etc/taccinfo 2>/dev/null || lfs quota -u "$USER" "$SCRATCH" 2>/dev/null | head -5
  echo "== scratch free"; df -h "$SCRATCH" | tail -1
  echo "== need: $(awk -F'\t' 'NR>1{s+=$4} END{printf "%.1f GB", s/1e9}' $MAN) total"
  echo "== GEO reachable from this node?"; curl -sI --max-time 20 https://ftp.ncbi.nlm.nih.gov/geo/ | head -1 || echo "NO network"
  echo "== tools"; for t in curl sha256sum md5sum gzip; do command -v $t >/dev/null && echo "ok $t" || echo "MISSING $t"; done
  echo "Before 'submit', confirm compute nodes have outbound internet:"
  echo "  idev -p development -N 1 -t 00:10:00   then   curl -sI https://ftp.ncbi.nlm.nih.gov/geo/ | head -1"
}

submit() {
  local alloc="${1:?usage: submit <allocation/project>}"
  cd "$ROOT" || exit 1; mkdir -p metadata/slurm
  for g in "${GROUPS_[@]}"; do
    tag=${g%%:*}; filt=${g#*:}
    sbatch -J dl_$tag -p "$PARTITION" -N 1 -n 1 -t 24:00:00 -A "$alloc" \
      -o metadata/slurm/dl_$tag.%j.log \
      --wrap "cd $ROOT && PROV_FILE=metadata/download_provenance.tacc_$tag.tsv bash scripts/download_manifest.sh $MAN . '$filt'"
  done
}

verify() {
  cd "$ROOT" || exit 1
  bash scripts/merge_provenance.sh .
  bash scripts/verify_checksums.sh .
  echo "== submitter MD5 (PEP-seq h5ad)"
  [ -f raw/PEPseq/GSE349414_PEPseq_HEK293T_PE7_singlecell_all_cells_raw_counts.h5ad ] && \
    echo "77ef7ecdfeda9562d67d6a07d850ebb7  raw/PEPseq/GSE349414_PEPseq_HEK293T_PE7_singlecell_all_cells_raw_counts.h5ad" | md5sum -c -
  [ -f raw/PEPseq/GSE349414_PEPseq_HEK293T_PE7_singlecell_QC_filtered_normalized.h5ad ] && \
    echo "2459ec429f39631fc024121311db89a8  raw/PEPseq/GSE349414_PEPseq_HEK293T_PE7_singlecell_QC_filtered_normalized.h5ad" | md5sum -c -
  echo "== gzip stream test (fragments, mtx, csv)"
  find raw -name '*.gz' -print0 | xargs -0 -n1 -P4 sh -c 'gzip -t "$0" 2>/dev/null || echo "BAD $0"'
  echo "(no BAD lines = all gzip streams intact)"
}

status() {
  cd "$ROOT" || exit 1
  awk -F'\t' 'NR==FNR{if(FNR>1) st[$3]=$6; next} FNR>1{n[$1]++; if(st[$3]=="OK") ok[$1]++; else bad[$1]++}
    END{printf "%-28s %6s %6s %6s\n","dataset","files","OK","notOK"; for(d in n) printf "%-28s %6d %6d %6d\n",d,n[d],ok[d],bad[d]}' \
    <(cat metadata/download_provenance*.tsv 2>/dev/null) $MAN | sort
}

case "${1:-}" in
  check) check ;; submit) submit "${2:-}" ;; verify) verify ;; status) status ;;
  *) sed -n '2,16p' "$0" ;;
esac
