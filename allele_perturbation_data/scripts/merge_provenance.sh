#!/usr/bin/env bash
# Merge per-job provenance files (metadata/download_provenance.<tag>.tsv) into one table,
# keeping the latest row per dest, then remove the merged per-job files.
#
# Usage: bash merge_provenance.sh <DATA_ROOT> [OUT]
#   OUT default: metadata/download_provenance.tsv  (tracked in git; merge into it ONLY on the
#                machine that commits, i.e. the local workstation)
#   On TACC use OUT=metadata/tacc_provenance.tsv (git-ignored), so the checkout stays clean and
#   `git pull --ff-only` never conflicts. tacc_download_all.sh verify does this automatically.
set -euo pipefail
ROOT="$1"; OUT="${2:-$ROOT/metadata/download_provenance.tsv}"
HDR=$'dataset\turl\tdest\texpected_bytes\tactual_bytes\tstatus\tsha256\tutc_time'
shopt -s nullglob
parts=()
for f in "$ROOT"/metadata/download_provenance.*.tsv; do [ "$f" -ef "$OUT" ] || parts+=("$f"); done
src=(); [ -f "$OUT" ] && src+=("$OUT"); src+=("${parts[@]}")
{ echo "$HDR"
  [ ${#src[@]} -gt 0 ] && tail -q -n +2 "${src[@]}" | tr -d '\r' \
    | sort -t$'\t' -k3,3 -k8,8 | awk -F'\t' '$3!=""{last[$3]=$0} END{for(k in last) print last[k]}' | sort -t$'\t' -k1,1 -k3,3
} > "$OUT.tmp"
mv "$OUT.tmp" "$OUT"
[ ${#parts[@]} -gt 0 ] && rm -f "${parts[@]}"
echo "merged ${#parts[@]} per-job file(s) into $OUT: $(( $(wc -l < "$OUT") - 1 )) rows"
