#!/usr/bin/env bash
# Re-verify downloaded files against sha256 values in a provenance table.
# Usage: bash verify_checksums.sh <DATA_ROOT> [PROV]
#   PROV default: metadata/download_provenance.tsv; on TACC use metadata/tacc_provenance.tsv.
# Only rows with status OK whose file exists on this machine are checked; missing files are
# counted separately (the tracked table also lists files downloaded on other machines).
set -uo pipefail
ROOT="$1"; PROV="${2:-$ROOT/metadata/download_provenance.tsv}"
bad=0; n=0; missing=0
while IFS=$'\t' read -r -u 3 ds url rel exp act status sha t; do
  [[ "$ds" == dataset || "$status" != OK ]] && continue
  f="$ROOT/$rel"
  if [ ! -f "$f" ]; then missing=$((missing+1)); continue; fi
  n=$((n+1)); got=$(sha256sum "$f" | cut -d' ' -f1)
  [[ "$got" == "$sha" ]] || { echo "MISMATCH $rel"; bad=$((bad+1)); }
done 3< <(tr -d '\r' < "$PROV")
echo "checked=$n mismatched=$bad not_present_here=$missing"; [ "$bad" -eq 0 ]
