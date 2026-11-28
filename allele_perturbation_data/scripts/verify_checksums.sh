#!/usr/bin/env bash
# Re-verify downloaded files against the sha256 values recorded in download_provenance.tsv.
# Use after copying the data tree to another machine (e.g. TACC scratch).
# Usage: bash verify_checksums.sh <DATA_ROOT>
set -uo pipefail
ROOT="$1"; PROV="$ROOT/metadata/download_provenance.tsv"
bad=0; n=0
while IFS=$'\t' read -r -u 3 ds url rel exp act status sha t; do
  [[ "$ds" == dataset || "$status" != OK ]] && continue
  n=$((n+1)); f="$ROOT/$rel"
  if [ ! -f "$f" ]; then echo "MISSING  $rel"; bad=$((bad+1)); continue; fi
  got=$(sha256sum "$f" | cut -d' ' -f1)
  [[ "$got" == "$sha" ]] || { echo "MISMATCH $rel"; bad=$((bad+1)); }
done 3< <(tr -d '\r' < "$PROV")
echo "checked=$n problems=$bad"; [ "$bad" -eq 0 ]
