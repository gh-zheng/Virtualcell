#!/usr/bin/env bash
# Merge per-job provenance files (metadata/download_provenance.*.tsv) into
# metadata/download_provenance.tsv, keeping the latest row per dest.
set -euo pipefail
ROOT="$1"; OUT="$ROOT/metadata/download_provenance.tsv"
{ head -1 "$OUT"; tail -q -n +2 "$OUT" "$ROOT"/metadata/download_provenance.*.tsv 2>/dev/null \
  | sort -t$'\t' -k3,3 -k8,8 | awk -F'\t' '{last[$3]=$0} END{for(k in last) print last[k]}' | sort -t$'\t' -k1,1 -k3,3; } > "$OUT.tmp"
mv "$OUT.tmp" "$OUT"; rm -f "$ROOT"/metadata/download_provenance.*.tsv
echo "merged rows: $(( $(wc -l < "$OUT") - 1 ))"
