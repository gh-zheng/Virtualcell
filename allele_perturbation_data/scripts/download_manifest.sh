#!/usr/bin/env bash
# Resumable, size-checked downloader driven by a TSV manifest.
#
# Manifest columns (header row required):
#   dataset<TAB>url<TAB>dest (relative to DATA_ROOT)<TAB>expected_bytes (blank/NA => HTTP HEAD)
#
# Usage:
#   bash download_manifest.sh <manifest.tsv> <DATA_ROOT> [dataset_filter_regex] [--dry-run]
#
# Integrity: GEO publishes no checksums for supplementary files, so a file is
# accepted only when its byte size equals the GEO filelist.txt / Content-Length value.
# A sha256 is recorded for every accepted file so copies (e.g. on TACC) can be
# re-verified with scripts/verify_checksums.sh.
#
# Provenance: <DATA_ROOT>/metadata/download_provenance.tsv holds ONE row per dest
# (latest attempt): dataset, url, dest, expected_bytes, actual_bytes, status, sha256, utc_time
#   status = OK | SIZE_MISMATCH | FAILED | DRY_RUN
# Failures are also appended to <DATA_ROOT>/metadata/download_failures.log.
#
# Works in Git Bash (Windows), Linux and TACC login/data-transfer nodes (curl only).
set -uo pipefail
MANIFEST="$1"; ROOT="$2"; FILTER="${3:-.}"; DRY="${4:-}"
# PROV_FILE may be overridden so several downloaders (disjoint dataset filters) can run in
# parallel without racing on one file; merge them afterwards with scripts/merge_provenance.sh
PROV="${PROV_FILE:-$ROOT/metadata/download_provenance.tsv}"
FAIL_LOG="$ROOT/metadata/download_failures.log"
HDR=$'dataset\turl\tdest\texpected_bytes\tactual_bytes\tstatus\tsha256\tutc_time'
[ -f "$PROV" ] || echo "$HDR" > "$PROV"

remote_size() { curl -sIL --max-time 60 "$1" | tr -d '\r' | awk 'tolower($1)=="content-length:"{s=$2} END{print s}'; }
fsize() { if [ -f "$1" ]; then stat -c %s "$1" 2>/dev/null || wc -c < "$1"; else echo 0; fi; }

record() {  # replace any previous row for this dest, then append the new one
  local rel="$3" tmp="$PROV.tmp.$$"   # args: dataset url dest ...
  awk -F'\t' -v d="$rel" 'NR==1 || $3!=d' "$PROV" > "$tmp" && mv "$tmp" "$PROV"
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$@" >> "$PROV"
}

n_ok=0; n_bad=0
# read via fd 3 so nothing inside the loop can consume the manifest; strip CR (CRLF manifests)
while IFS=$'\t' read -r -u 3 ds url rel exp; do
  ds="${ds%$'\r'}"; url="${url%$'\r'}"; rel="${rel%$'\r'}"; exp="${exp%$'\r'}"
  [[ -z "$ds" || "$ds" == \#* || "$ds" == dataset ]] && continue
  [[ "$ds" =~ $FILTER ]] || continue
  dest="$ROOT/$rel"; mkdir -p "$(dirname "$dest")"
  [[ -z "$exp" || "$exp" == NA ]] && exp=$(remote_size "$url")
  if [[ "$DRY" == --dry-run ]]; then
    echo "[dry] $ds $rel ($exp bytes)"; record "$ds" "$url" "$rel" "$exp" "$(fsize "$dest")" DRY_RUN NA "$(date -u +%FT%TZ)"
    continue
  fi
  have=$(fsize "$dest")
  # a local file larger than the remote one cannot be resumed: start over
  if [[ -n "$exp" && "$have" -gt "$exp" ]]; then echo "[reset] $rel larger than remote"; rm -f "$dest"; have=0; fi
  if [[ "$have" != "$exp" ]]; then
    echo "[get] $ds $rel ($have/$exp bytes)"
    for try in 1 2 3 4 5; do
      # --fail: never write an HTTP error page into the data file; -C -: resume
      curl -sS --fail -L --retry 5 --retry-delay 10 --connect-timeout 30 -C - -o "$dest" "$url" && break
      echo "  attempt $try failed; retrying"; sleep 15
    done
  else
    echo "[skip] $ds $rel already complete"
  fi
  act=$(fsize "$dest"); now=$(date -u +%FT%TZ)
  if [[ -n "$exp" && "$act" == "$exp" ]]; then
    prev=$(awk -F'\t' -v d="$rel" -v s="$act" '$3==d && $5==s && $6=="OK"{print $7}' "$PROV" | tail -1)
    sha=${prev:-$(sha256sum "$dest" | cut -d' ' -f1)}
    record "$ds" "$url" "$rel" "$exp" "$act" OK "$sha" "$now"; n_ok=$((n_ok+1))
  else
    st=$([[ "$act" == 0 ]] && echo FAILED || echo SIZE_MISMATCH)
    record "$ds" "$url" "$rel" "$exp" "$act" "$st" NA "$now"; n_bad=$((n_bad+1))
    echo "$now $st $rel expected=$exp actual=$act url=$url" >> "$FAIL_LOG"
  fi
done 3< "$MANIFEST"
echo "done: $MANIFEST filter=$FILTER ok=$n_ok not_ok=$n_bad"
