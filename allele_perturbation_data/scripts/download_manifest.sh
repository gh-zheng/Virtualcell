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
# Safety:
#   * resume is done by THIS loop (curl -C - per attempt, offset recomputed every time);
#     curl's own --retry is not used because combined with -C - it can append duplicate bytes
#   * a file that ends up larger than expected is deleted and fetched again
#   * a per-file lock directory (<dest>.lock.d) stops two downloaders writing the same file;
#     a lock is treated as stale when neither it nor the partial file changed for 30 min
#
# Provenance: one row per dest (latest attempt) in $PROV_FILE
# (default <DATA_ROOT>/metadata/download_provenance.tsv):
#   dataset, url, dest, expected_bytes, actual_bytes, status, sha256, utc_time
#   status = OK | SIZE_MISMATCH | FAILED | LOCKED | DRY_RUN
# Failures are also appended to <DATA_ROOT>/metadata/download_failures.log.
# PROV_FILE can be overridden so several downloaders (disjoint dataset filters) run in
# parallel without racing on one file; merge afterwards with scripts/merge_provenance.sh.
#
# Works in Git Bash (Windows), Linux and TACC nodes (needs curl, sha256sum, stat).
set -uo pipefail
MANIFEST="$1"; ROOT="$2"; FILTER="${3:-.}"; DRY="${4:-}"
# On TACC ($TACC_SYSTEM is set by TACC) never default to the git-tracked table: write a
# git-ignored per-system file instead so the checkout stays clean for `git pull --ff-only`.
if [ -n "${TACC_SYSTEM:-}" ]; then DEFAULT_PROV="$ROOT/metadata/download_provenance.$TACC_SYSTEM.tsv"
else DEFAULT_PROV="$ROOT/metadata/download_provenance.tsv"; fi
PROV="${PROV_FILE:-$DEFAULT_PROV}"
FAIL_LOG="$ROOT/metadata/download_failures.log"
HDR=$'dataset\turl\tdest\texpected_bytes\tactual_bytes\tstatus\tsha256\tutc_time'
MAX_ATTEMPTS="${MAX_ATTEMPTS:-12}"
[ -f "$PROV" ] || echo "$HDR" > "$PROV"

remote_size() { curl -sIL --max-time 60 "$1" | tr -d '\r' | awk 'tolower($1)=="content-length:"{s=$2} END{print s}'; }
fsize() { if [ -f "$1" ]; then stat -c %s "$1" 2>/dev/null || wc -c < "$1"; else echo 0; fi; }
age() { local m; m=$(stat -c %Y "$1" 2>/dev/null || echo 0); echo $(( $(date +%s) - m )); }

record() {  # args: dataset url dest expected actual status sha time ; keeps one row per dest
  local rel="$3" tmp="$PROV.tmp.$$"
  awk -F'\t' -v d="$rel" 'NR==1 || $3!=d' "$PROV" > "$tmp" && mv "$tmp" "$PROV"
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$@" >> "$PROV"
}

LOCK=""
release() { [ -n "$LOCK" ] && rm -rf "$LOCK"; LOCK=""; }
trap release EXIT INT TERM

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

  # ---- per-file lock (complete files need no lock) ----
  lock="$dest.lock.d"
  if [[ "$(fsize "$dest")" == "$exp" && ! -d "$lock" ]]; then
    :   # complete; fall through to the skip + provenance branch below without locking
  elif ! mkdir "$lock" 2>/dev/null; then
    ref="$lock"; [ -f "$dest" ] && ref="$dest"
    if [ "$(age "$ref")" -gt 1800 ]; then echo "[stale-lock] $rel"; rm -rf "$lock"; mkdir "$lock" 2>/dev/null || true
    else echo "[locked] $rel is being downloaded by another process; skipping"
         record "$ds" "$url" "$rel" "$exp" "$(fsize "$dest")" LOCKED NA "$(date -u +%FT%TZ)"; n_bad=$((n_bad+1)); continue
    fi
  fi
  [ -d "$lock" ] && { LOCK="$lock"; echo "$$ $(hostname) $(date -u +%FT%TZ)" > "$lock/owner"; }

  have=$(fsize "$dest")
  if [[ "$have" == "$exp" ]]; then
    echo "[skip] $ds $rel already complete"
  else
    echo "[get] $ds $rel ($have/$exp bytes)"
    for try in $(seq 1 "$MAX_ATTEMPTS"); do
      have=$(fsize "$dest")
      if [[ -n "$exp" && "$have" -gt "$exp" ]]; then echo "  [reset] larger than remote ($have > $exp)"; rm -f "$dest"; have=0; fi
      [[ "$have" == "$exp" ]] && break
      # --fail: never write an HTTP error page into the data file; -C -: resume from current size
      curl -sS --fail -L --connect-timeout 30 --speed-time 120 --speed-limit 1024 -C - -o "$dest" "$url"
      rc=$?; have=$(fsize "$dest")
      [[ "$have" == "$exp" ]] && break
      echo "  attempt $try ended (curl rc=$rc, $have/$exp bytes); retrying"; sleep 10
    done
    have=$(fsize "$dest")
    if [[ -n "$exp" && "$have" -gt "$exp" ]]; then rm -f "$dest"; fi   # never leave an oversize file behind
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
  release
done 3< "$MANIFEST"
echo "done: $MANIFEST filter=$FILTER ok=$n_ok not_ok=$n_bad"
