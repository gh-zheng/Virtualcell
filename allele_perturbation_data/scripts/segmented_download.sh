#!/usr/bin/env bash
# Parallel HTTP range download for one large file (resumable per segment).
# Keeps any existing prefix of <dest>, fetches the remaining bytes in N segments,
# then concatenates. Verify afterwards with the submitter MD5 or recorded size.
# Usage: bash segmented_download.sh <url> <dest> <expected_bytes> [n_segments=6]
set -uo pipefail
URL="$1"; DEST="$2"; TOTAL="$3"; N="${4:-6}"
have=$( [ -f "$DEST" ] && stat -c %s "$DEST" || echo 0 )
if [ "$have" -gt "$TOTAL" ]; then echo "dest larger than expected; delete it first"; exit 1; fi
[ "$have" -eq "$TOTAL" ] && { echo "already complete"; exit 0; }
rem=$((TOTAL - have)); seg=$(( (rem + N - 1) / N ))
fetch() {  # i start end
  local i=$1 s=$2 e=$3 part="$DEST.seg$1" want=$(( $3 - $2 + 1 ))
  for try in $(seq 1 30); do
    local got=$( [ -f "$part" ] && stat -c %s "$part" || echo 0 )
    [ "$got" -eq "$want" ] && return 0
    [ "$got" -gt "$want" ] && { rm -f "$part"; got=0; }
    curl -sS --fail -L --connect-timeout 30 -r "$((s + got))-$e" "$URL" >> "$part" || sleep 10
  done
  echo "segment $i failed"; return 1
}
pids=()
for i in $(seq 0 $((N - 1))); do
  s=$((have + i * seg)); e=$((s + seg - 1)); [ $e -ge $((TOTAL - 1)) ] && e=$((TOTAL - 1))
  [ $s -gt $e ] && continue
  fetch $i $s $e & pids+=($!)
done
fail=0; for p in "${pids[@]}"; do wait $p || fail=1; done
[ $fail -eq 0 ] || { echo "some segments failed; rerun to resume"; exit 1; }
for i in $(seq 0 $((N - 1))); do [ -f "$DEST.seg$i" ] && cat "$DEST.seg$i" >> "$DEST" && rm -f "$DEST.seg$i"; done
echo "final size $(stat -c %s "$DEST") expected $TOTAL"
