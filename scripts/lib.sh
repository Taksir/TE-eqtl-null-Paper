#!/usr/bin/env bash
# Shared helpers. Source this file. ROOT is the repo root.
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MANIFEST="$ROOT/data/manifest.tsv"
[ -f "$MANIFEST" ] || printf 'file\turl\tbytes\tsha256\tused_for\n' > "$MANIFEST"
# manifest_add FILE URL BYTES SHA USED_FOR  (replaces an existing row for FILE)
manifest_add() { ( flock 9; _manifest_add "$@" ) 9>"$MANIFEST.lock"; }
_manifest_add() {
  local f="$1"; grep -v -P "^\Q$f\E\t" "$MANIFEST" > "$MANIFEST.tmp" || true
  mv "$MANIFEST.tmp" "$MANIFEST"
  printf '%s\t%s\t%s\t%s\t%s\n' "$1" "$2" "$3" "$4" "$5" >> "$MANIFEST"
}
# fetch URL DEST USED_FOR : download (resumable), skip if present, add to manifest
fetch() {
  local url="$1" dest="$2" use="$3"
  mkdir -p "$(dirname "$dest")"
  if [ ! -s "$dest" ]; then
    curl -sS -L --fail --retry 5 -C - -o "$dest.part" "$url" && mv "$dest.part" "$dest" || { echo "FETCH FAILED: $url" >&2; return 1; }
  fi
  local rel="${dest#$ROOT/}"
  if ! grep -q -P "^\Q$rel\E\t" "$MANIFEST"; then
    manifest_add "$rel" "$url" "$(stat -c %s "$dest")" "$(sha256sum "$dest" | cut -d' ' -f1)" "$use"
  fi
}
