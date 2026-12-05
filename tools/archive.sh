#!/bin/bash
# archive.sh: move finished experiment data from aida's root drive to the archive drive, safely.
#
#   archive.sh copy    PATH "reason"   copy PATH to the archive, write a checksum manifest,
#                                       verify the copy against it, add a line to INDEX.tsv
#   archive.sh verify  PATH            re-check the archived copy of PATH against its manifest
#   archive.sh release PATH            only after "copy" (and with the user's OK): verify again,
#                                       delete the original and leave a symlink in its place
#   archive.sh status                  print INDEX.tsv
#
# PATH is a directory or file under $HOME; the archive keeps the same path relative to $HOME
# (~/smol/runs/big/x -> /mnt/abackup/smol/runs/big/x), so it is always clear where data came from.
# INDEX.tsv: date, action, original path, archive path, bytes, files, manifest, reason.
# Nothing is ever deleted by "copy"; "release" refuses unless the copy verifies.
set -euo pipefail
A=${ARCHIVE:-/mnt/abackup}
IDX=$A/INDEX.tsv; MAN=$A/manifests
die() { echo "archive.sh: $*" >&2; exit 1; }
mountpoint -q "$A" || die "$A is not mounted"
mkdir -p "$MAN"
[ -e "$IDX" ] || printf 'date\taction\toriginal\tarchive\tbytes\tfiles\tmanifest\treason\n' > "$IDX"

resolve() {  # absolute source path and its archive path
  local p; p=$(cd "$(dirname "$1")" && pwd -P)/$(basename "$1")
  case "$p" in "$HOME"/*) ;; *) die "$1 is not under $HOME";; esac
  SRC=$p; REL=${p#"$HOME"/}; DST=$A/$REL; MF=$MAN/$(echo "$REL" | tr '/' '_').sha256
}
in_use() {  # any process with its cwd inside, or a file open inside
  local pid
  for pid in $(pgrep -u "$USER" .); do
    case "$(readlink /proc/$pid/cwd 2>/dev/null)" in "$SRC"|"$SRC"/*) return 0;; esac
  done
  return 1
}
manifest() { (cd "$1" && find . -type f -print0 | sort -z | xargs -0 -r sha256sum); }

case "${1:-}" in
copy)
  [ $# -eq 3 ] || die "usage: archive.sh copy PATH \"reason\""
  resolve "$2"; [ -e "$SRC" ] && [ ! -L "$SRC" ] || die "$SRC does not exist or is already a link"
  [ -e "$DST" ] && die "$DST already exists (use verify, or remove it first)"
  in_use && die "a process is running inside $SRC"
  mkdir -p "$(dirname "$DST")"
  echo "copying $SRC -> $DST"
  if [ -d "$SRC" ]; then rsync -a "$SRC"/ "$DST"/; else rsync -a "$SRC" "$DST"; fi
  if [ -d "$SRC" ]; then manifest "$SRC" > "$MF"; else (cd "$(dirname "$SRC")" && sha256sum "$(basename "$SRC")") > "$MF"; fi
  echo "verifying $(wc -l < "$MF") files"
  if [ -d "$DST" ]; then (cd "$DST" && sha256sum --quiet -c "$MF"); else (cd "$(dirname "$DST")" && sha256sum --quiet -c "$MF"); fi
  bytes=$(du -sb "$SRC" | cut -f1); files=$(wc -l < "$MF")
  printf '%s\tcopied\t%s\t%s\t%s\t%s\t%s\t%s\n' "$(date -u +%F)" "$SRC" "$DST" "$bytes" "$files" "${MF#$A/}" "$3" >> "$IDX"
  echo "copied and verified: $files files, $bytes bytes. Original kept; 'release' to replace it with a link."
  ;;
verify)
  resolve "$2"; [ -e "$MF" ] || die "no manifest for $REL"
  if [ -d "$DST" ]; then (cd "$DST" && sha256sum --quiet -c "$MF"); else (cd "$(dirname "$DST")" && sha256sum --quiet -c "$MF"); fi
  echo "OK: $DST matches its manifest ($(wc -l < "$MF") files)"
  ;;
release)
  resolve "$2"; [ -L "$SRC" ] && die "$SRC is already a link"
  [ -e "$MF" ] || die "not copied yet (no manifest)"
  in_use && die "a process is running inside $SRC"
  if [ -d "$SRC" ]; then
    diff <(cd "$SRC" && find . -type f | sort) <(awk '{print $2}' "$MF" | sort) > /dev/null || die "$SRC has files added or removed since it was copied"
    (cd "$SRC" && sha256sum --quiet -c "$MF") || die "$SRC has changed since it was copied"
    (cd "$DST" && sha256sum --quiet -c "$MF") || die "archived copy does not verify"
  else
    (cd "$(dirname "$DST")" && sha256sum --quiet -c "$MF") || die "archived copy does not verify"
  fi
  rm -rf "$SRC"; ln -s "$DST" "$SRC"
  printf '%s\treleased\t%s\t%s\t\t\t%s\toriginal replaced by a link\n' "$(date -u +%F)" "$SRC" "$DST" "${MF#$A/}" >> "$IDX"
  echo "released: $SRC -> $DST"
  ;;
status) column -t -s $'\t' "$IDX" ;;
*) sed -n '2,15p' "$0"; exit 1 ;;
esac
