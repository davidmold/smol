#!/bin/sh
# Copy the built Tango results report into docs/tango-report/, which GitHub Pages serves (main, /docs)
# at https://davidmold.github.io/smol/tango-report/. Run build.py first, then this, then commit; push publishes.
# Copies only what the pages use (HTML, assets/, img/, downloads/); build sources stay out. The target is
# replaced each time, so files dropped from the report disappear from the site too.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
dest=$(cd "$here/../../.." && pwd)/docs/tango-report
rm -rf "$dest"
mkdir -p "$dest"
cp "$here"/*.html "$dest"/
cp -r "$here/assets" "$here/img" "$here/downloads" "$dest"/
# every local href/src in the published pages must resolve
missing=0
for f in "$dest"/*.html; do
    for u in $(grep -o '\(href\|src\)="[^"#:]*"' "$f" | sed 's/^[a-z]*="//; s/"$//' | sort -u); do
        [ -n "$u" ] && [ ! -e "$dest/$u" ] && { echo "missing in $(basename "$f"): $u"; missing=1; }
    done
done
[ "$missing" = 0 ] || exit 1
echo "published $(find "$dest" -type f | wc -l) files to $dest"
