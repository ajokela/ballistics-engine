#!/usr/bin/env bash
# Assemble the GitHub release + GCS upload from a directory of built artifacts.
# Verify the complete release before either upload, then read both listings back.
set -euo pipefail
V="${1:?usage: assemble.sh VERSION [DIR]}"; DIR="${2:-$HOME/release-$V}"
scripts_dir=$(cd "$(dirname "$0")" && pwd)
cd "$DIR"
python3 "$scripts_dir/release_assets.py" local "$V" .
assets=(ballistics-"$V"-*)
notes=$(mktemp)
trap 'rm -f "$notes"' EXIT
"$scripts_dir/extract-notes.sh" "$V" > "$notes"
gh release create "v$V" --repo ajokela/ballistics-engine --title "v$V" \
  --notes-file "$notes" "${assets[@]}" \
  || gh release upload "v$V" --repo ajokela/ballistics-engine --clobber "${assets[@]}"
gsutil -m cp "${assets[@]}" "gs://ballistics-releases/$V/"
python3 "$scripts_dir/release_assets.py" remote "$V"
