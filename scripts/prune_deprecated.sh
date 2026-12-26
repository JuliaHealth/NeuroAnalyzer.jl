#! /usr/bin/env bash

# Delete the old names of renamed functions that have expired: for every
# src/deprecated/until_<MAJOR.MINOR>.jl with a version not newer than the released one, delete
# - the file
# - its include() line in src/NeuroAnalyzer.jl
# - its tests: test/deprecated_until_<MAJOR.MINOR>.jl
# The functions are not loaded from that version on (see src/NeuroAnalyzer.jl), so only unused code
# is deleted. Patch releases do not delete anything. The changes are not committed; the working tree
# must be clean, so that everything that is deleted can be restored from git.
#
# usage: prune_deprecated.sh <version> (e.g. 0.28.0); used by create_release_STABLE.sh
#
# environment:
#   NA_DIR  NeuroAnalyzer.jl checkout (default: parent of the script directory)

# fail on errors
set -euo pipefail

VERSION="${1:?Usage: $0 <version> (e.g. 0.28.0)}"
if [[ ! "$VERSION" =~ ^([0-9]+\.[0-9]+)\.[0-9]+$ ]]; then
  echo "Error: VERSION '$VERSION' is not MAJOR.MINOR.PATCH (e.g. 0.28.0)." >&2
  exit 1
fi
MINOR="${BASH_REMATCH[1]}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${NA_DIR:-$(dirname "$SCRIPT_DIR")}"
CHECKED=0

for file in src/deprecated/until_*.jl; do
  [[ -e "$file" ]] || continue # no files
  until="$(basename "$file" .jl)"
  until="${until#until_}"
  if [[ ! "$until" =~ ^[0-9]+\.[0-9]+$ ]]; then
    echo "Error: the name of $file is not until_<MAJOR.MINOR>.jl." >&2
    exit 1
  fi
  # expired: not newer than the released version
  [[ "$(printf '%s\n%s\n' "$until" "$MINOR" | sort -V | head -n 1)" == "$until" ]] || continue

  if [[ "$CHECKED" -eq 0 && -n "$(git status --porcelain)" ]]; then
    echo "Error: working tree in $PWD is not clean. Commit or stash changes first." >&2
    exit 1
  fi
  CHECKED=1

  echo "Deleting the functions deprecated until $until:" $(sed -nE 's/^export //p' "$file")
  sed -i "\|^[^#]*include(\"deprecated/until_${until//./\\.}\.jl\")|d" src/NeuroAnalyzer.jl
  if grep -q "deprecated/until_${until//./\\.}\.jl" src/NeuroAnalyzer.jl; then
    echo "Error: could not delete the include() line of $file in src/NeuroAnalyzer.jl." >&2
    exit 1
  fi
  git rm -q --ignore-unmatch "$file" "test/deprecated_until_$until.jl"
done
