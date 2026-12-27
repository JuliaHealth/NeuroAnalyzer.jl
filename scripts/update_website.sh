#! /usr/bin/env bash

# Prepare the website repository (neuroanalyzer.org) for a stable release:
# - merge its devel branch (tutorials of the functions that have just been released) into main
# - write functions.qmd (list of all exported functions) from the code of the release
# - commit it on main
# Nothing is pushed nor published: run ./update_site.sh --all in the website repository afterwards.
# Called by create_release_STABLE.sh.
#
# usage: update_website.sh <version> (e.g. 0.27.0; the version of the working copy of
#        NeuroAnalyzer.jl, i.e. its main branch after the release)
#
# environment variables (optional):
#   NA_DIR       NeuroAnalyzer.jl repository (default: the parent folder of this script)
#   NA_SITE_DIR  website repository (default: neuroanalyzer.org next to NeuroAnalyzer.jl)

# fail on errors
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
NA_DIR="${NA_DIR:-$(dirname "$SCRIPT_DIR")}"
export NA_SITE_DIR="${NA_SITE_DIR:-$(dirname "$NA_DIR")/neuroanalyzer.org}"
VERSION="${1:?usage: $0 <version> (e.g. 0.27.0)}"

fail() {
  echo "Error: $1" >&2
  exit 1
}

grep -qE "^version[[:space:]]*=[[:space:]]*\"$VERSION\"" "$NA_DIR/Project.toml" ||
  fail "the version of $NA_DIR is not $VERSION."
git -C "$NA_SITE_DIR" rev-parse -q --verify main &>/dev/null ||
  fail "no website repository with the branch main: $NA_SITE_DIR"
[[ -z "$(git -C "$NA_SITE_DIR" status --porcelain)" ]] ||
  fail "$NA_SITE_DIR has uncommitted changes."

git -C "$NA_SITE_DIR" checkout -q main
if git -C "$NA_SITE_DIR" rev-parse -q --verify devel &>/dev/null; then
  if ! git -C "$NA_SITE_DIR" merge --no-edit devel; then
    git -C "$NA_SITE_DIR" merge --abort
    fail "devel cannot be merged into main automatically in $NA_SITE_DIR."
  fi
fi

# the script also writes neuroanalyzer.txt to the current folder: not needed here
TMP_DIR="$(mktemp -d)"
trap 'rm -rf "$TMP_DIR"' EXIT
(cd "$TMP_DIR" && julia --startup-file=no --project="$NA_DIR" "$NA_DIR/scripts/neuroanalyzer_list.jl")
grep -qF "NeuroAnalyzer $VERSION," "$NA_SITE_DIR/functions.qmd" ||
  fail "functions.qmd was not written for the version $VERSION."

git -C "$NA_SITE_DIR" add functions.qmd
if ! git -C "$NA_SITE_DIR" diff --cached --quiet; then
  git -C "$NA_SITE_DIR" commit -q -m "update: functions of NeuroAnalyzer $VERSION"
fi
echo "Website: main contains devel and the functions of NeuroAnalyzer $VERSION (not published yet)."
