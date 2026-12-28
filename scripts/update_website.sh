#! /usr/bin/env bash

# Prepare the website repository (neuroanalyzer.org) for a stable release:
# - merge its devel branch (tutorials of the functions that have just been released) into main
# - changelog.qmd: set the version and the date in the heading "## v<version> (unreleased)"
# - write functions.qmd (list of all exported functions) from the code of the release
# - commit it on main and push
# - optionally (NA_LIST_DIR) save the list as a text file, too: neuroanalyzer.txt
# - copy the data files of the tutorials from devel to stable: files-devel => files (folders outside
#   git, tutorials/files is a link to one of them); files that are not in files-devel are deleted
# Nothing is published: this is done by ./update_site.sh --all in the website repository.
# Both are run by create_release.sh.
#
# usage: update_website.sh <version> (e.g. 0.27.0; the version of the working copy of
#        NeuroAnalyzer.jl, i.e. its main branch after the release)
#
# environment variables (optional):
#   NA_DIR       NeuroAnalyzer.jl repository (default: the parent folder of this script)
#   NA_SITE_DIR  website repository (default: neuroanalyzer.org next to NeuroAnalyzer.jl)
#   NA_LIST_DIR  folder for neuroanalyzer.txt (default: not set, the file is not saved)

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

# data files of the tutorials (see update_site.sh, which creates files-devel)
[[ -L "$NA_SITE_DIR/tutorials/files" ]] ||
  fail "$NA_SITE_DIR/tutorials/files is not a link to the folder with the data files."
DATA_DIR="$(dirname "$(readlink "$NA_SITE_DIR/tutorials/files")")"
[[ -d "$DATA_DIR/files" ]] || fail "folder not found: $DATA_DIR/files"
command -v rsync &>/dev/null || fail "required command 'rsync' not found in PATH."

git -C "$NA_SITE_DIR" checkout -q main
if git -C "$NA_SITE_DIR" rev-parse -q --verify devel &>/dev/null; then
  if ! git -C "$NA_SITE_DIR" merge --no-edit devel; then
    # the link to the data files is different on each branch: that of main is kept
    if [[ "$(git -C "$NA_SITE_DIR" diff --name-only --diff-filter=U)" == "tutorials/files" ]]; then
      git -C "$NA_SITE_DIR" checkout --ours -- tutorials/files
      git -C "$NA_SITE_DIR" add tutorials/files
      git -C "$NA_SITE_DIR" commit -q --no-edit
      echo "Merged: the link tutorials/files of main was kept."
    else
      git -C "$NA_SITE_DIR" merge --abort
      fail "devel cannot be merged into main automatically in $NA_SITE_DIR."
    fi
  fi
fi

# heading of the release in the changelog, e.g. "## v0.27.1 (unreleased)" => "## v0.27.1 (31/01/2027)";
# the version is also changed, e.g. if a minor version is released instead of a patch
CHANGELOG="$NA_SITE_DIR/changelog.qmd"
if grep -qE '^## v[0-9.]+ \(unreleased\)$' "$CHANGELOG"; then
  sed -i -E "s#^\#\# v[0-9.]+ \(unreleased\)\$#\#\# v$VERSION ($(date +%d/%m/%Y))#" "$CHANGELOG"
fi
grep -qE "^## v${VERSION//./\\.} \([0-9/]+\)\$" "$CHANGELOG" ||
  fail "no section of the version $VERSION in $CHANGELOG."

# neuroanalyzer.txt is written to the current folder
TMP_DIR="$(mktemp -d)"
trap 'rm -rf "$TMP_DIR"' EXIT
(cd "$TMP_DIR" && julia --startup-file=no --project="$NA_DIR" "$NA_DIR/scripts/neuroanalyzer_list.jl")
grep -qF "NeuroAnalyzer $VERSION," "$NA_SITE_DIR/functions.qmd" ||
  fail "functions.qmd was not written for the version $VERSION."
if [[ -n "${NA_LIST_DIR:-}" ]]; then
  # cat: a link to the file is kept
  if cat "$TMP_DIR/neuroanalyzer.txt" > "$NA_LIST_DIR/neuroanalyzer.txt"; then
    echo "List of functions: $NA_LIST_DIR/neuroanalyzer.txt"
  else
    echo "Warning: could not write $NA_LIST_DIR/neuroanalyzer.txt (see NA_LIST_DIR)." >&2
  fi
fi

# an empty files-devel (e.g. not synchronized yet) would delete all files
if [[ ! -d "$DATA_DIR/files-devel" ]]; then
  echo "Data files of the tutorials: no folder files-devel, nothing to copy."
elif [[ -z "$(ls -A "$DATA_DIR/files-devel")" ]]; then
  fail "$DATA_DIR/files-devel is empty."
else
  echo "Data files of the tutorials: files-devel => files"
  rsync -a --delete --itemize-changes "$DATA_DIR/files-devel/" "$DATA_DIR/files/"
fi

git -C "$NA_SITE_DIR" add functions.qmd changelog.qmd
if ! git -C "$NA_SITE_DIR" diff --cached --quiet; then
  git -C "$NA_SITE_DIR" commit -q -m "update: changelog and functions of NeuroAnalyzer $VERSION"
fi
# also the merge of devel; not an error: update_site.sh pushes what has not been pushed yet
git -C "$NA_SITE_DIR" push -q codeberg main ||
  echo "Warning: main of the website could not be pushed; update_site.sh will push it." >&2
echo "Website: main contains devel and the functions of NeuroAnalyzer $VERSION (not published yet)."
