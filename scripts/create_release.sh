#! /usr/bin/env bash

# Create a stable release of NeuroAnalyzer.jl and start the next development version:
# - commit and push all changes in NeuroAnalyzer.jl (devel) and in the website repository
# - a new minor version: delete the expired old names of renamed functions on devel (see
#   prune_deprecated.sh)
# - format and analyze the code on devel, run the tests with code coverage (see code_analysis.jl;
#   reports: jet_report.txt, coverage_report.txt)
# - merge devel into main
# - set the version of the release
# - publish the "-dev" artifact archives as stable ones and recalculate the checksums in
#   Artifacts.toml (see publish_artifacts.sh)
# - tag and push to codeberg
# - rebuild and upload the documentation (see update_docs.sh)
# - website repository: merge devel into main, set the version and the date in the changelog (heading
#   "## v<version> (unreleased)") and refresh the lists of functions
#   (functions.qmd and, if NA_LIST_DIR is set, neuroanalyzer.txt in that folder; see
#   neuroanalyzer_list.jl, update_website.sh); copy the data files of the tutorials from devel to
#   stable (files-devel => files)
# - create the codeberg.org release
# - create the ZIP archive and publish it as a new version on zenodo.org (description: the
#   introduction of README.md)
# - build the Docker image of the release and push it to Docker Hub (see create_docker.sh)
# - render all pages of the website with the release and publish them (update_site.sh --all in the
#   website repository)
# - switch to devel: merge main, add "-dev" to the version (0.27.0 => 0.27.0-dev), use the "-dev"
#   artifact archives, push
# - website repository, if it was published: add an empty changelog section of the next patch release
#   (on main, not published yet; the version is corrected at the release if it is a minor one), switch
#   to devel, merge main, point tutorials/files to the data files of devel (files-devel), push
# The version of devel is that of the last release with "-dev": whether the next one is a minor or a
# patch release is decided by the version given to this script.
#
# usage: create_release.sh [--zenodo-draft] [--no-docker] [--devel-only] <version> (e.g. 0.25.11)
#   --zenodo-draft  leave the new zenodo.org version as a draft to be reviewed and published
#                   manually
#   --no-docker  do not build and push the Docker image (by default it is built; needs a
#                running Docker daemon, NA_DOCKER_USER and NA_DOCKER_TOKEN: Docker Hub access
#                token)
#   --devel-only  only the last step: start the next development version after the release
#                 <version> (e.g. if the script was interrupted after the release was pushed)

# fail on errors
set -euo pipefail

# the whole script is read before it runs: it lives in the repository, and the checkouts
# below may replace this file while bash is still reading it
main() {

# preflight: required commands
require_cmd() {
  if ! command -v "$1" &>/dev/null; then
    echo "Error: required command '$1' not found in PATH." >&2
    exit 1
  fi
}

JLFMT="$HOME/.julia/bin/jlfmt"
# jlfmt remembers the Julia it was installed with, which juliaup removes when it updates Julia:
# use the current one
export JULIA_APPS_JULIA_CMD="$(command -v julia)"

# preflight: arguments
USAGE="Usage: $0 [--zenodo-draft] [--no-docker] [--devel-only] <version> (e.g. 0.25.11)"
DOCKER=1
DEVEL_ONLY=0
ZENODO_OPTS=()
VERSION=""
for arg in "$@"; do
  case "$arg" in
    --zenodo-draft) ZENODO_OPTS=(--draft) ;;
    --no-docker) DOCKER=0 ;;
    --devel-only) DEVEL_ONLY=1; DOCKER=0 ;;
    -*)
      echo "Error: unknown option '$arg'. $USAGE" >&2
      exit 1
      ;;
    *)
      if [[ -n "$VERSION" ]]; then
        echo "Error: more than one version given. $USAGE" >&2
        exit 1
      fi
      VERSION="$arg"
      ;;
  esac
done
if [[ -z "$VERSION" ]]; then
  echo "$USAGE" >&2
  exit 1
fi

for cmd in git julia find grep sed sort mktemp lftp curl tar gzip cmp stat python3 quarto rsync; do
  require_cmd "$cmd"
done
[[ "$DOCKER" -eq 1 ]] && require_cmd docker

if ! "$JLFMT" --version &>/dev/null; then
  echo "Error: '$JLFMT' not found or does not work; install it: julia -e 'using Pkg; Pkg.Apps.add(\"JuliaFormatter\")'" >&2
  exit 1
fi

if [[ "$VERSION" == *"-dev"* ]]; then
  echo "Error: VERSION must not contain -dev, just the version (e.g. 0.25.11)." >&2
  exit 1
fi

# MAJOR.MINOR.PATCH, no zero padding (0.25.11, not 0.25.011)
if [[ ! "$VERSION" =~ ^(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)$ ]]; then
  echo "Error: VERSION '$VERSION' is not a semantic version without zero padding (e.g. 0.25.11)." >&2
  exit 1
fi

# version of devel after the release
DEV_VERSION="$VERSION-dev"

if [[ "$DEVEL_ONLY" -eq 1 ]]; then
  echo "Starting the development version: $DEV_VERSION"
else
  echo "Creating stable release: $VERSION"
fi

# preflight: required environment variables — fail fast rather than partway through
: "${NA_GIT_NAME:?NA_GIT_NAME not set}"
: "${NA_GIT_EMAIL:?NA_GIT_EMAIL not set}"
: "${NA_CODEBERG_TOKEN:?NA_CODEBERG_TOKEN not set}"
: "${NA_ZENODO_TOKEN:?NA_ZENODO_TOKEN not set}"
: "${NA_FTP_HOST:?NA_FTP_HOST not set}"
: "${NA_FTP_USER:?NA_FTP_USER not set}"
: "${NA_FTP_PASS:?NA_FTP_PASS not set}"
THREADS="${THREADS:-auto}"
if [[ "$DOCKER" -eq 1 ]]; then
  : "${NA_DOCKER_USER:?NA_DOCKER_USER not set (or use --no-docker)}"
  : "${NA_DOCKER_TOKEN:?NA_DOCKER_TOKEN not set (or use --no-docker)}"
fi

# commit identity for this run only (the global git configuration is not modified)
export GIT_AUTHOR_NAME="$NA_GIT_NAME" GIT_COMMITTER_NAME="$NA_GIT_NAME"
export GIT_AUTHOR_EMAIL="$NA_GIT_EMAIL" GIT_COMMITTER_EMAIL="$NA_GIT_EMAIL"

# preflight: required paths (this script is in NeuroAnalyzer.jl/scripts)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
NA_DIR="$(dirname "$SCRIPT_DIR")"
CODE_ANALYSIS_SCRIPT="$SCRIPT_DIR/code_analysis.jl"
PRUNE_DEPRECATED_SCRIPT="$SCRIPT_DIR/prune_deprecated.sh"
PUBLISH_ARTIFACTS_SCRIPT="$SCRIPT_DIR/publish_artifacts.sh"
UPDATE_ARTIFACTS_SCRIPT="$SCRIPT_DIR/update_artifacts.jl"
PUBLISH_ZENODO_SCRIPT="$SCRIPT_DIR/publish_zenodo.py"
UPDATE_DOCS_SCRIPT="$SCRIPT_DIR/update_docs.sh"
UPDATE_WEBSITE_SCRIPT="$SCRIPT_DIR/update_website.sh"
CREATE_DOCKER_SCRIPT="$SCRIPT_DIR/create_docker.sh"
export NA_ARTIFACTS_DIR="${NA_ARTIFACTS_DIR:-$(dirname "$NA_DIR")/NeuroAnalyzer-artifacts}"
# website repository
export NA_SITE_DIR="${NA_SITE_DIR:-$(dirname "$NA_DIR")/neuroanalyzer.org}"

REQUIRED_PATHS=("$CODE_ANALYSIS_SCRIPT" "$PRUNE_DEPRECATED_SCRIPT")
[[ "$DOCKER" -eq 1 ]] && REQUIRED_PATHS+=("$CREATE_DOCKER_SCRIPT" "$NA_DIR/Dockerfile")
for path in "${REQUIRED_PATHS[@]}" "$PUBLISH_ARTIFACTS_SCRIPT" "$UPDATE_ARTIFACTS_SCRIPT" "$PUBLISH_ZENODO_SCRIPT" "$UPDATE_DOCS_SCRIPT" \
            "$UPDATE_WEBSITE_SCRIPT" "$NA_SITE_DIR/update_site.sh" \
            "$NA_ARTIFACTS_DIR"/public/neuroanalyzer-{resources,test-files-{meg,bids,eeg,nwb,other}}-dev.tar.gz; do
  if [[ ! -e "$path" ]]; then
    echo "Error: expected path not found: $path" >&2
    exit 1
  fi
done

# preflight: Docker daemon running and Docker Hub login valid (fail before the release starts)
if [[ "$DOCKER" -eq 1 ]]; then
  if ! docker info &>/dev/null; then
    echo "Error: Docker daemon is not running (start it or use --no-docker)." >&2
    exit 1
  fi
  # login test in a temporary Docker configuration: the credentials are not stored on disk
  DOCKER_CHECK_CFG="$(mktemp -d)"
  if ! printf '%s' "$NA_DOCKER_TOKEN" |
       DOCKER_CONFIG="$DOCKER_CHECK_CFG" docker login -u "$NA_DOCKER_USER" --password-stdin &>/dev/null; then
    rm -rf "$DOCKER_CHECK_CFG"
    echo "Error: Docker Hub login failed (check NA_DOCKER_USER and NA_DOCKER_TOKEN)." >&2
    exit 1
  fi
  rm -rf "$DOCKER_CHECK_CFG"
fi

# temporary files (docs build) are removed on exit
TMP_DIR="$(mktemp -d)"
trap 'rm -rf "$TMP_DIR"' EXIT

# the artifact, zenodo and documentation scripts are copied: the checkouts below may replace or remove them
mkdir "$TMP_DIR/scripts"
cp "$PUBLISH_ARTIFACTS_SCRIPT" "$UPDATE_ARTIFACTS_SCRIPT" "$PUBLISH_ZENODO_SCRIPT" "$UPDATE_DOCS_SCRIPT" "$UPDATE_WEBSITE_SCRIPT" "$TMP_DIR/scripts/"
PUBLISH_ARTIFACTS_SCRIPT="$TMP_DIR/scripts/publish_artifacts.sh"
UPDATE_ARTIFACTS_SCRIPT="$TMP_DIR/scripts/update_artifacts.jl"
PUBLISH_ZENODO_SCRIPT="$TMP_DIR/scripts/publish_zenodo.py"
UPDATE_DOCS_SCRIPT="$TMP_DIR/scripts/update_docs.sh"
UPDATE_WEBSITE_SCRIPT="$TMP_DIR/scripts/update_website.sh"
# create_docker.sh reads the Dockerfile from the parent folder of its own folder
if [[ "$DOCKER" -eq 1 ]]; then
  cp "$CREATE_DOCKER_SCRIPT" "$TMP_DIR/scripts/"
  cp "$NA_DIR/Dockerfile" "$TMP_DIR/"
  CREATE_DOCKER_SCRIPT="$TMP_DIR/scripts/create_docker.sh"
fi

# preflight: the zenodo.org token must be valid
python3 "$PUBLISH_ZENODO_SCRIPT" --check

# codeberg.org API: the token is passed in a private header file, not on the command line
CODEBERG_API="https://codeberg.org/api/v1/repos/AdamWysokinski/NeuroAnalyzer.jl"
CODEBERG_AUTH="$TMP_DIR/codeberg_auth.txt"
( umask 077; printf 'Authorization: token %s\n' "$NA_CODEBERG_TOKEN" > "$CODEBERG_AUTH" )

# preflight: the token must be valid and allow creating releases (write access to the repository)
if [[ "$(curl -sf -H @"$CODEBERG_AUTH" "$CODEBERG_API" |
         python3 -c 'import json, sys; print(json.load(sys.stdin)["permissions"]["push"])' 2>/dev/null)" != "True" ]]; then
  echo "Error: NA_CODEBERG_TOKEN is invalid or has no write access to the repository on codeberg.org." >&2
  exit 1
fi

# version from a "version = ..." line of Project.toml (empty if there is none)
project_version() {
  grep -m1 -E '^version[[:space:]]*=' Project.toml | sed -E 's/^version[[:space:]]*=[[:space:]]*"([^"]*)"/\1/' || true
}

# stop if the changes in a repository cannot be committed
check_changes() { # folder, allowed branches
  local dir="$1" branch
  shift
  if [[ -n "$(git -C "$dir" ls-files --unmerged)" ]]; then
    echo "Error: unfinished merge in $dir." >&2
    exit 1
  fi
  branch="$(git -C "$dir" branch --show-current)"
  if [[ -n "$(git -C "$dir" status --porcelain)" && " $* " != *" $branch "* ]]; then
    echo "Error: uncommitted changes on the branch '$branch' of $dir (allowed: $*)." >&2
    exit 1
  fi
}

# commit all changes in a repository (if there are any) on its current branch and push the branch
commit_push() { # folder
  if [[ -n "$(git -C "$1" status --porcelain)" ]]; then
    echo "Committing the changes in $1:"
    git -C "$1" add --all
    git -C "$1" status --short
    git -C "$1" commit -q -m "update: changes for $VERSION"
  fi
  push_codeberg "$1" "$(git -C "$1" branch --show-current)"
}

# stop if devel of a repository cannot be merged into main automatically (nothing is changed)
check_merge() { # folder, files whose conflicts are solved by the scripts
  local dir="$1" merge conflicts
  shift
  git -C "$dir" rev-parse -q --verify refs/heads/devel &>/dev/null || return 0
  merge="$(git -C "$dir" merge-tree --write-tree --name-only --no-messages main devel)" && return 0
  # the first line is the ID of the tree, the next ones are the files with conflicts
  conflicts="$(tail -n +2 <<< "$merge" | grep -vxF "$(printf '%s\n' "$@")" || true)"
  if [[ -n "$conflicts" || -z "$merge" ]]; then
    echo "Error: devel cannot be merged into main in $dir. Merge it manually, then start again. Conflicts:" >&2
    echo "${conflicts:-unknown (git merge-tree failed)}" >&2
    exit 1
  fi
}

# push to codeberg; repeated, as the server is sometimes not available for a while
push_codeberg() { # folder, what to push
  local dir="$1" i
  shift
  for i in 1 2 3 4 5; do
    git -C "$dir" push codeberg "$@" && return 0
    [[ "$i" -eq 5 ]] && break
    echo "Push to codeberg failed, trying again in ${NA_PUSH_WAIT:-60} s ($i of 5)" >&2
    sleep "${NA_PUSH_WAIT:-60}"
  done
  echo "Error: could not push $* of $dir to codeberg." >&2
  return 1
}

# switch to devel and start the next development version
start_devel() {
  cd "$NA_DIR"
  # the "-dev" archives must be on the server before Artifacts.toml points to them
  echo "Checking the devel artifacts"
  NA_DIR="$NA_DIR" bash "$PUBLISH_ARTIFACTS_SCRIPT" --verify-only

  git checkout devel
  git merge --no-edit main

  # already done, but not pushed (the script was interrupted)
  if [[ "$(project_version)" != "$DEV_VERSION" ]]; then
    if [[ "$(project_version)" != "$VERSION" ]]; then
      echo "Error: version '$(project_version)' of devel after merging main, expected '$VERSION'." >&2
      exit 1
    fi
    sed -i -E "s/^(version[[:space:]]*=[[:space:]]*)\"[^\"]*\"/\1\"$DEV_VERSION\"/" Project.toml
    sed -i -E "s/^(const _VER = v)\"[^\"]*\"/\1\"$DEV_VERSION\"/" src/NeuroAnalyzer.jl
    if [[ "$(project_version)" != "$DEV_VERSION" ]] || ! grep -q "^const _VER = v\"$DEV_VERSION\"" src/NeuroAnalyzer.jl; then
      echo "Error: could not set version $DEV_VERSION in Project.toml / src/NeuroAnalyzer.jl." >&2
      exit 1
    fi
    # "-dev" artifact archives: URLs and checksums
    # (if it fails, the changes above are undone, so that this step can be repeated)
    if ! NA_DIR="$NA_DIR" julia --startup-file=no "$UPDATE_ARTIFACTS_SCRIPT" dev; then
      git checkout -q -- Project.toml src/NeuroAnalyzer.jl Artifacts.toml
      exit 1
    fi
    git add --all
    git commit -m "$DEV_VERSION initiated"
  fi
  push_codeberg "$NA_DIR" devel
}

# website repository: add the changelog section of the next release, switch to devel, merge main and
# use the data files of devel
start_site_devel() {
  local data_dir changelog="$NA_SITE_DIR/changelog.qmd"
  local next="${VERSION%.*}.$((${VERSION##*.} + 1))"
  git -C "$NA_SITE_DIR" rev-parse -q --verify refs/heads/devel &>/dev/null || return 0
  if [[ -n "$(git -C "$NA_SITE_DIR" status --porcelain)" ]]; then
    echo "Error: uncommitted changes in $NA_SITE_DIR." >&2
    return 1
  fi

  # on main: the changelog of main is checked at the next release
  git -C "$NA_SITE_DIR" checkout -q main
  if ! grep -qE '^## v[0-9.]+ \(unreleased\)$' "$changelog"; then
    if ! grep -qE "^## v${VERSION//./\\.} \(" "$changelog"; then
      echo "Error: no section of the version $VERSION in $changelog." >&2
      return 1
    fi
    sed -i -E "s/^## v${VERSION//./\\.} \(/## v$next (unreleased)\n\n&/" "$changelog"
    git -C "$NA_SITE_DIR" commit -q -m "update: changelog: v$next" -- changelog.qmd
    echo "Changelog: section v$next (unreleased) added."
  fi
  push_codeberg "$NA_SITE_DIR" main

  git -C "$NA_SITE_DIR" checkout -q devel
  if ! git -C "$NA_SITE_DIR" merge --no-edit main; then
    if [[ "$(git -C "$NA_SITE_DIR" diff --name-only --diff-filter=U)" != "tutorials/files" ]]; then
      git -C "$NA_SITE_DIR" merge --abort
      echo "Error: main cannot be merged into devel automatically in $NA_SITE_DIR." >&2
      return 1
    fi
    git -C "$NA_SITE_DIR" checkout --ours -- tutorials/files
    git -C "$NA_SITE_DIR" add tutorials/files
    git -C "$NA_SITE_DIR" commit -q --no-edit
  fi
  # the merge brings the link of main, i.e. to the data files of the published tutorials
  data_dir="$(dirname "$(readlink "$NA_SITE_DIR/tutorials/files")")"
  if [[ ! -d "$data_dir/files-devel" ]]; then
    echo "Error: folder not found: $data_dir/files-devel" >&2
    return 1
  fi
  ln -sfn "$data_dir/files-devel" "$NA_SITE_DIR/tutorials/files"
  if [[ -n "$(git -C "$NA_SITE_DIR" status --porcelain -- tutorials/files)" ]]; then
    git -C "$NA_SITE_DIR" commit -q -m "update: data files of devel" -- tutorials/files
  fi
  push_codeberg "$NA_SITE_DIR" devel
}

cd "$NA_DIR"

# codeberg remote must exist before we try to push to it
if ! git remote get-url codeberg &>/dev/null; then
  echo "Error: git remote 'codeberg' is not configured in $NA_DIR." >&2
  exit 1
fi

# uncommitted changes are committed below, when all checks have passed
check_changes "$NA_DIR" devel
check_changes "$NA_SITE_DIR" main devel

# local branches must contain everything that is on codeberg (pushes are never forced)
git fetch codeberg
for branch in devel main; do
  if ! git merge-base --is-ancestor "codeberg/$branch" "$branch"; then
    echo "Error: local '$branch' does not contain codeberg/$branch. Pull first." >&2
    exit 1
  fi
done

if [[ "$DEVEL_ONLY" -eq 1 ]]; then
  if ! git rev-parse -q --verify "refs/tags/$VERSION" &>/dev/null; then
    echo "Error: there is no release $VERSION (tag not found)." >&2
    exit 1
  fi
  commit_push "$NA_DIR"
  start_devel
  echo "Development version: $DEV_VERSION"
  return 0
fi

# the changelog must have one section of the release (the date is set by update_website.sh)
if [[ "$(git -C "$NA_SITE_DIR" branch --show-current)" == "main" ]]; then
  CHANGELOG="$(cat "$NA_SITE_DIR/changelog.qmd")"
else
  CHANGELOG="$(git -C "$NA_SITE_DIR" show main:changelog.qmd)"
fi
CHANGELOG_SECTIONS="$(grep -cE "^## v([0-9.]+ \(unreleased\)|${VERSION//./\\.} \([0-9/]+\))\$" <<< "$CHANGELOG" || true)"
if [[ "$CHANGELOG_SECTIONS" -ne 1 ]]; then
  echo "Error: changelog.qmd (branch main of $NA_SITE_DIR) must have one section '## v$VERSION (unreleased)', found: $CHANGELOG_SECTIONS." >&2
  exit 1
fi

# the release tag must not exist yet
if git rev-parse -q --verify "refs/tags/$VERSION" &>/dev/null ||
   [[ -n "$(git ls-remote --tags codeberg "refs/tags/$VERSION")" ]]; then
  echo "Error: tag '$VERSION' already exists." >&2
  exit 1
fi

git checkout devel

# devel has the version of the last release with "-dev"; the new one must be the next patch, minor or
# major version
DEVEL_VERSION="$(project_version)"
if [[ ! "$DEVEL_VERSION" =~ ^([0-9]+)\.([0-9]+)\.([0-9]+)-dev$ ]]; then
  echo "Error: version '$DEVEL_VERSION' of devel is not <last release>-dev (e.g. 0.25.11-dev)." >&2
  exit 1
fi
MAJOR="${BASH_REMATCH[1]}" MINOR="${BASH_REMATCH[2]}" PATCH="${BASH_REMATCH[3]}"
case "$VERSION" in
  "$MAJOR.$MINOR.$((PATCH + 1))") echo "PATCH release (last release: ${DEVEL_VERSION%-dev})" ;;
  "$MAJOR.$((MINOR + 1)).0") echo "MINOR release (last release: ${DEVEL_VERSION%-dev})" ;;
  "$((MAJOR + 1)).0.0") echo "MAJOR release (last release: ${DEVEL_VERSION%-dev})" ;;
  *)
    echo "Error: the last release is ${DEVEL_VERSION%-dev}: the next one is $MAJOR.$MINOR.$((PATCH + 1)) (patch) or $MAJOR.$((MINOR + 1)).0 (minor), not $VERSION." >&2
    exit 1 ;;
esac

# all checks have passed: commit and push the changes
commit_push "$NA_DIR"
commit_push "$NA_SITE_DIR"

# devel is merged into main after the tests (NeuroAnalyzer.jl) and after the release (website): a
# conflict must be found before
check_merge "$NA_DIR"
check_merge "$NA_SITE_DIR" tutorials/files # see update_website.sh

# a new minor version: delete the expired old names of renamed functions (before the tests)
NA_DIR="$NA_DIR" bash "$PRUNE_DEPRECATED_SCRIPT" "$VERSION"
if [[ -n "$(git status --porcelain)" ]]; then
  git add --all
  git commit -m "update: deprecated functions removed"
  push_codeberg "$NA_DIR" devel
fi

# functions that are not finished (see CONTRIBUTING.md): only a reminder
echo "Functions with the WIP status:"
grep -rnE '^[[:space:]]+_wip\(\)' src || echo "none"

# formatting changes are committed on devel
echo "Formatting the code"
find . -name "*.jl" -not -path "./.git/*" -exec "$JLFMT" --prioritize-config-file --inplace --verbose {} +
if [[ -n "$(git status --porcelain)" ]]; then
  git add --all
  git commit -m "update: code formatting"
  push_codeberg "$NA_DIR" devel
fi

echo "Running code analysis and tests"
julia -q --color=yes -O2 -g0 --threads "$THREADS" --cpu-target=native "$CODE_ANALYSIS_SCRIPT"

# the "-dev" archives must be on the server (devel was tested with them)
echo "Checking the devel artifacts"
NA_DIR="$NA_DIR" bash "$PUBLISH_ARTIFACTS_SCRIPT" --verify-only

# merge devel into main and set the version of the release
git checkout main
git merge --no-edit devel

PROJECT_VERSION="$(project_version)"
if [[ "$PROJECT_VERSION" != "$DEVEL_VERSION" ]]; then
  echo "Error: Project.toml version '$PROJECT_VERSION' after the merge does not match expected '$DEVEL_VERSION'." >&2
  exit 1
fi

sed -i -E "s/^(version[[:space:]]*=[[:space:]]*)\"[^\"]*\"/\1\"$VERSION\"/" Project.toml
sed -i -E "s/^(const _VER = v)\"[^\"]*\"/\1\"$VERSION\"/" src/NeuroAnalyzer.jl

if [[ "$(project_version)" != "$VERSION" ]] || ! grep -q "^const _VER = v\"$VERSION\"" src/NeuroAnalyzer.jl; then
  echo "Error: could not set version $VERSION in Project.toml / src/NeuroAnalyzer.jl." >&2
  exit 1
fi

# stable artifacts: copies of the "-dev" archives (with the version in the name, so that
# the previous releases can still be installed and tested; unchanged test files: not copied); Artifacts.toml gets the stable URLs and
# checksums (--keep-tree: fails if the archives differ from those referenced on devel);
# the archives are uploaded only after Artifacts.toml has been updated successfully
echo "Publishing the stable artifacts"
NA_DIR="$NA_DIR" bash "$PUBLISH_ARTIFACTS_SCRIPT" --stable --no-upload
NA_DIR="$NA_DIR" julia --startup-file=no "$UPDATE_ARTIFACTS_SCRIPT" stable --keep-tree
NA_DIR="$NA_DIR" bash "$PUBLISH_ARTIFACTS_SCRIPT" --stable

git add --all
git commit -m "update: version $VERSION"
git tag -a "$VERSION" -m "stable v$VERSION release"
push_codeberg "$NA_DIR" main devel
push_codeberg "$NA_DIR" "refs/tags/$VERSION"

# create the codeberg.org release for the tag (source archives are added by codeberg);
# skipped if the release already exists (e.g. when the script is re-run)
echo "Creating the codeberg.org release"
if curl -sf -o /dev/null -H @"$CODEBERG_AUTH" "$CODEBERG_API/releases/tags/$VERSION"; then
  echo "Release $VERSION already exists."
else
  RELEASE_JSON="$(python3 -c 'import json, sys; v = sys.argv[1]; print(json.dumps({
      "tag_name": v, "name": v, "target_commitish": "main", "draft": False, "prerelease": False,
      "body": f"Stable v{v} release. See [changelog](https://neuroanalyzer.org/changelog.html) for the detailed list of changes."}))' "$VERSION")"
  if ! curl -sf -o /dev/null -X POST -H @"$CODEBERG_AUTH" -H "Content-Type: application/json" \
       -d "$RELEASE_JSON" "$CODEBERG_API/releases"; then
    echo "Error: could not create the codeberg.org release $VERSION; create it manually." >&2
    exit 1
  fi
fi
echo "Release: https://codeberg.org/AdamWysokinski/NeuroAnalyzer.jl/releases/tag/$VERSION"

# re-generate the documentation from the released code and upload it
echo "Update docs"
bash "$UPDATE_DOCS_SCRIPT" "$VERSION"

# website: merge devel into main, refresh the list of functions and copy the data files of the
# tutorials; the release is not stopped if it fails (the website is then not published)
echo "Preparing the website"
FAILED=()
WEBSITE=1
if ! NA_DIR="$NA_DIR" bash "$UPDATE_WEBSITE_SCRIPT" "$VERSION"; then
  WEBSITE=0
  FAILED+=("website not prepared: git checkout main, run scripts/update_website.sh $VERSION, then ./update_site.sh --all in $NA_SITE_DIR")
fi

# create ZIP archive and publish it as a new version on zenodo.org
cd "$NA_DIR"
git archive --format zip --output "../NeuroAnalyzer-$VERSION.zip" "$VERSION"

echo "Update zenodo.org"
python3 "$PUBLISH_ZENODO_SCRIPT" "${ZENODO_OPTS[@]}" "$VERSION" "../NeuroAnalyzer-$VERSION.zip"

# Docker image of the release (installs the pushed tag); the release is complete
# if it fails (re-run: create_docker.sh <version>)
if [[ "$DOCKER" -eq 1 ]]; then
  echo "Building the Docker image"
  if ! bash "$CREATE_DOCKER_SCRIPT" "$VERSION"; then
    FAILED+=("Docker image not built or not pushed: run scripts/create_docker.sh $VERSION")
  fi
fi

# website: render all pages with the release (the pushed tag) and publish them
if [[ "$WEBSITE" -eq 1 ]]; then
  echo "Publishing the website"
  if ! (cd "$NA_SITE_DIR" && ./update_site.sh --all); then
    WEBSITE=0
    FAILED+=("website not published: run ./update_site.sh --all in $NA_SITE_DIR")
  fi
fi

# start the next development version (in a subshell: an error does not stop the script before the
# summary below)
echo "Starting the development version: $DEV_VERSION"
set +e
( set -e; start_devel )
DEVEL_STATUS=$?
set -e
if [[ "$DEVEL_STATUS" -ne 0 ]]; then
  FAILED+=("development version $DEV_VERSION not started: run scripts/create_release.sh --devel-only $VERSION")
fi

# website: continue on devel; not before main is published
SITE_DEVEL="in $NA_SITE_DIR: add the changelog section of the next release on main and commit it, git checkout devel, git merge main, ./update_site.sh"
if [[ "$WEBSITE" -eq 1 ]]; then
  echo "Switching the website to devel"
  set +e
  ( set -e; start_site_devel )
  DEVEL_STATUS=$?
  set -e
  if [[ "$DEVEL_STATUS" -ne 0 ]]; then
    FAILED+=("website not switched to devel: $SITE_DEVEL")
  fi
else
  FAILED+=("website not switched to devel; after it is published, $SITE_DEVEL")
fi

if [[ ${#FAILED[@]} -gt 0 ]]; then
  echo "Release $VERSION is published, but these steps failed (see the errors above):" >&2
  printf '  - %s\n' "${FAILED[@]}" >&2
  exit 1
fi
echo "Release $VERSION is complete, devel is $DEV_VERSION. Look at https://neuroanalyzer.org"
}

main "$@"
exit 0
