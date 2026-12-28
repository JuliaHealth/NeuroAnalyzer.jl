#! /usr/bin/env bash

# Build the NeuroAnalyzer artifact archives and upload them to neuroanalyzer.org/artifacts/.
#
# devel (default):
#   - pack the directory neuroanalyzer-<name> into neuroanalyzer-<name>-dev.tar.gz, unless the
#     contents are the same as in the existing archive (pigz: gzip on all processors)
#   - upload the archive if it was packed again or the server does not have it
#   - update Artifacts.toml of NeuroAnalyzer.jl if the devel branch is checked out; commit it and push
#     devel (not with --no-upload)
# stable (--stable, used by create_release.sh):
#   - copy neuroanalyzer-<name>-dev.tar.gz to the stable archive, so that the stable release ships
#     exactly the archives that devel was tested with
#   - upload the archive unless the server already has it
#   The archives of a release are never replaced nor deleted, so that it can still be installed and
#   tested: neuroanalyzer-<name>-<version>.tar.gz (version from Project.toml). Test files that have
#   not changed since the previous release are not published again (1.4 GB): Artifacts.toml points to
#   the archive of that release (see update_artifacts.jl).
#   Archives without a version: neuroanalyzer-resources.tar.gz and neuroanalyzer-test-files.tar.gz
#   belong to release 0.26.12, neuroanalyzer-test-files-<group>.tar.gz to release 0.27.0.
#
# The archives are in the folder public/ of the artifacts directory. It is the only folder shared
# publicly by Nextcloud (never put other files there) and the mirror: the second download source in
# Artifacts.toml, used if neuroanalyzer.org is not available. The Nextcloud client uploads the
# archives in the background, also with --no-upload, so the mirror may be ready later than the server;
# its problems are only warnings.
#
# The test files (one directory) are published as several archives, so that a change of a small file
# does not require uploading all of them: the large subdirectories (TEST_GROUPS below) have their
# own archives neuroanalyzer-test-files-<subdirectory>, the remaining ones are in
# neuroanalyzer-test-files-other. test/testfiles.jl joins them. After changing the groups update
# also update_artifacts.jl, create_release.sh and test/testfiles.jl.
#
# usage: publish_artifacts.sh [--stable] [--no-upload] [--verify-only] [--force] [name...]
#   --stable       publish the stable archives (see above)
#   --no-upload    only build (or copy) the archives, without uploading them to neuroanalyzer.org
#                  (Nextcloud uploads them to the mirror)
#   --verify-only  only check that the server and the mirror have the local archives (no build, no
#                  upload)
#   --force        upload even if the server already has the archive
#   name           artifacts to publish (default: all): resources, test-files-<group> or
#                  test-files (all groups)
#
# environment:
#   NA_ARTIFACTS_DIR                     directory with neuroanalyzer-resources/ and
#                                        neuroanalyzer-test-files/ (default:
#                                        ../NeuroAnalyzer-artifacts next to NeuroAnalyzer.jl)
#   NA_DIR                               NeuroAnalyzer.jl checkout (default: parent of the
#                                        script directory)
#   NA_FTP_HOST, NA_FTP_USER, NA_FTP_PASS  FTP login (only needed for uploading); the
#                                        certificate of the server is checked: the host is
#                                        h7530498.hostingrd.pl, without "ftp."

# fail on errors
set -euo pipefail

BASE_URL="https://neuroanalyzer.org/artifacts"
REMOTE_DIR="/artifacts"
# also in update_artifacts.jl
MIRROR_URL="https://nx67084.your-storageshare.de/public.php/dav/files/iepFn4BT5js9BHY"
TEST_GROUPS=(meg bids eeg nwb)
TEST_NAMES=("${TEST_GROUPS[@]/#/test-files-}" test-files-other)
ALL_NAMES=(resources "${TEST_NAMES[@]}")

# preflight: required commands
require_cmd() {
  if ! command -v "$1" &>/dev/null; then
    echo "Error: required command '$1' not found in PATH." >&2
    exit 1
  fi
}

for cmd in tar pigz curl cmp stat sha256sum git julia; do
  require_cmd "$cmd"
done

# preflight: arguments
CHANNEL="dev"
UPLOAD=1
VERIFY_ONLY=0
FORCE=0
NAMES=()
for arg in "$@"; do
  case "$arg" in
    --stable)      CHANNEL="stable" ;;
    --no-upload)   UPLOAD=0 ;;
    --verify-only) VERIFY_ONLY=1 ;;
    --force)       FORCE=1 ;;
    test-files)    NAMES+=("${TEST_NAMES[@]}") ;;
    *)
      for name in "${ALL_NAMES[@]}"; do
        if [[ "$arg" == "$name" ]]; then
          NAMES+=("$arg")
          continue 2
        fi
      done
      echo "Error: unknown argument '$arg'." >&2
      echo "Usage: $0 [--stable] [--no-upload] [--verify-only] [--force] [name...]" >&2
      echo "Names: test-files ${ALL_NAMES[*]}" >&2
      exit 1
      ;;
  esac
done
[[ ${#NAMES[@]} -eq 0 ]] && NAMES=("${ALL_NAMES[@]}")

if [[ "$VERIFY_ONLY" -eq 0 && "$UPLOAD" -eq 1 ]]; then
  require_cmd lftp
  : "${NA_FTP_HOST:?NA_FTP_HOST not set}"
  : "${NA_FTP_USER:?NA_FTP_USER not set}"
  : "${NA_FTP_PASS:?NA_FTP_PASS not set}"
fi

# preflight: required paths (this script is in NeuroAnalyzer.jl/scripts)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export NA_DIR="${NA_DIR:-$(dirname "$SCRIPT_DIR")}"
ARTIFACTS_DIR="${NA_ARTIFACTS_DIR:-$(dirname "$NA_DIR")/NeuroAnalyzer-artifacts}"
export NA_ARTIFACTS_DIR="$ARTIFACTS_DIR"

if [[ ! -d "$ARTIFACTS_DIR" ]]; then
  echo "Error: artifacts directory not found: $ARTIFACTS_DIR (set NA_ARTIFACTS_DIR)." >&2
  exit 1
fi

# folder with the archives
PUBLIC_DIR="$ARTIFACTS_DIR/public"
if [[ ! -d "$PUBLIC_DIR" ]]; then
  echo "Error: folder with the archives not found: $PUBLIC_DIR" >&2
  exit 1
fi

# stable: version of the release
VERSION=""
if [[ "$CHANNEL" == "stable" ]]; then
  VERSION="$(sed -nE 's/^version[[:space:]]*=[[:space:]]*"([^"]*)".*/\1/p' "$NA_DIR/Project.toml" | head -n 1)"
  if [[ ! "$VERSION" =~ ^[0-9]+\.[0-9]+\.[0-9]+$ ]]; then
    echo "Error: --stable requires a stable version in $NA_DIR/Project.toml (found: '$VERSION')." >&2
    exit 1
  fi
fi

# stable: Artifacts.toml of the previous release (empty if there is none)
PREVIOUS_TOML=""
if [[ "$CHANNEL" == "stable" ]]; then
  PREVIOUS="$({ git -C "$NA_DIR" tag; echo "$VERSION"; } | grep -xE '[0-9]+\.[0-9]+\.[0-9]+' | sort -Vu |
                grep -xF -B1 "$VERSION" | head -n 1)"
  if [[ "$PREVIOUS" != "$VERSION" ]]; then
    PREVIOUS_TOML="$(git -C "$NA_DIR" show "refs/tags/$PREVIOUS:Artifacts.toml")"
  fi
fi

# URL of the archive in the previous release that is the same as the given file (empty: none), not
# that of the mirror; the same rule is in update_artifacts.jl
previous_url() {
  local sha
  sha="$(sha256sum "$1" | cut -d ' ' -f 1)"
  awk -F '"' -v sha="$sha" -v base="$BASE_URL/" '
    /^[[:space:]]*\[/ { same = 0; url = "" }
    /^[[:space:]]*sha256[[:space:]]*=/ { same = ($2 == sha) }
    /^[[:space:]]*url[[:space:]]*=/ { url = (index($2, base) == 1) ? $2 : "" }
    same && url != "" { print url; exit }' <<< "$PREVIOUS_TOML"
}

# the archives of a published release must not change: the archive must be the one in
# Artifacts.toml of its tag
check_released() {
  local toml
  toml="$(git -C "$NA_DIR" show "refs/tags/$VERSION:Artifacts.toml" 2>/dev/null)" || return 0
  if ! grep -q "$(sha256sum "$1" | cut -d ' ' -f 1)" <<< "$toml"; then
    echo "Error: release $VERSION is already published with another archive than $(basename "$1")." >&2
    exit 1
  fi
}

# size of the file on the server (empty if it is not there)
remote_size() {
  curl -sfIL "$1" | tr -d '\r' | awk 'tolower($1) == "content-length:" { n = $2 } END { print n }' || true
}

# upload under a temporary name, then rename: a download never gets a partial file
# (the login is passed inside the script, not on the command line)
upload() {
  local file="$1"
  local name
  name="$(basename "$file")"
  echo "Uploading $name"
  lftp <<EOF
set cmd:fail-exit yes
set ssl:verify-certificate yes
set ftp:ssl-force yes
set ftp:ssl-protect-data yes
set net:max-retries 3
set net:reconnect-interval-base 5
open -u "$NA_FTP_USER","$NA_FTP_PASS" "$NA_FTP_HOST"
mkdir -p -f "$REMOTE_DIR"
put "$file" -o "$REMOTE_DIR/$name.part"
rm -f "$REMOTE_DIR/$name"
mv "$REMOTE_DIR/$name.part" "$REMOTE_DIR/$name"
bye
EOF
}

# does the mirror have the archive? (by size, as for the server)
check_mirror() {
  local file="$1" name="$2"
  if [[ "$(remote_size "$MIRROR_URL/$name")" == "$(stat -c %s "$file")" ]]; then
    echo "$MIRROR_URL/$name: OK"
  else
    echo "Warning: the mirror does not have $name yet; check later with --verify-only." >&2
  fi
}

# directory of an artifact
source_dir() {
  case "$1" in
    test-files-*) echo "neuroanalyzer-test-files" ;;
    *)            echo "neuroanalyzer-$1" ;;
  esac
}

# reproducible archive of an artifact (not compressed): sorted entries, fixed time stamps and owners
pack() {
  local dir group entry
  local exclude=()
  dir="$(source_dir "$1")"
  if [[ "$1" == "test-files-other" ]]; then
    for group in "${TEST_GROUPS[@]}"; do
      exclude+=("--exclude=$dir/$group")
    done
  elif [[ "$1" == test-files-* ]]; then
    # everything except the subdirectory of the group
    while IFS= read -r entry; do
      [[ "$entry" == "${1#test-files-}" ]] || exclude+=("--exclude=$dir/$entry")
    done < <(find "$ARTIFACTS_DIR/$dir/" -mindepth 1 -maxdepth 1 -printf '%f\n')
  fi
  tar --sort=name --mtime='2000-01-01 00:00Z' --owner=0 --group=0 --numeric-owner \
      --exclude-vcs --exclude='*~' --exclude='.DS_Store' \
      --anchored "${exclude[@]}" \
      -C "$ARTIFACTS_DIR" -cf - "$dir"
}

# is the artifact identical to the contents of the archive?
# (the compressed files are not compared: they depend on the program and its version; the permissions
# are not the same on all computers, so only the names and contents of the files are compared)
same_contents() {
  local differences
  [[ -f "$2" ]] || return 1
  cmp -s <(pack "$1" | tar -tf - | LC_ALL=C sort) <(pigz -dc "$2" | tar -tf - | LC_ALL=C sort) || return 1
  differences="$(pigz -dc "$2" | LC_ALL=C tar -df - -C "$ARTIFACTS_DIR" 2>&1 |
                   grep -vE ': (Mode|Mod time|Uid|Gid) differs$' || true)"
  [[ -z "$differences" ]]
}

# remove an unfinished archive on errors
TMP_FILE=""
trap 'if [[ -n "$TMP_FILE" ]]; then rm -f "$TMP_FILE"; fi' EXIT

FAILED=0
for name in "${NAMES[@]}"; do
  dir="neuroanalyzer-$name"
  suffix="-dev"
  [[ "$CHANNEL" == "stable" ]] && suffix="-$VERSION"
  archive="$PUBLIC_DIR/$dir$suffix.tar.gz"
  url="$BASE_URL/$dir$suffix.tar.gz"
  CHANGED=0 # a changed archive may have the same size as the one on the server

  # stable: test files that have not changed since the previous release: its archive is used
  if [[ "$CHANNEL" == "stable" && "$name" == test-files-* && -f "$PUBLIC_DIR/$dir-dev.tar.gz" ]]; then
    previous="$(previous_url "$PUBLIC_DIR/$dir-dev.tar.gz")"
    if [[ -n "$previous" ]]; then
      echo "$name: unchanged since release $PREVIOUS"
      if [[ "$(remote_size "$previous")" == "$(stat -c %s "$PUBLIC_DIR/$dir-dev.tar.gz")" ]]; then
        echo "$previous: OK"
      else
        echo "Error: $previous is missing or differs from $dir-dev.tar.gz." >&2
        FAILED=1
      fi
      if [[ "$VERIFY_ONLY" -eq 0 && "$UPLOAD" -eq 1 ]]; then
        # the mirror needs it under the name used in Artifacts.toml (.part: not synchronized)
        mirrored="$PUBLIC_DIR/$(basename "$previous")"
        if ! cmp -s "$PUBLIC_DIR/$dir-dev.tar.gz" "$mirrored"; then
          TMP_FILE="$mirrored.part"
          cp -f "$PUBLIC_DIR/$dir-dev.tar.gz" "$TMP_FILE"
          mv -f "$TMP_FILE" "$mirrored"
          TMP_FILE=""
        fi
      fi
      if [[ "$VERIFY_ONLY" -eq 1 || "$UPLOAD" -eq 1 ]]; then
        check_mirror "$PUBLIC_DIR/$dir-dev.tar.gz" "$(basename "$previous")"
      fi
      continue
    fi
  fi

  if [[ "$VERIFY_ONLY" -eq 0 ]]; then
    if [[ "$CHANNEL" == "dev" ]]; then
      required="$ARTIFACTS_DIR/$(source_dir "$name")"
      [[ " ${TEST_GROUPS[*]} " == *" ${name#test-files-} "* ]] && required+="/${name#test-files-}"
      if [[ ! -d "$required" ]]; then
        echo "Error: directory not found: $required" >&2
        exit 1
      fi
      if same_contents "$name" "$archive"; then
        echo "$(basename "$archive"): unchanged"
      else
        echo "Packing $dir"
        # .part: not synchronized by Nextcloud
        TMP_FILE="$(mktemp -p "$PUBLIC_DIR" --suffix=.part ".$dir.XXXXXX")"
        pack "$name" | pigz -9n > "$TMP_FILE"
        chmod 644 "$TMP_FILE"
        mv -f "$TMP_FILE" "$archive"
        TMP_FILE=""
        CHANGED=1
        echo "$(basename "$archive"): updated"
      fi
    else
      source_file="$PUBLIC_DIR/$dir-dev.tar.gz"
      if [[ ! -f "$source_file" ]]; then
        echo "Error: devel archive not found: $source_file" >&2
        exit 1
      fi
      check_released "$source_file"
      if [[ -f "$archive" ]] && cmp -s "$source_file" "$archive"; then
        echo "$(basename "$archive"): unchanged"
      else
        if [[ -f "$archive" ]]; then
          echo "Note: replacing $(basename "$archive")"
        fi
        TMP_FILE="$archive.part"
        cp -f "$source_file" "$TMP_FILE"
        mv -f "$TMP_FILE" "$archive"
        TMP_FILE=""
        CHANGED=1
        echo "$(basename "$archive"): updated"
      fi
    fi

    if [[ "$UPLOAD" -eq 1 ]]; then
      if [[ "$FORCE" -eq 1 || "$CHANGED" -eq 1 || "$(remote_size "$url")" != "$(stat -c %s "$archive")" ]]; then
        upload "$archive"
      else
        echo "$(basename "$archive"): already on the server"
      fi
    fi
  fi

  # verify the server copy (by size: downloading the archives takes long)
  if [[ "$VERIFY_ONLY" -eq 1 || "$UPLOAD" -eq 1 ]]; then
    if [[ ! -f "$archive" ]]; then
      echo "Error: local archive not found: $archive" >&2
      exit 1
    fi
    if [[ "$(remote_size "$url")" == "$(stat -c %s "$archive")" ]]; then
      echo "$url: OK"
    else
      echo "Error: $url is missing or differs from $archive." >&2
      FAILED=1
    fi
    check_mirror "$archive" "$(basename "$archive")"
  fi
done

[[ "$FAILED" -eq 1 ]] && exit 1

# devel: point Artifacts.toml to the new archives
if [[ "$CHANNEL" == "dev" && "$VERIFY_ONLY" -eq 0 ]]; then
  if [[ "$(git -C "$NA_DIR" rev-parse --abbrev-ref HEAD)" == "devel" ]]; then
    julia --startup-file=no "$SCRIPT_DIR/update_artifacts.jl" dev
    if git -C "$NA_DIR" diff --quiet HEAD -- Artifacts.toml; then
      echo "Artifacts.toml: unchanged"
    elif [[ "$UPLOAD" -eq 0 ]]; then
      echo "Artifacts.toml updated, but not committed: the archives were not uploaded."
    else
      # only this file, not the other changes
      git -C "$NA_DIR" commit -q -m "update: artifacts" -- Artifacts.toml
      echo "Artifacts.toml updated and committed"
      if ! git -C "$NA_DIR" push codeberg devel; then
        echo "Error: could not push devel; run later: git -C \"$NA_DIR\" push codeberg devel" >&2
        exit 1
      fi
    fi
  else
    echo "Note: devel is not checked out in $NA_DIR; Artifacts.toml was not updated."
  fi
fi

exit 0
