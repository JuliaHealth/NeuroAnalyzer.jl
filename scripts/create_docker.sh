#! /usr/bin/env bash

# build the NeuroAnalyzer Docker image and push it to Docker Hub
#
# usage: create_docker.sh [version]
#   version  git tag of the release (e.g. 0.27.1): the image installs this version and is
#            pushed as neuroanalyzer/neuroanalyzer:<version> and :latest; without a version,
#            the main branch is installed and only :latest is pushed
#
# Docker Hub login: with NA_DOCKER_USER and NA_DOCKER_TOKEN set (access token), the login is
# non-interactive; otherwise docker login asks for the credentials (or uses stored ones)

# fail on errors
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DOCKERFILE="$(dirname "$SCRIPT_DIR")/Dockerfile"
IMAGE="neuroanalyzer/neuroanalyzer"
VERSION="${1:-}"

if [[ -n "$VERSION" && ! "$VERSION" =~ ^[0-9]+\.[0-9]+\.[0-9]+$ ]]; then
  echo "Error: version '$VERSION' is not MAJOR.MINOR.PATCH (e.g. 0.27.1)." >&2
  exit 1
fi

command -v docker &>/dev/null || { echo "Error: docker not found in PATH." >&2; exit 1; }
docker info > /dev/null 2>&1 || { echo "Error: Docker daemon is not running." >&2; exit 1; }

# login first: fail before the (long) build
# with a token: login and push use a temporary Docker configuration, removed on exit, so
# the credentials are not stored on disk (the build uses the normal configuration: plugins)
PUSH_ENV=()
if [[ -n "${NA_DOCKER_USER:-}" && -n "${NA_DOCKER_TOKEN:-}" ]]; then
  AUTH_CFG="$(mktemp -d)"
  trap 'rm -rf "$AUTH_CFG"' EXIT
  PUSH_ENV=(env "DOCKER_CONFIG=$AUTH_CFG")
  printf '%s' "$NA_DOCKER_TOKEN" |
    "${PUSH_ENV[@]}" docker login -u "$NA_DOCKER_USER" --password-stdin 2>&1 |
    grep -v -i -e "credentials are stored unencrypted" -e "credential helper" -e "credential-store" -e "^$" || true
  # the login must have succeeded (the output was filtered)
  [[ -s "$AUTH_CFG/config.json" ]] || { echo "Error: Docker Hub login failed." >&2; exit 1; }
else
  docker login
fi

# the Dockerfile copies no files: build without a context
# (the repository, with .git, is not sent to the daemon)
docker build --pull --build-arg "NA_REV=${VERSION:-main}" -t "$IMAGE:latest" - < "$DOCKERFILE"
if [[ -n "$VERSION" ]]; then
  docker tag "$IMAGE:latest" "$IMAGE:$VERSION"
  "${PUSH_ENV[@]}" docker push "$IMAGE:$VERSION"
fi
"${PUSH_ENV[@]}" docker push "$IMAGE:latest"
