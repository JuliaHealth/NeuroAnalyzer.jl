#! /usr/bin/env bash

# fail on errors
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
cd "$SCRIPT_DIR"
 
rm -rf build
cat header.md > src/index.md
# the index is generated from the docstrings in the source files (see template.jl)
julia --startup-file=no template.jl src/index.md
 