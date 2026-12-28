#!/bin/sh
# Run a command inside the holdfast-omc image with the repository mounted at /work (from Git Bash on Windows).
REPO="$(cd "$(dirname "$0")/../.." && (pwd -W 2>/dev/null || pwd))"
MSYS_NO_PATHCONV=1 docker run --rm -v "$REPO:/work" -v hfomc-build:/tmp/hfomc -w /work/adapters/openmodelica holdfast-omc:1 "$@"
