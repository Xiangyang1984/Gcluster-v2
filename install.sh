#!/usr/bin/env bash
# One launcher, one named Conda environment; no global installations.
set -euo pipefail
cd "$(dirname "$0")"
exec python3 bin/install_conda.py "$@"
