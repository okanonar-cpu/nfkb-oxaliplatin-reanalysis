#!/usr/bin/env bash
# Fail-fast entry point; see README for data retrieval and validation status.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
export R_LIBS_USER="$PWD/rlib${R_LIBS_USER:+:$R_LIBS_USER}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-2}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-2}"
exec "${PYTHON:-python}" workflow.py "$@"
