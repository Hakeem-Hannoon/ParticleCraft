#!/usr/bin/env bash
set -euo pipefail
cd -- "${SLURM_SUBMIT_DIR:?}"
module load StdEnv/2023 gcc python/3.11.5
export OMP_NUM_THREADS=1 OMP_PROC_BIND=false OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONNOUSERSITE=1
exec python3 acceptance.py
