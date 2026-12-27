#!/bin/sh
set -eu
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 recompute.py
Rscript replay_map.R
python3 coverage_check.py
Rscript extra.R
(cd rabbit && Rscript run.R && Rscript alltraits.R)
python3 verify.py
