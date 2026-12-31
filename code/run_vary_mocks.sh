#!/bin/bash
# Phase 5, homogeneous mocks under varied sample, volume, sky region and distance law; 100 per cap, restartable. Usage: run_vary_mocks.sh PROJECT_DIR PYTHON     4 workers x 2 threads, about 4 GB each
P=$1; PY=$2; export T004_THREADS=2 OMP_WAIT_POLICY=passive PYTHONWARNINGS=ignore
$PY $P/code/make_grids.py $P
{ for c in NGC SGC; do for s in 0 25 50 75; do echo $c $s $((s+25)); done; done; } | xargs -P 4 -L 1 bash -c "$PY $P/code/vary.py $P mock \$0 \$1 \$2 || echo FAILED \$0 \$1"
