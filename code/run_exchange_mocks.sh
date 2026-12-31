#!/bin/bash
# Phase 4 mocks, 100 per class, restartable. Usage: run_exchange_mocks.sh PROJECT_DIR PYTHON     6 workers x 2 threads; LRG (b) needs 4 GB per worker
P=$1; PY=$2; export T004_THREADS=2 OMP_WAIT_POLICY=passive PYTHONWARNINGS=ignore
{ for s in 0 25 50 75; do for t in "LRG_NGC b" "VL5z_R25 b" "BGS215_NGC b" "VL5z_R25 a" "BGS215_NGC a" "LRG_NGC a" "LRG_NGC c" "LRG_NGC cL" "LRG_NGC cLv" "VL5z_R25 c" "VL5z_R25 cL" "BGS215_NGC c" "BGS215_NGC cL"; do echo $t $s $((s+25)); done; done; } |
xargs -P 6 -L 1 bash -c "$PY $P/code/exchange_mocks.py $P \$0 \$1 \$2 \$3 || echo FAILED \$0 \$1 \$2"
