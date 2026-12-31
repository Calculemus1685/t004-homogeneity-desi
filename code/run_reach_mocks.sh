#!/bin/bash
# Phase 5, reach of the tests; 100 mocks per class, restartable. Usage: run_reach_mocks.sh PROJECT_DIR PYTHON [WORKERS]     2 threads each, about 4 GB for the f classes
P=$1; PY=$2; export T004_THREADS=2 OMP_WAIT_POLICY=passive PYTHONWARNINGS=ignore
{ for s in 0 25 50 75; do for c in ${4:-f20+f10+f40+f05 L250 L150 L400}; do echo $c $s $((s+25)); done; done; } | xargs -P ${3:-4} -L 1 bash -c "$PY $P/code/reach_mocks.py $P \$0 \$1 \$2 || echo FAILED \$0 \$1"
