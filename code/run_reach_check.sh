#!/bin/bash
# Revision: the mixed catalogues again on 100 new fields (seeds 100-199), with a fractal-free class for false alarms. Restartable. Usage: run_reach_check.sh PROJECT_DIR PYTHON [WORKERS]
P=$1; PY=$2; export T004_THREADS=2 OMP_WAIT_POLICY=passive PYTHONWARNINGS=ignore
{ for s in 100 125 150 175; do echo f00+f05+f10+f20+f40 $s $((s+25)); done; } | xargs -P ${3:-4} -L 1 bash -c "$PY $P/code/reach_mocks.py $P \$0 \$1 \$2 mocks_reach_check || echo FAILED \$0 \$1"
