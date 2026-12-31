#!/bin/bash
# All mocks of phase 2: 3 workers x 3 threads, restartable (existing files are skipped). Usage: run_all_mocks.sh PROJECT_DIR PYTHON
P=$1; PY=$2; export T004_THREADS=3
{ for s in 0 20 40 60 80; do
    for c in c cL cLv; do echo LRG_NGC $c $s $((s+20)) 3000; done
    for c in c cL; do echo BGS215_NGC $c $s $((s+20)) 3000; echo VL5_R25 $c $s $((s+20)) 0; done
    for c in a b; do echo LRG_NGC $c $s $((s+20)) 10000; echo BGS215_NGC $c $s $((s+20)) 10000; echo VL5_R25 $c $s $((s+20)) 0; done
  done; } | xargs -P 3 -L 1 bash -c "$PY $P/code/run_mocks.py $P \$0 \$1 \$2 \$3 --ncen \$4 || echo FAILED \$0 \$1 \$2"
