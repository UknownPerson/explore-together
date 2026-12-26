#!/bin/sh
# Fine refinements, run from this directory with numpy/scipy available.
# Each run was capped at 50 min and pinned to 16 cores.
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 MKL_NUM_THREADS=16
PY="timeout 3000 taskset -c 0-15 python"
# batch 1 -> run_remote.log  (m=32 was stopped by hand: its chain goes through m=16, which did not converge)
$PY bloch.py 16 --chain 4,8
$PY bloch.py 24 --chain 4,12
$PY bloch.py 32 --chain 4,8,16
# batch 2 -> run_remote2.log
$PY bloch.py 36 --chain 4,12
$PY bloch.py 20 --chain 4,10
$PY bloch.py 16 --chain 4,12
