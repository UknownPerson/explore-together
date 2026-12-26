#!/bin/sh
# Sparse inertia check of the lowest constrained eigenvalues (repair round).
# Run from this directory; each job single-threaded, capped at 50 min.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY="timeout 3000 ${PYTHON:-python}"
for a in "4 all" "6" "8" "12" "6 --chain 3" "8 --chain 4" "12 --chain 4" \
         "16" "16 --chain 4,8" "20 --chain 4,10" "24 --chain 4,12" "36 --chain 4,12"; do
  $PY inertia.py $a > "inertia_$(echo $a | tr ' ,' '__').log" 2>&1 &
done
wait
cat inertia_*.log > run_inertia.log
