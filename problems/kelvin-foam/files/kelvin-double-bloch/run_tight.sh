#!/bin/sh
# Second repair round: tight inertia brackets around the lowest cluster
# (--tight) and, for m<=4, the dense Bunch-Kaufman counts at every shift (--dense).
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY="timeout 3000 ${PYTHON:-python}"
i=10
for a in "1 all --dense --tight" "2 all --dense --tight" "3 all --dense --tight" "4 all --dense --tight" \
         "6 --tight" "8 --tight" "12 --tight" "6 --chain 3 --tight" "8 --chain 4 --tight" "12 --chain 4 --tight" \
         "16 --chain 4,8 --tight" "20 --chain 4,10 --tight" "24 --chain 4,12 --tight" "36 --chain 4,12 --tight"; do
  $PY inertia.py $a > tight_$i.log 2>&1 &
  i=$((i + 1))
done
wait
cat tight_*.log > run_tight.log
