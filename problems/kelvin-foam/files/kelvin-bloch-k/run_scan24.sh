#!/bin/sh
# finest mesh: wedge grid with step pi/4 plus the small-|theta| shells, 8 worker processes
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY="timeout 3000 taskset -c 0-15 ${PYTHON:-python}"
$PY kscan.py scan 24 4,12 k_all16.json scan_m24.jsonl 8 > log_m24.txt 2>&1