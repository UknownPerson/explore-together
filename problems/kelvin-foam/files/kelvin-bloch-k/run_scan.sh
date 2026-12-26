#!/bin/sh
# run from the work directory; numpy/scipy single-threaded, 12 worker processes
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY="timeout 3000 taskset -c 0-15 ${PYTHON:-python}"
$PY kscan.py scan 8 4 k_all8.json scan_m8.jsonl 12 > log_m8.txt 2>&1
$PY kscan.py scan 12 4 k_all8.json scan_m12.jsonl 12 > log_m12.txt 2>&1
$PY kscan.py scan 16 4,8 k_all16.json scan_m16.jsonl 12 > log_m16.txt 2>&1
