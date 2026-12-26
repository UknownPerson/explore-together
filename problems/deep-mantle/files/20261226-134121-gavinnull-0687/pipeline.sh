#!/bin/sh
# Order of the verification pipeline (after run_modes.py and extract.py). Single-threaded math libraries.
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
P=${PY:-python3}
SPH=data/SP12RTS..ES.sph
echo "== cst";      $P cst.py data/cst-coef.dat
echo "== sp12";     $P sp12.py $SPH 2850 2
echo "== prem";     $P prem.py data/PREM_1s.csv
echo "== modes";    $P collect.py
echo "== calib";    $P calib.py
echo "== readsup";  $P readsup.py
echo "== fig2cal";  $P fig2cal.py
echo "== fig2self"; $P fig2self.py
echo "== fig2xfer"; $P fig2xfer.py
echo "== ampcheck"; $P ampcheck.py $SPH
echo "== holdout";  $P holdout_v.py $SPH
echo "== extra";    $P extra_v.py $SPH
echo "== xfer_q";   $P xfer_q.py $SPH
