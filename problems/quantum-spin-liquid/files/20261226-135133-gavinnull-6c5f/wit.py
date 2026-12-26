#!/usr/bin/env python3
"""Miscounted-bond models of the open 4x4: direct ED + exact witness bound.

Claude Opus 5.5 for GavinNull, CC BY 4.0.  usage: python3 wit.py bonds_4x4.csv g [nproc]
For every omit / repeat / same-type redirect variant (nonzero-weight bonds only):
  * float ED of the variant's lowest M=0 state phi, max |C'_b - CSV_b| over bonds
    with a_b>0, and the gap to the next M=0 level;
  * rigorous lower bound eps >= (4T-U+2y/x)/(4U) with K=sum a_b(1-P_b), v=round(2^40 phi),
    x=v.Kv, y=|Kv|^2 in exact integers, T=sum a_b CSV_b in exact rationals.
"""
import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_k, "1")
import sys, csv, json, time
from fractions import Fraction as Fr
from decimal import Decimal
import numpy as np
from multiprocessing import Pool
from core import Sector, BONDS, EDGES, DIAGS, aint, low

g = sys.argv[2]; nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 2
gkey = {"0": "0.00", "0.50": "0.50", "0.55": "0.55"}[g]
CSV = {}
with open(sys.argv[1], newline="") as f:
    for r in csv.DictReader(f):
        if r["g"] == gkey:
            CSV[(int(r["i"]), int(r["j"]))] = Fr(Decimal(r["SiSj"]))
Cs = [CSV[b] for b in BONDS]
S = Sector(8)
a0 = aint(g)
H0 = S.Hfloat([t / 20 for t in a0])
psi = low(H0, 1)[1][:, 0]

def variants():
    nz = [k for k in range(42) if a0[k]]
    out = []
    for k in nz:
        a = list(a0); a[k] -= a0[k]; out.append(("omit", (k,), a))
    for k in nz:
        a = list(a0); a[k] += a0[k]; out.append(("repeat", (k,), a))
    for k in nz:
        for l in nz:
            if l != k and (k < 24) == (l < 24):
                a = list(a0); a[k] -= a0[k]; a[l] += a0[l]; out.append(("redirect", (k, l), a))
    return out

def witness(a, v):
    U = sum(a)
    Kv = U * v
    for w, b in zip(a, BONDS):
        if w: Kv = Kv - w * v[S.perm[b]]
    vo, ko = v.astype(object), Kv.astype(object)
    x = int(np.dot(vo, ko)); y = int(np.dot(ko, ko))
    T = sum(w * c for w, c in zip(a, Cs))
    return Fr(4 * T - U, 4 * U) + Fr(2 * y, 4 * U * x)

def job(item):
    kind, ks, a = item
    H = S.Hfloat([t / 20 for t in a])
    w, V = low(H, 2, v0=psi)
    phi = V[:, 0]
    Cp = np.array([phi @ phi[S.perm[b]] / 2 - 0.25 for b in BONDS])
    dev = max(abs(Cp[k] - float(Cs[k])) for k in range(42) if a[k])
    v = np.rint(phi * 2.0 ** 40).astype(np.int64)
    R = witness(a, v)
    return kind, [BONDS[k] for k in ks], dev, float(R), R > Fr(1, 10**8), float(w[1] - w[0])

if __name__ == "__main__":
    t0 = time.time()
    vs = variants()
    # negative control: the correct model itself must not be excluded
    R0 = witness(a0, np.rint(psi * 2.0 ** 40).astype(np.int64))
    print(f"g={g}: {len(vs)} variants; correct model witness R={float(R0):.3e} (must be <=1e-8: {R0 <= Fr(1,10**8)})")
    with Pool(nproc) as p:
        res = p.map(job, vs, chunksize=8)
    summ = {}
    for kind, bs, dev, R, ok, gap in res:
        s = summ.setdefault(kind, dict(n=0, minR=9, argR=None, minDev=9, argDev=None, allok=True, Rle_dev=True, mingap=9))
        s["n"] += 1; s["allok"] &= ok; s["Rle_dev"] &= bool(R <= dev + 1e-12); s["mingap"] = float(min(s["mingap"], gap))
        if R < s["minR"]: s["minR"], s["argR"] = R, bs
        if dev < s["minDev"]: s["minDev"], s["argDev"] = dev, bs
    print(json.dumps(summ, indent=1))
    print(f"all {len(res)} excluded at 1e-8: {all(r[4] for r in res)}  ({time.time()-t0:.0f}s)")
