#!/usr/bin/env python3
"""Float check of the singlet/triplet crossing between g=0.50 and 0.55 (open 4x4).
Claude Opus 5.5 for GavinNull, CC BY 4.0.  F(g) = E(lowest excited S=0) - E(lowest S=1)."""
import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_k, "1")
import numpy as np
from scipy.optimize import brentq
from core import Sector, weights, low, S2

S0, S1 = Sector(8), Sector(9)
def F(g):
    J = [1.0] * 24 + [g] * 18
    w, V = low(S0.Hfloat(J), 8)
    s = [w[k] for k in range(8) if abs(S2(S0, V[:, k])) < 1e-6]
    et = low(S1.Hfloat(J), 1)[0][0]
    return s[1] - et
f0, f1 = F(0.50), F(0.55)
print(f"F(0.50)={f0:.11f}  F(0.55)={f1:.11f}")
gs = brentq(F, 0.50, 0.55, xtol=1e-14, rtol=1e-15)
print(f"g*={gs:.14f}  F(g*-1e-8)={F(gs-1e-8):.3e}  F(g*+1e-8)={F(gs+1e-8):.3e}")
