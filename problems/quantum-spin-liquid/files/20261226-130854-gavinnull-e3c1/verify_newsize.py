"""Single new size: range of d_L over all bounded-curvature curves consistent with Fig 2(a)
(e=0.003) for w=0 and w=0.010; first even L in 16..100 with D1 - U0 > 4*eta, eta=0.0005.
Usage: python verify_newsize.py readings.txt"""
import sys
import numpy as np
from scipy.optimize import linprog

D = np.loadtxt(sys.argv[1]); Q, T = D[:, 1], D[:, 3]
LS = np.array([6, 8, 10, 12, 14]); t = 6.0 / LS; e = 0.003


def d_range(f, w, L):
    # vars aQ,bQ,cQ,bT,cT ; aT = aQ + w
    rows, rhs = [], []
    for y, (ib, ic), off in ((Q, (1, 2), 0.0), (T, (3, 4), w)):
        for ti, yi in zip(t, y):
            v = np.zeros(5); v[0] = 1; v[ib] = ti; v[ic] = ti * ti
            rows += [v, -v]; rhs += [yi - off + e, -yi + off + e]
        for sg in (1, -1):
            v = np.zeros(5); v[ic] = sg; v[ib] = f; rows.append(v); rhs.append(0.0)
        v = np.zeros(5); v[ib] = 1; rows.append(v); rhs.append(0.0)
    s = 6.0 / L
    c = np.array([0, -s, -s * s, s, s * s])          # d_L - w
    lo = linprog(c, A_ub=rows, b_ub=rhs, bounds=[(None, None)] * 5, method='highs')
    hi = linprog(-c, A_ub=rows, b_ub=rhs, bounds=[(None, None)] * 5, method='highs')
    if lo.status or hi.status:
        return None
    return w + lo.fun, w - hi.fun


for f in (0.05, 0.10, 0.21):
    first = None
    for L in range(16, 101, 2):
        r0, r1 = d_range(f, 0.0, L), d_range(f, 0.010, L)
        if r0 is None or r1 is None:
            print(f'f={f}: infeasible hypothesis at L={L}'); break
        sep = r1[0] - r0[1]
        if L in (16, 20, 28, 36):
            print(f'  f={f} L={L}: d0 in [{r0[0]:.5f},{r0[1]:.5f}] d1 in [{r1[0]:.5f},{r1[1]:.5f}] D1-U0={sep:.5f}')
        if sep > 0.002 and first is None:
            first = L
    print(f'f={f}: first L with D1-U0 > 0.002: {first}')
