"""Window-sensitivity table and L^-2 + L^-6 rows (j1j2-cylinder-holdout sec. 1-2).
Usage: python verify_windows.py readings.txt   (uses roots printed by verify_supp5.py)"""
import sys
import numpy as np
sys.path.insert(0, __file__.rsplit('\\', 1)[0].rsplit('/', 1)[0])
from verify_fit import fit_cols, rmse, LS

D = np.loadtxt(sys.argv[1]); Q0, T0 = D[:, 1].copy(), D[:, 3].copy()
roots = {  # (Q12, T12, Q14, T14) from verify_supp5.py output
    'all4': (0.450550, 0.510106, 0.465149, 0.515666), 'low3': (0.450868, 0.508727, 0.462202, 0.514622),
    'high3': (0.449944, 0.511216, 0.484660, 0.516205), 'low2': (0.452395, 0.507421, 0.457954, 0.515285)}
x = 1.0 / LS
for w, (q12, t12, q14, t14) in roots.items():
    Q, T = Q0.copy(), T0.copy(); Q[3], T[3], Q[4], T[4] = q12, t12, q14, t14
    out = []
    for tr, te in (((6, 8, 10), (12, 14)), ((6, 8, 10, 12), (14,))):
        i, j = np.isin(LS, tr), np.isin(LS, te)
        free = fit_cols(x[i], Q[i], T[i]); single = fit_cols(x[i], Q[i], T[i], 0.0)
        ordered = free if free[2] >= free[0] else single
        m = lambda v: rmse(fit_cols(x[i], Q[i], T[i], v), x[j], Q[j], T[j]) ** 2
        k = (m(0.02) - 2 * m(0.01) + m(0)) / (2e-4); B = 0.01 - (m(0.01) - m(0)) / (0.01 * k)
        out.append((rmse(single, x[j], Q[j], T[j]), rmse(ordered, x[j], Q[j], T[j]), free[2] - free[0], B))
    (s3, o3, _, _), (_, _, w1, B1) = out
    # p=2 row 3
    i, j = np.isin(LS, (6, 8, 10)), np.isin(LS, (12, 14)); x2 = 1.0 / LS ** 2
    f2 = fit_cols(x2[i], Q[i], T[i]); s2 = fit_cols(x2[i], Q[i], T[i], 0.0); o2 = f2 if f2[2] >= f2[0] else s2
    print(f'{w:6s} row3 p=1 single {s3:.6f} ordered {o3:.6f} | row3 p=2 single {rmse(s2, x2[j], Q[j], T[j]):.6f}'
          f' ordered {rmse(o2, x2[j], Q[j], T[j]):.6f} | row1 p=1 what {w1:+.5f} B {B1:+.5f}')

# L^-2 + L^-6 (omega = 4), row 1 (train 6-12, test 14), and what with/without L=6
Q, T = Q0, T0
X = np.c_[1.0 / LS ** 2, 1.0 / LS ** 6]


def fit2(idx, w=None):
    n = idx.sum(); o, z = np.ones(n), np.zeros((n, 2))
    if w is None:
        A = np.block([[o[:, None], X[idx], np.zeros((n, 1)), z], [np.zeros((n, 1)), z, o[:, None], X[idx]]])
        c = np.linalg.lstsq(A, np.r_[Q[idx], T[idx]], rcond=None)[0]; return c[0], c[1:3], c[3], c[4:6]
    A = np.block([[o[:, None], X[idx], z], [o[:, None], z, X[idx]]])
    c = np.linalg.lstsq(A, np.r_[Q[idx], T[idx] - w], rcond=None)[0]; return c[0], c[1:3], c[0] + w, c[3:5]


i = LS <= 12; j = ~i
fr = fit2(i); sg = fit2(i, 0.0); od = fr if fr[2] >= fr[0] else sg
pred = lambda P, k: np.r_[P[0] + X[k] @ P[1], P[2] + X[k] @ P[3]]
e = lambda P: np.sqrt(np.mean((pred(P, j) - np.r_[Q[j], T[j]]) ** 2))
print(f'2+6 row1: what {fr[2]-fr[0]:.5f} single {e(sg):.6f} ordered {e(od):.6f}; '
      f'without L=6 (8-12, exact interp.) what {fit2((LS >= 8) & i)[2] - fit2((LS >= 8) & i)[0]:.5f}')
