"""B robustness radius / error-bar bound, and f-threshold for the four-point-root readout.
Usage: python verify_extra.py readings.txt"""
import sys
import numpy as np
sys.path.insert(0, __file__.rsplit('\\', 1)[0].rsplit('/', 1)[0])
from verify_fit import fit_cols, rmse, LS, f_threshold

D = np.loadtxt(sys.argv[1]); Q, T, Qb, Tb = D[:, 1], D[:, 3], D[:, 2], D[:, 4]
x = 1.0 / LS


def Bval(Q, T, tr, te):
    i, j = np.isin(LS, tr), np.isin(LS, te)
    m = lambda v: rmse(fit_cols(x[i], Q[i], T[i], v), x[j], Q[j], T[j]) ** 2
    k = (m(0.02) - 2 * m(0.01) + m(0)) / 2e-4
    return 0.01 - (m(0.01) - m(0)) / (0.01 * k)


splits = [((6, 8, 10, 12), (14,)), ((8, 10, 12), (14,)), ((6, 8, 10), (12, 14)), ((8, 10), (12, 14)),
          ((6, 8, 10), (12,)), ((8, 10), (12,))]
for tr, te in splits:
    B0 = Bval(Q, T, tr, te)
    # B is linear in the data (q depends only on sizes): gradient by unit finite differences
    cQ = np.array([(Bval(Q + 1e-6 * (np.arange(5) == k), T, tr, te) - B0) / 1e-6 for k in range(5)])
    cT = np.array([(Bval(Q, T + 1e-6 * (np.arange(5) == k), tr, te) - B0) / 1e-6 for k in range(5)])
    rad = abs(B0) / np.sum(abs(cQ) + abs(cT))
    bmax = B0 + np.sum(abs(cQ) * Qb + abs(cT) * Tb)
    print(f'{str(tr):16s}{str(te):9s} B={B0:+.5f} radius_to_zero={rad:.6f} Bmax(bars)={bmax:+.5f}')

Q4, T4 = Q.copy(), T.copy(); Q4[3], T4[3], Q4[4], T4[4] = 0.450550, 0.510106, 0.465149, 0.515666
print('f threshold (w=0.010, e=0.003), four-point-root readout: %.6f' % f_threshold(Q4, T4))
