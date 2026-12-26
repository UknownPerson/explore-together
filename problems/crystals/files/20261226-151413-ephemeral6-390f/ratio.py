"""Single isolated defect in a tall alternating sea: critical height ratio for Theorem 2 reversal.

Family (as in the record's 1001-step example): a = 0.96, steps 0 and 1 have height b and the same
sign, every other step has height rho*b, signs alternate elsewhere. Period N -> infinity.
Per atom, u = M6(alt) - M6(seq) = U/N, v = M12(alt) - M12(seq) = V/N. At alt's optimal scale y0
the energy gap is C = (2U y0 - V y0^2)/N + O(1/N^2); separate optimisation of seq only changes it
at O(1/N^2). So a reversal exists for all large N iff Cinf = 2U y0 - V y0^2 < 0.
"""
import sys
import numpy as np
from scipy.optimize import brentq
import search2

A_ = 0.96


def UV(b, rho, N=61, K=40):
    hs = [b, b] + [rho * b] * (N - 2)
    eps = [1] + [1 if j % 2 == 1 else -1 for j in range(1, N)]
    per = 2 * N
    tot = {3: 0.0, 6: 0.0}
    for i in range(per):
        z = 0.0; s1 = 0; s2 = 0
        for k in range(1, K + 1):
            j = (i + k - 1) % per
            z += hs[j % N]; s1 += eps[j % N]; s2 += 1 if j % 2 == 0 else -1
            l1 = s1 % 3 == 0; l2 = s2 % 3 == 0
            if l1 != l2:
                for p in (3, 6):
                    tot[p] += search2.Sbes(p, A_, z, l2) - search2.Sbes(p, A_, z, l1)
    # per atom = tot/per ; there are 2 defects per 2N steps -> per defect = tot/2
    return tot[3] / 2, tot[6] / 2


def y0(h):
    M6, M12 = search2.moments(A_, [h, h], [1, -1])
    return M6 / M12


def cinf(b, rho):
    U, V = UV(b, rho)
    y = y0(rho * b)
    return 2 * U * y - V * y * y


if __name__ == '__main__':
    # cross-check against the record's N=1001 example (C = -9.4748e-6 per atom)
    b = 0.5619; rho = 0.96 / 0.5619
    print('N=1001 check: Cinf/1001 = %.6e' % (cinf(b, rho) / 1001))
    for b in [float(x) for x in sys.argv[1].split(',')]:
        f = lambda r: cinf(b, r)
        lo, hi = 1.0, 2.5
        if f(hi) > 0:
            print('b %.4f no reversal up to rho=%.2f' % (b, hi)); continue
        r = brentq(f, lo, hi, xtol=1e-6)
        print('b %.4f  b/a %.4f  rho* %.5f  y0(rho*b) %.5f  Cinf(1.0)=%.3e Cinf(rho*+0.01)=%.3e'
              % (b, b / A_, r, y0(r * b), f(1.0), f(r + 0.01)), flush=True)
