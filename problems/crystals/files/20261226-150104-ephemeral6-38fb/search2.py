"""Theorem 2 search: separately scale-optimized energy, sequence minus alt, same heights.

Shape only matters, so a = 0.96, b = min h >= 0.54, every h in [b, 1.1 b]."""
import sys
import numpy as np
from scipy.special import kv, gammaln, zeta
from scipy.optimize import minimize
import search

Q = search.Q; R = search.R  # only 3 does not divide q (offset differences)
QMAX = 900
allr = {}
M = int((4 * QMAX / 3) ** 0.5) + 2
for m in range(-M, M + 1):
    for n in range(-M, M + 1):
        q = m * m - m * n + n * n
        if 0 < q <= QMAX:
            allr[q] = allr.get(q, 0) + 1
QA = np.array(sorted(allr)); RA = np.array([allr[q] for q in QA], float)
PH1 = np.where(QA % 3 == 0, 1.0, -0.5)


def Sbes(p, a, z, same):
    A = a * a * np.sqrt(3) / 2
    g = 2 * np.pi / a * np.sqrt(4 * QA / 3)
    t = 2 * np.pi * np.exp(-gammaln(p)) * (g / (2 * z)) ** (p - 1) * kv(p - 1, g * z)
    return np.sum(RA * t * (1.0 if same else PH1)) / A


def inplane(p, a):
    # 6 zeta(p) L(p, chi_-3), L via Hurwitz
    L = (zeta(p, 1 / 3) - zeta(p, 2 / 3)) / 3 ** p
    return 6 * zeta(p, 1) * L / a ** (2 * p)


def moments(a, hs, eps, kmax=14):
    n = len(hs); per = n if n % 2 == 0 else 2 * n
    A = a * a * np.sqrt(3) / 2
    H = sum(hs)
    out = []
    for p in (3, 6):
        m = inplane(p, a) / 2
        bes = 0.0
        for i in range(per):
            z = 0.0; s = 0
            for k in range(1, kmax + 1):
                j = (i + k - 1) % n
                z += hs[j]; s += eps[j]
                bes += Sbes(p, a, z, s % 3 == 0)
        m += bes / per
        g0 = 0.0
        for i in range(n):
            c = 0.0
            for r in range(n):
                c += hs[(i + r) % n]
                g0 += H ** (2 - 2 * p) * zeta(2 * p - 2, c / H)
        m += np.pi / ((p - 1) * A) * g0 / n
        out.append(m)
    return out


def estar(a, hs, eps):
    M6, M12 = moments(a, hs, eps)
    return -M6 * M6 / M12


def gap(x, w):
    b = x[0]; hs = [b * (1 + 0.1 * s) for s in x[1:]]
    n = len(w); per = n if n % 2 == 0 else 2 * n
    alt = [1 if j % 2 == 0 else -1 for j in range(per)]
    hs2 = [hs[j % n] for j in range(per)]
    return estar(0.96, hs, list(w)) - estar(0.96, hs2, alt)


if __name__ == '__main__':
    nmax = int(sys.argv[1]); starts = int(sys.argv[2])
    rng = np.random.default_rng(2)
    res = []
    for w in search.words(nmax):
        n = len(w)
        bounds = [(0.54, 1.6)] + [(0, 1)] * n
        best = (np.inf, None)
        for s in range(starts):
            x0 = np.r_[0.54 + rng.random() * 0.4, rng.random(n)] if s else np.r_[0.54, np.zeros(n)]
            r = minimize(lambda x: gap(x, w) * 1e4, x0, method='L-BFGS-B', bounds=bounds)
            if r.fun < best[0]:
                best = (r.fun / 1e4, r.x)
        res.append((best[0], w, best[1]))
    res.sort(key=lambda t: t[0])
    print('words', len(res))
    for v, w, x in res[:6]:
        b = x[0]
        print('%.6e' % v, ''.join('+' if e > 0 else '-' for e in w), 'b=%.5f' % b,
              'h/b=' + ','.join('%.4f' % (1 + 0.1 * s) for s in x[1:]))
    print('min gap %.6e' % res[0][0])
