"""Exact (float64) separately-optimised gap for the isolated-defect sequence with finite period N."""
import sys
import numpy as np
from scipy.special import zeta
import search2

A_ = 0.96


def common(hs):
    """In-plane + g=0 parts of M6, M12 (identical for sequence and alt with the same heights)."""
    n = len(hs); H = sum(hs); a = A_
    A = a * a * np.sqrt(3) / 2
    h = np.array(hs)
    out = []
    for p in (3, 6):
        g0 = 0.0
        for i in range(n):
            c = np.cumsum(np.roll(h, -i))
            g0 += np.sum(H ** (2 - 2 * p) * zeta(2 * p - 2, c / H))
        out.append(search2.inplane(p, a) / 2 + np.pi / ((p - 1) * A) * g0 / n)
    return out


def bessel(hs, eps, per, kmax=14):
    n = len(hs); out = []
    for p in (3, 6):
        tot = 0.0
        for i in range(per):
            z = 0.0; s = 0
            for k in range(1, kmax + 1):
                j = (i + k - 1) % per
                z += hs[j % n]; s += eps[j % len(eps)]
                tot += search2.Sbes(p, A_, z, s % 3 == 0)
        out.append(tot / per)
    return out


def gap(b, rho, N):
    hs = [b, b] + [rho * b] * (N - 2)
    eps = [1] + [1 if j % 2 == 1 else -1 for j in range(1, N)]
    alt = [1 if j % 2 == 0 else -1 for j in range(2 * N)]
    c6, c12 = common(hs)
    o6, o12 = bessel(hs, eps, 2 * N)
    a6, a12 = bessel(hs, alt, 2 * N)
    Mo6, Mo12, X, Y = c6 + o6, c12 + o12, c6 + a6, c12 + a12
    u, v = X - Mo6, Y - Mo12
    y0 = X / Y
    return dict(orig_scale=2 * u - v, C=2 * u * y0 - v * y0 ** 2, sep=-Mo6 ** 2 / Mo12 + X ** 2 / Y,
                X=X, Y=Y, y0=y0)


if __name__ == '__main__':
    for arg in sys.argv[1:]:
        b, rho, N = arg.split(':'); b = float(b); N = int(N)
        rho = eval(rho, {})
        r = gap(b, rho, N)
        print('b %.4f rho %.6f N %d  y0 %.6f  orig-scale %.6e  C %.6e  separately %.6e' %
              (b, rho, N, r['y0'], r['orig_scale'], r['C'], r['sep']), flush=True)
