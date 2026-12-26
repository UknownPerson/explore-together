"""Adversarial float64 search for negative (sequence - alt) energy with every step height >= hmin."""
import itertools, sys
import numpy as np
from scipy.special import kv, gammaln
from scipy.optimize import minimize

QMAX = 900
reps = {}
M = int((4 * QMAX / 3) ** 0.5) + 2
for m in range(-M, M + 1):
    for n in range(-M, M + 1):
        q = m * m - m * n + n * n
        if 0 < q <= QMAX and q % 3:
            reps[q] = reps.get(q, 0) + 1
Q = np.array(sorted(reps)); R = np.array([reps[q] for q in Q], float)


def F(p, a, z):
    A = a * a * np.sqrt(3) / 2
    g = 2 * np.pi / a * np.sqrt(4 * Q / 3)
    gz = g * z
    term = 2 * np.pi * np.exp(-gammaln(p)) * (g / (2 * z)) ** (p - 1) * kv(p - 1, gz)
    return 1.5 * np.sum(R * term) / A


def G(a, z):
    return 2 * F(3, a, z) - F(6, a, z)


def diff(a, hs, eps, kmax=14):
    n = len(hs)
    per = n if n % 2 == 0 else 2 * n
    tot = 0.0
    for i in range(per):
        z = 0.0; s1 = 0; s2 = 0
        for k in range(1, kmax + 1):
            j = (i + k - 1) % per
            z += hs[j % n]; s1 += eps[j % n]; s2 += 1 if j % 2 == 0 else -1
            if (s1 % 3 == 0) != (s2 % 3 == 0):
                tot += G(a, z) if s2 % 3 == 0 else -G(a, z)
    return tot / per


def words(nmax):
    seen = set()
    for n in range(1, nmax + 1):
        for w in itertools.product((1, -1), repeat=n):
            if w[0] != 1:
                continue
            if n % 2 == 0 and all(w[i] != w[i + 1] for i in range(n - 1)) and w[-1] != w[0]:
                continue  # already alternating
            key = min(tuple(w[i:] + w[:i]) for i in range(n))
            if key in seen:
                continue
            seen.add(key)
            yield w


def run(hmin, nmax, starts, seed=1):
    rng = np.random.default_rng(seed)
    best = []
    for w in words(nmax):
        n = len(w)
        f = lambda x: diff(x[0], x[1:], w) * 1e6
        bounds = [(0.96, 0.99)] + [(hmin, 2.5)] * n
        b = (np.inf, None)
        for s in range(starts):
            x0 = np.r_[0.96 + 0.03 * rng.random(), hmin + rng.exponential(0.15, n)]
            if s == 0:
                x0 = np.r_[0.96, np.full(n, hmin)]
            x0 = np.clip(x0, [lo for lo, _ in bounds], [hi for _, hi in bounds])
            r = minimize(f, x0, method='L-BFGS-B', bounds=bounds)
            if r.fun < b[0]:
                b = (r.fun, r.x)
        best.append((b[0] / 1e6, w, b[1]))
    best.sort(key=lambda t: t[0])
    return best


if __name__ == '__main__':
    hmin = float(sys.argv[1]); nmax = int(sys.argv[2]); starts = int(sys.argv[3])
    res = run(hmin, nmax, starts)
    print('hmin', hmin, 'words', len(res))
    for v, w, x in res[:8]:
        print('%.6e' % v, ''.join('+' if e > 0 else '-' for e in w), 'a=%.6f' % x[0],
              'h=' + ','.join('%.6f' % h for h in x[1:]))
    print('min over all words %.6e' % res[0][0])
