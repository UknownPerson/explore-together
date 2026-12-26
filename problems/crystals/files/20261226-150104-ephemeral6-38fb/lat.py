"""Layer sums for stacked triangular lattices via 2D Poisson summation (Bessel K)."""
import mpmath as mp
from functools import lru_cache

mp.mp.dps = 50
QMAX = 1200


def set_precision(dps, qmax):
    global QMAX
    mp.mp.dps = dps
    QMAX = qmax
    _reps.cache_clear()
    S.cache_clear()


@lru_cache(None)
def _reps():
    # r(q): number of (m,n) with m^2 - m n + n^2 = q, 1 <= q <= QMAX
    r = {}
    M = int((4 * QMAX / 3) ** 0.5) + 2
    for m in range(-M, M + 1):
        for n in range(-M, M + 1):
            q = m * m - m * n + n * n
            if 0 < q <= QMAX:
                r[q] = r.get(q, 0) + 1
    return tuple(sorted(r.items()))


@lru_cache(None)
def S(p, a, z, d):
    """Sum over x in P of (|x + d w|^2 + z^2)^(-p); P triangular, side a; z>0; d in {0,1}."""
    a = mp.mpf(a); z = mp.mpf(z)
    A = a * a * mp.sqrt(3) / 2
    total = mp.pi / ((p - 1) * z ** (2 * p - 2))  # g = 0
    c = 2 * mp.pi / a * mp.sqrt(mp.mpf(4) / 3)
    pref = 2 * mp.pi / mp.factorial(p - 1)
    for q, r in _reps():
        g = c * mp.sqrt(q)
        gz = g * z
        if gz > mp.mp.dps * 2.4 + 60:
            break
        ph = 1 if (d == 0 or q % 3 == 0) else mp.mpf(-1) / 2
        total += r * ph * pref * (g / (2 * z)) ** (p - 1) * mp.besselk(p - 1, gz)
    else:
        raise RuntimeError('QMAX too small')
    return total / A


def F(p, a, z):
    """Same-coordination minus offset-coordination power sum."""
    return S(p, a, z, 0) - S(p, a, z, 1)


def T(a, z):
    return 2 * F(3, a, z)


def G(a, z):
    """Offset minus same pair energy for V = s^-6 - 2 s^-3 (s = r^2)."""
    return 2 * F(3, a, z) - F(6, a, z)


def W(a, z, same):
    d = 0 if same else 1
    return S(6, a, z, d) - 2 * S(3, a, z, d)


def inplane(p, a):
    """sum over x != 0 in P of |x|^(-2p)."""
    s = mp.mpf(p)
    return 6 * mp.zeta(s) * mp.dirichlet(s, [0, 1, -1]) / mp.mpf(a) ** (2 * p)


def labels(eps):
    return eps


def diff_vs_alt(a, hs, eps, kmax):
    """Per-atom energy (sequence) - (alternating signs, same heights), periodic, by direct labels.

    hs, eps: one period of step heights and signs (+1/-1). The alternating reference uses
    sign (-1)^i on the doubled period when len is odd.
    """
    n = len(hs)
    per = n if n % 2 == 0 else 2 * n
    hs2 = [hs[i % n] for i in range(per)]
    ep2 = [eps[i % n] for i in range(per)]
    alt = [1 if i % 2 == 0 else -1 for i in range(per)]
    tot = mp.mpf(0)
    for i in range(per):
        z = mp.mpf(0); s1 = 0; s2 = 0
        for k in range(1, kmax + 1):
            j = (i + k - 1) % per
            z += mp.mpf(hs2[j]); s1 += ep2[j]; s2 += alt[j]
            same1 = s1 % 3 == 0
            same2 = s2 % 3 == 0
            if same1 != same2:
                g = G(a, z)
                tot += g if same2 else -g
    return tot / per
