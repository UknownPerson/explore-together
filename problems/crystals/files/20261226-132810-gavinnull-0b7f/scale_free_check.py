"""Exact rational re-check of proof.md sec. 6 (best rescale after a d-small edge deformation).

Written independently from the description in proof.md; all arithmetic in Fractions.
Inputs taken from my own runs: C6 = C12 = -2 E_ref < 17.224 (arb_refs.py) and the
non-edge path ratios < 0.1557/0.11 (finite, qcheck.py) and < 0.1929/0.11 (tail).
"""
from fractions import Fraction as F


def secant(n, r):
    lo, hi = (1 - r) ** -n, (1 + r) ** -n
    b = (hi - lo) / (2 * r)
    a = (hi + lo) / 2
    return a, b  # s(t) = a + b t


def ev(ab, t):
    return ab[0] + ab[1] * t


def maxphi(a, b, c, k, T):
    """max over m in [-T,T] of (a+b m)(c+2m)^k (c > 2T)."""
    assert c > 2 * T
    cand = [-T, T]
    m0 = -(b * c + 2 * k * a) / (2 * b * (k + 1))
    if -T < m0 < T:
        cand.append(m0)
    return max((a + b * m) * (c + 2 * m) ** k for m in cand)


def check(d, h, e, ratio=F(176, 100), p6=F(18, 100), p12=F(25, 1000), verbose=True):
    D = ratio * d
    Cmax = F(17224, 1000)
    edge = F(972, 1000)
    for n, pn in ((6, p6), (12, p12)):
        assert 1 - 12 * edge ** -n / Cmax <= pn, (n, pn)
    T = d + p12 * (D - d)
    U = {}
    for n, pn in ((6, p6), (12, p12)):
        sd, sD = secant(n, d), secant(n, D)
        extra = max(F(0), ev(sD, -D) - ev(sd, -D), ev(sD, D) - ev(sd, D))
        U[n] = (sd[0] + pn * extra, sd[1])
    c12 = 1 + d * d + p12 * (D * D - d * d)
    c6 = 1 + d * d + p6 * (D * D - d * d)
    # lambda^6 >= L12/U6  and  lambda^6 <= U12/L6
    low = maxphi(U[6][0], U[6][1], c12, 6, T)          # max U6/L12
    up = maxphi(U[12][0], U[12][1], c6, 3, T)          # max U12/L6
    ok1 = F(94, 100) ** 6 * low < 1
    if h is None:  # h free: some h with up < h^6 and h(1+d) < 1+e exists iff up < ((1+e)/(1+d))^6
        h = (1 + e) / (1 + d)
        return ok1 and up < h ** 6 and F(94, 100) * (1 - d) > 1 - e
    ok2 = up < h ** 6
    ok3 = F(94, 100) * (1 - d) > 1 - e
    ok4 = h * (1 + d) < 1 + e
    if verbose:
        print("d=%s D=%s h=%s e=%s: 0.94^6*max(U6/L12)=%.6f<1 %s; max(U12/L6)=%.6f<h^6=%.6f %s; "
              "0.94(1-d)>1-e %s; h(1+d)<1+e %s"
              % (d, D, h, e, float(F(94, 100) ** 6 * low), ok1, float(up), float(h ** 6), ok2, ok3, ok4))
    return ok1 and ok2 and ok3 and ok4


# ratio actually needed: finite non-edge rho/0.11 <= 0.155689/0.11 = 1.4154, tail 0.19287/0.11 = 1.7533
assert F(155690, 110000) < F(176, 100) and F(19287, 11000) < F(176, 100)
print("all four types, d=0.05:", check(F(5, 100), F(1057, 1000), F(11, 100)))
print("HCP, d=0.055:          ", check(F(55, 1000), F(1061, 1000), F(12, 100)))
print("negative controls (must be False):")
print("  d=0.06 with e=0.11:   ", check(F(6, 100), F(1057, 1000), F(11, 100)))
print("  d=0.05, h=1.05:       ", check(F(5, 100), F(105, 100), F(11, 100)))
print("  d=0.055, e=0.11:      ", check(F(55, 1000), F(1061, 1000), F(11, 100)))
print("  d=0.051, h=1.0561:     ", check(F(51, 1000), F(10561, 10000), F(11, 100)))
# largest d on a 0.0001 grid that passes with the 11% / 12% conditions, h free (exact criterion above)
for e in (F(11, 100), F(12, 100)):
    best = None
    for k in range(400, 800):
        d = F(k, 10000)
        if check(d, None, e, verbose=False):
            best = d
    print("largest passing d on 0.0001 grid (h continuous) for e=%s: %s; next d fails: %s"
          % (e, best, not check(best + F(1, 10000), None, e, verbose=False)))
