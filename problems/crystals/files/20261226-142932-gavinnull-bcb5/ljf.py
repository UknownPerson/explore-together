"""Independent ball-arithmetic evaluation of layer coordination sums (python-flint / Arb).

Triangular layer P with side a, w = (v1+v2)/3. For p >= 2,
  F_p(z) = sum_{x in P} [(|x|^2+z^2)^-p - (|x+w|^2+z^2)^-p]
computed by 2D Poisson summation in reciprocal space:
  F_p(z) = 3*pi/(A*(p-1)!) * sum_{g != 0, m1+m2 != 0 mod 3} (|g|/(2z))^(p-1) K_{p-1}(|g| z),
  A = sqrt(3)/2 a^2, |g|^2 = c^2 Q, c = 4 pi/(sqrt(3) a), Q = m1^2 - m1 m2 + m2^2.
Excluded shells Q > QMAX are bounded rigorously (disjoint disks of radius 1/2 in the
Q-norm lattice; x^nu K_nu(x) decreasing; e^x K_nu(x) decreasing).
Also S_p(z, off): one-sided layer sums with offset 0 or w, including the g = 0 term.
"""
from math import isqrt
from flint import arb, fmpq, ctx

ctx.prec = 256


def ball(lo, hi=None):
    lo = arb(fmpq(*lo)) if isinstance(lo, tuple) else arb(lo)
    if hi is None:
        return lo
    hi = arb(fmpq(*hi)) if isinstance(hi, tuple) else arb(hi)
    return lo.union(hi)


def shells(qmax):
    """{Q: (count with m1+m2 != 0 mod 3, count with m1+m2 == 0 mod 3)} for 0 < Q <= qmax."""
    M = isqrt(4 * qmax // 3) + 2
    out = {}
    for m1 in range(-M, M + 1):
        for m2 in range(-M, M + 1):
            Q = m1 * m1 - m1 * m2 + m2 * m2
            if 0 < Q <= qmax:
                d = out.setdefault(Q, [0, 0])
                d[0 if (m1 + m2) % 3 else 1] += 1
    return out


QMAX = 400
SH = shells(QMAX)


def set_qmax(q):
    global QMAX, SH
    QMAX = q
    SH = shells(q)


def fact(n):
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def _tail(nu, z, a):
    """Upper bound (arb, exact-ish) for sum over all Q > QMAX of (|g|/(2z))^nu K_nu(|g| z)."""
    c = 4 * arb.pi() / (arb(3).sqrt() * a)
    R = arb(QMAX).sqrt()
    phi = (c * R / (2 * z)) ** nu * (c * R * z).bessel_k(nu)
    ratio = ((R + 1) / R) ** (nu + 1) * (-(c * z)).exp()
    assert ratio.upper() < 1
    return (phi * (16 * R + 8) / (1 - ratio)).upper()


def lattice_parts(p, z, a):
    """(off-class Bessel sum, on-class Bessel sum, tail upper bound) for Q <= QMAX."""
    nu = p - 1
    c = 4 * arb.pi() / (arb(3).sqrt() * a)
    s_off = arb(0)
    s_on = arb(0)
    for Q, (n_off, n_on) in SH.items():
        g = c * arb(Q).sqrt()
        term = (g / (2 * z)) ** nu * (g * z).bessel_k(nu)
        s_off += n_off * term
        s_on += n_on * term
    return s_off, s_on, _tail(nu, z, a)


def F(p, z, a):
    A = arb(3).sqrt() / 2 * a * a
    s_off, _, t = lattice_parts(p, z, a)
    s_off += arb(0).union(t)
    return 3 * arb.pi() / (A * fact(p - 1)) * s_off


def S(p, z, a, offset):
    """sum_x (|x+c|^2+z^2)^-p for c = 0 (offset=0) or c = w (offset=1); g=0 term included."""
    A = arb(3).sqrt() / 2 * a * a
    s_off, s_on, t = lattice_parts(p, z, a)
    bess = (s_off + s_on) if offset == 0 else (s_on - s_off / 2)
    bess += arb(-t).union(t)
    return (arb.pi() * z ** (2 - 2 * p) / (p - 1) + 2 * arb.pi() / fact(p - 1) * bess) / A

def T(z, a):
    return 2 * F(3, z, a)


def G(z, a):
    return 2 * F(3, z, a) - F(6, z, a)


def Gz(z, a):
    return 12 * z * (F(7, z, a) - F(4, z, a))


def Ga(z, a):
    return 12 / a * (F(6, z, a) - F(3, z, a) + z * z * (F(4, z, a) - F(7, z, a)))


def ck(k, s):
    """coefficient of a k-step window with sign sum s (original minus alternating)."""
    return (1 if k % 2 == 0 else 0) - (1 if s % 3 == 0 else 0)
