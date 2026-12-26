"""Reference HCP for lj-hcp-waves. dainuofei, OpenAI Codex (GPT-6), CC BY 4.0.
See proof.md, Appendix A. The central shape interval uses the new local theorem.
The proposal for c=2h/a is the bracket in UknownPerson, lj-hcp-profile.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial

from flint import ctx
from waves import A, a, h, require

ctx.prec = 256
ctx.threads = 1
pi = A.pi()
K = 16
order = (3, 6)


def real_terms(q, maxp=7):
    # F_p(q) = 1/Gamma(p) int_pi^inf t^(p-1) exp(-qt) dt.
    val = [A(0)]
    e = (-pi * q).exp()
    for p in range(1, maxp + 1):
        val.append((val[-1] + e * pi ** (p - 1) / factorial(p - 1)) / q)
    return val


def reciprocal_terms(x):
    # values[p] = E_(p-1/2)(x) = int_1^inf u^(-p+1/2) exp(-xu) du.
    val = [None, (pi / x).sqrt() * x.sqrt().erfc()]
    e = (-x).exp()
    for k in range(1, 6):
        val.append(2 * (e - x * val[k]) / (2 * k - 1))
    return val


def group():
    real, recip = Counter(), Counter()
    for i, j, k in product(range(-K, K + 1), repeat=3):
        for b in (0, 1):
            u, v, w = 3 * i + b, 3 * j + b, 2 * k + b
            if (u, v, w) != (0, 0, 0):
                real[(u * u + u * v + v * v, w * w)] += 1
        if (i, j, k) != (0, 0, 0):
            twice = 2 + (-1 if k % 2 else 1) * (2 if (i + j) % 3 == 0 else -1)
            if twice:
                recip[(i * i - i * j + j * j, k * k)] += twice
    return real, recip


def evaluate(c, groups):
    require(A("1.63") < c < A("1.64"), "stationary search domain")
    det = c * A(3).sqrt() / 2
    S = {p: A(0) for p in order}
    L = {p: A(0) for p in order}
    for (hor, z), count in groups[0].items():
        z2 = c * c * z / 4
        q = A(hor) / 9 + z2
        J = real_terms(q)
        for p in order:
            S[p] += count * J[p]
            L[p] -= 2 * count * p * z2 * J[p + 1]
    T = {p: A(4) / (2 * p - 3) for p in order}
    dT = {p: -T[p] for p in order}
    for (hor, z), twice in groups[1].items():
        dz = pi * z / (c * c)
        x = 4 * pi * hor / 3 + dz
        J = reciprocal_terms(x)
        for p in order:
            T[p] += twice * J[p] / 2
            dT[p] += twice * (2 * dz * J[p - 1] - J[p]) / 2
    # Each omitted shell n has bound 10^6*n^2 exp(-3*n^2/4), ratio <1/2.
    n = K + 1
    err = A(2 * 10**6) * n * n * (-A(3) * n * n / 4).exp()
    require(
        err < A("1e-80") and (A(n + 1) / n) ** 2 * (-A(3) * (2 * n + 1) / 4).exp() < A(".5"),
        "Gaussian tail",
    )
    for p in order:
        norm = pi**p / factorial(p - 1)
        S[p] += norm * (T[p] / det - A(1) / p) + A(0, "1e-80")
        L[p] += norm * dT[p] / det + A(0, "1e-80")
    scale = (S[6] / S[3]).root(6)
    return 2 * L[3] / S[3] - L[6] / S[6], scale, scale * c / 2, -(S[3] ** 2) / (2 * S[6])


def local():
    groups = group()
    lo = A("1.63276330493770863796145041")
    hi = A("1.63276330493770863796145042")
    f0 = evaluate(lo, groups)[0]
    f1 = evaluate(hi, groups)[0]
    print("logarithmic derivatives at trial endpoints", f0.str(12), f1.str(12))
    require(f0 > 0 and f1 < 0, "root bracket")
    _, side, rise, energy = evaluate(lo.union(hi), groups)
    require(
        abs(side - A(".971273859360120079")) < A("1e-18")
        and abs(rise - A(".792930158304216437")) < A("1e-18"),
        "printed parameter box",
    )
    require(a.contains(side) and h.contains(rise), "stationary parameter box")
    require(-2 * energy > A("17.222") and -2 * energy < A("17.224"), "energy")
    print("side, rise, energy enclosing any root", side.str(20), rise.str(20), energy.str(20))
    for c in (A("1.45"), A("1.84")):
        t = lo.union(hi)
        require(abs((c - t) / (c + t)) < A(1) / 16, "central interval")
    print("central shape interval [1.45, 1.84] fits 1/16 after common rescaling")


# For c>=1/2 this entire index box contains all sites of length <=12.
# It is all right to include additional positive contributions outside 12.
@lru_cache(None)
def real_box():
    terms = Counter()
    for m, n, k in product(range(-15, 16), range(-15, 16), range(-48, 49)):
        e = k % 2
        p = 3 * (m * m + m * n + n * n + e * (m + n)) + e
        if p or k:
            terms[p, k * k] += 1
    return terms


@lru_cache(None)
def direct(c):
    require(c >= F(1, 2), "real box")
    q = c.numerator**2
    z = c.denominator**2
    den = (12 * z) ** 3
    grid = 10**18
    lo = hi = 0
    for (p, kk), mult in real_box().items():
        num = (4 * z * p + 3 * q * kk) ** 3
        hi += mult * den * grid // num + 1
        lo += mult * den**2 * grid // num**2
    b = F(24, 100)
    return F(hi, grid) + 1 / (b * (12 - b)) ** 3, F(lo, grid)


def exclude(left, right, depth=0):
    # S_3^2/S_6 has decreasing numerator AND denominator.
    if direct(left)[0] ** 2 < F("17.222") * direct(right)[1]:
        return 1, depth
    require(depth < 12, "shape subdivision")
    mid = (left + right) / 2
    n, k = exclude(left, mid, depth + 1)
    m, j = exclude(mid, right, depth + 1)
    return n + m, max(k, j)


def global_test():
    low, high = F(1, 2), F(5, 2)
    require((low**6 * direct(low)[0]) ** 2 < 2 * F("17.222"), "short axial ratio")
    require(direct(high)[0] ** 2 < 6 * F("17.222"), "long axial ratio")
    for l, r in ((low, F("1.45")), (F("1.84"), high)):
        n, k = exclude(l, r)
        print("shape range", l, r, "excluded intervals", n, "max depth", k)
    print("PASS stationary point and exterior shapes; use waves.py for the middle")


if __name__ == "__main__":
    local()
    global_test()
