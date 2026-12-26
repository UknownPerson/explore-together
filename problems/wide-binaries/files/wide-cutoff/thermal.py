"""Thermal eccentricities on the full unit interval. See wide-cutoff.md.
dainuofei, CC BY 4.0. Python 3.9+ with python-flint 0.9.0.
"""

import argparse
from fractions import Fraction as F

from flint import arb, arb_poly, ctx


def require(test, what):
    if not test:
        raise ArithmeticError(what)


def A(x):
    """Outward rounding for rational inputs, including decimal strings."""
    return x if isinstance(x, arb) else arb(str(x))


def bounds(lo, hi):
    return A(lo).union(A(hi))


def poly(n):
    # K(t) = 2/sqrt(t) + polynomial(t) + error, uniformly on (0,2].
    b = arb(1)
    power = arb_poly([1])
    q = arb_poly([-1])
    for j in range(1, n + 1):
        power *= arb_poly([1, A("-0.5")])
        old, b = b, b * (2 * j - 1) / (2 * j)
        q += power * (b * (2 * old - b) / (1 << j))
    coefs = [c * 2 / (2 * m + 1) for m, c in enumerate(q.coeffs())]
    return arb_poly(coefs), arb(0, arb(2) ** (2 - n))


def beta(a, b):
    return a.gamma() * b.gamma() / (a + b).gamma()


class Kernel:
    def __init__(self, n):
        self.q, self.err = poly(n)
        self.half = A("0.5")
        self.cache = {}

    def K(self, t):
        t = A(t)
        require(t > 0 and t <= 2, "K domain")
        return 2 / t.sqrt() + self.q(t) + self.err

    def shifted(self, d):
        if d not in self.cache:
            self.cache[d] = self.q(arb_poly([A(d), 1])).coeffs()
        return self.cache[d]

    def N(self, m, x, d):
        """Integral g^(m/2) K(g+d), from x to 2-d. m=1-2*gamma."""
        require(isinstance(m, int) and m >= 0 and 0 <= x <= 2 - d and 0 <= d < 2, "N domain")
        if x == 2 - d:
            return arb(0)
        c = self.shifted(d)
        l, delta = A(x), A(d)
        h = 2 - delta
        # Start J_p = int g^p / sqrt(g+d) at p=-1/2 or 0.
        if m % 2:
            i = -1
            if d == 0:
                # Start instead at +1/2 to avoid integrating 1/g at zero.
                i, J = 1, h - l
            else:
                J = 2 * ((h / delta).sqrt().asinh() - (l / delta).sqrt().asinh())
        else:
            i, J = 0, 2 * ((h + delta).sqrt() - (l + delta).sqrt())
        while i < m:
            i += 2
            p = self.half * i
            J = (h**p * (h + delta).sqrt() - l**p * (l + delta).sqrt() - p * delta * J) / (
                p + self.half
            )
        # Integrate the polynomial and its uniform error bound.
        v = self.half * (m + 2)
        H, L = h**v, l**v
        value = 2 * J + self.err * (H - L) / v
        for r, a in enumerate(c):
            value += a * (H - L) / (v + r)
            H *= h
            L *= l
        return value

    def norm(self, m):
        """Independent moment calculation for N(0,0)."""
        k = self.half * (m - 3)
        return (
            2**k
            * beta(A("2.5") + k, A("1.5"))
            / beta(A("2.5"), A("1.5"))
            * beta(1 + k / 2, self.half)
            / 2
        )

    def tail(self, m, x, d):
        if x >= 2 - d:
            require(x < 2, "tail denominator")
            return arb(0)
        return self.N(m, x, d) / self.N(m, x, 0)

    def slope_sign(self, m, x, d):
        return self.tail(m, x, d) - self.K(x + d) / self.K(x)

    def maximum(self, m, d, bits):
        lo, hi = root(lambda x: self.slope_sign(m, x, d), 0, 2 - d, bits)
        # Both integrals decrease in x. No assumption about interval evaluation.
        maxval = bounds(self.N(m, hi, d) / self.N(m, lo, 0), self.N(m, lo, d) / self.N(m, hi, 0))
        return lo, hi, maxval


def root(f, lo, hi, bits):
    """Bracket the unique + to - crossing proven in the note.
    Signs at open endpoints are understood as one-sided signs.
    """
    lo, hi = F(lo), F(hi)
    for _ in range(bits):
        x = (lo + hi) / 2
        y = f(x)
        if y > 0:
            lo = x
        elif y < 0:
            hi = x
        else:
            raise ArithmeticError("cannot certify sign: increase --terms or reduce --bits")
    require(f(lo) > 0 and f(hi) < 0, "root endpoints")
    return lo, hi


def render(a):
    return a.str(16)


def check_median(kernel, m, bits):
    """Enclose the median with x=0 and the largest median over all x."""
    # Trial brackets for the maxima. Each endpoint gets its own optimization
    # of the survival function; both endpoint inequalities must be proved.
    left = F({2: "0.5710744", 3: "0.5513257", 4: "0.5308099", 5: "0.5105581"}[m])
    right = left + F(1, 10**7)
    half = A("0.5")
    start = bounds(*root(lambda z: kernel.tail(m, 0, z * z) - half, F(1, 3), F(3, 4), bits))
    require(kernel.maximum(m, left * left, bits)[2] > half, "lower median")
    require(kernel.maximum(m, right * right, bits)[2] < half, "upper median")
    print("median at 0", render(start), "max median between", left, "and", right)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--terms", type=int, default=120)
    parser.add_argument("--bits", type=int, default=60)
    args = parser.parse_args()
    ctx.prec = 2 * args.terms + 64
    k = Kernel(args.terms)
    print("bits", ctx.prec, "terms", args.terms, "bisections", args.bits)
    require(k.K(2).contains(0), "endpoint")
    # Section 7: the a<=1 component gives no u>1 at s=1 or s=2.
    examples = [
        k.N(3, F(s, 1000), 1) / (999 * k.N(3, s, 0) + k.N(3, F(s, 1000), 0)) for s in (1, 2)
    ]
    ratio = examples[1] / examples[0]
    require(484 < ratio < 485, "two plateaus")
    print("two plateaus", *map(render, examples), "ratio", render(ratio))
    for m in (2, 3, 4, 5):
        norm = k.N(m, 0, 0)
        require(norm.overlaps(k.norm(m)), "normalization")
        print("gamma", F(1 - m, 2), "N0", render(norm))
        for z in (F(1), F(6, 5)):
            d = z * z
            p0 = k.tail(m, 0, d)
            lo, hi, pm = k.maximum(m, d, args.bits)
            require(pm > p0, "positive maximum")
            r = root(lambda x, m=m, d=d, p0=p0: k.tail(m, x, d) - p0, hi, 2 - d, args.bits)
            if m == 2:
                limit = A("0.00294" if z == 1 else "0.000146")
                require(pm / p0 - 1 < limit, "uniform relative bound")
            print(
                "u >",
                z,
                "baseline",
                render(p0),
                "peak at",
                render(bounds(lo, hi)),
                "peak",
                render(pm),
                "gain",
                render(pm / p0 - 1),
                "cross",
                render(bounds(*r)),
            )
        check_median(k, m, args.bits)
        for x in (F(1, 1000), F(1, 100), F(1, 10), F(3, 10), F(1, 2), F(1), F(3, 2)):
            e = 1 - k.N(m, x, 0) / norm
            print(
                "x",
                x,
                "eps",
                render(e),
                "tails",
                render(k.tail(m, x, 1)),
                render(k.tail(m, x, F(36, 25))),
            )


if __name__ == "__main__":
    main()
