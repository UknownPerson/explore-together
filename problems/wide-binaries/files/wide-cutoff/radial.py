"""Rigorous bounds for the mass removed at fixed separation, without velocities.
See wide-cutoff.md. dainuofei CC BY 4.0. Python 3.9+, python-flint 0.9.0.
"""

import argparse
import csv
import sys
from fractions import Fraction

from flint import arb as A
from flint import ctx

P = ("0.5", "1", "1.5", "2")
X = ("0.001", "0.01", "0.1", "0.3", "0.5", "0.9")
ALPHA = ("0", "1", "1.32")


def check(result, where):
    if not result:
        raise ArithmeticError(where)


def right(f):
    """P(e cos E >= e0*f), at uniform E, for each power law on [0,e0]."""
    if f == 1:
        return [A(0)] * 3
    if f == 0:
        return [A("0.5")] * 3
    check(f > 0 and f < 1, "range")
    z = 1 - f * f
    root = z.sqrt()
    common = f.acos()
    # Integral of (t^2+f^2)^((alpha-1)/2), from t=0 to sqrt(1-f^2).
    q = [(1 / f).acosh(), root, root * z.hypgeom_2f1(A("-0.16"), 1, A("1.5"))]
    return [(common - f * j) / A.pi() for j in q]


def radial(r, e0):
    if r == 1:
        return right(A(0))
    if r < 1:
        return right((1 - r) / e0)
    return [1 - b for b in right((r - 1) / e0)]


def make_grid(n):
    e0 = A("0.999")
    # Uniform steps in log r. Insert r=1 and r=x so no step straddles a peak.
    first, last = 1 - e0, 1 + e0
    check(Fraction(X[0]) == 1 - Fraction("0.999"), "first cut")
    knots = list(X[1:])
    w = (last / first).log() / n
    grid = [(first, X[0])] + [(first * (w * j).exp(), "") for j in range(1, n)] + [(last, "end")]
    grid.extend([(A(x), x) for x in knots + ["1"]])
    grid.sort(key=lambda u: float(u[0]))
    masses = []
    prev = [A(0)] * 3
    for i, (r, k) in enumerate(grid[1:]):
        check(r > grid[i][0], "order")
        here = radial(r, e0) if k != "end" else [A(1)] * 3
        prob = [a - b for a, b in zip(here, prev)]
        check(all(v > 0 for v in prob), "cell mass")
        masses.append(prob)
        prev = here
    return [t[0] for t in grid], masses, {key: i for i, (_, key) in enumerate(grid) if key}


def half_beta(p, z):
    return z.beta_lower((1 + p) / 2, A("0.5"), regularized=True)


def total(masses, values):
    res = [A(0)] * 3
    for i, group in enumerate(masses):
        val = values[i].union(values[i + 1])
        for j, prob in enumerate(group):
            res[j] += val * prob
    return res


def bands(n):
    e0 = A("0.999")
    r, probs, idx = make_grid(n)
    for ps in P:
        p = A(ps)
        rp = [u**p for u in r]
        norm = total(probs, rp)
        if p == 1:
            check(all(v.contains(1) for v in norm), "norm=-gamma=1")
        if p == 2:
            for label, v in zip(ALPHA, norm):
                a = A(label)
                check(v.overlaps(1 + e0**2 * (a + 1) / (a + 3) / 2), "moment")
        for xs in X:
            x = A(xs)
            f = [
                y if i <= idx[xs] else y * half_beta(p, (x / u) ** 2)
                for i, (u, y) in enumerate(zip(r, rp))
            ]
            num = total(probs, f)
            circ = half_beta(p, x * x)
            yield "circle", ps, xs, circ, A(1)
            for alpha, lo, den in zip(ALPHA, num, norm):
                yield alpha, ps, xs, lo / den, den


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, default=32768)
    parser.add_argument("--prec", type=int, default=128)
    args = parser.parse_args()
    ctx.prec = args.prec
    w = csv.writer(sys.stdout, lineterminator="\n")
    w.writerow(("model", "gamma", "x", "eps_lo", "eps_hi", "radial_lo", "radial_hi"))
    for model, p, x, eps, den in bands(args.cells):
        check(eps > 0 and eps < 1, "epsilon")
        out = []
        for v in (eps, den):
            lo = int((v.lower() * 10**15).floor().unique_fmpz())
            hi = int((v.upper() * 10**15).ceil().unique_fmpz())
            check(v >= A(lo) / 10**15 and v <= A(hi) / 10**15, "outward rounding")
            out.extend(f"{i // 10**15}.{i % 10**15:015d}" for i in [lo, hi])
        w.writerow((model, "-" + p, x, *out))


if __name__ == "__main__":
    main()
