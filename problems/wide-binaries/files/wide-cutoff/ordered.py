"""Any ordered pair of bins after discarding e>0.999. See proof.md section 6.
dainuofei CC BY 4.0.
"""

import argparse
from fractions import Fraction as F

from flint import arb, ctx
from thermal import A, Kernel, beta, require


def certify(kernel, m, d, splits, cap):
    p = A(m) / 2
    k = p - A("1.5")
    ss = beta(1 + k / 2, A("0.5")) / 2
    end = 2 - d
    y = A(d)
    b = 1 - A("0.999") ** 2
    C = b * ss * (1 if m <= 3 else 2**k)
    D = kernel.N(m, 0, 0)
    N = kernel.N(m, 0, d)
    floor = kernel.N(m, end, 0) - C
    require(floor > 0, "denominator")
    coeff = 2 * b / (arb.pi() * y.sqrt())

    def lost(g):
        # Bound on lost high-speed density divided by g^p, decreasing in g.
        r = A(g)
        return coeff * ((y + r) / 2).acos() / r / (1 + (1 - b / (r * (2 - r))).max(arb(0)).sqrt())

    def keep(g):
        # Fraction kept by the azimuth test, increasing in g.
        t = A(g) * y
        return 1 - 2 / arb.pi() * (b / t).sqrt().asin() if t > b else arb(0)

    # Last sliver: cancel K(g+d)>0 from both sides before bounding the slope.
    last = 15 * end / 16
    require(A(end) ** p * (A(end) - A(last)) * kernel.K(last) < keep(last) * floor, "upper edge")
    # The first sliver uses K(g)<=2/sqrt(g). On the rest, first
    # prove a nonpositive slope when possible; else refine to a mesh.
    w = F(1, 12) if d == 1 else F(1, 64)
    first = w / splits
    total = 2 * A(first) ** (p + A("0.5")) / (p + A("0.5")) / (kernel.N(m, first, 0) - C)
    stack = [(w, last), (first, w)]
    positive = flat = 0
    while stack:
        l, h = stack.pop()
        a = kernel.K(h + d)
        lower = (a * keep(l)).max(a - lost(l))
        rate = kernel.K(l) / (kernel.N(m, h, 0) - C) - lower / kernel.N(m, l, d)
        if rate <= 0:
            flat += 1
        elif h <= w and h - l <= first:
            total += rate.max(arb(0)) * (A(h) ** (p + 1) - A(l) ** (p + 1)) / (p + 1)
            positive += 1
        else:
            require(h - l > first / 1024, ("check mesh", l, h))
            mid = (h + l) / 2
            stack.extend([(l, mid), (mid, h)])
    growth = total.expm1()
    print("gamma", F(1 - m, 2), "d", d, "gain_bound", growth.str(12), "cells", positive, flat)
    require(growth < A(cap), ("relative increase", cap))
    # Absolute drop relative to the baseline beyond x=1/2.
    baseline = (N - coeff * (y / 2).acos() * A(end) ** p / p) / D
    require(baseline > 0, "positive truncated baseline")
    require(kernel.slope_sign(m, F(1, 2), d) < 0, "full law decreasing at 1/2")
    wide = kernel.tail(m, F(1, 2), d) * (floor + C) / floor / baseline
    require(wide < A("0.8" if d == 1 else "0.08"), "far bins")
    print("ratio at x>=1/2", wide.str(12))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--terms", type=int, default=120)
    parser.add_argument("--splits", type=int, default=1024)
    args = parser.parse_args()
    require(args.splits >= 2, "splits")
    ctx.prec = 2 * args.terms + 64
    kernel = Kernel(args.terms)
    limits = [
        ("0.00332", "0.000336"),
        ("0.00020", "0.0000075"),
        ("0.000007", "0.00000015"),
        ("0.00000015", "0.0000000027"),
    ]
    for m, pair in enumerate(limits, 2):
        for d, cap in zip((F(1), F(36, 25)), pair):
            certify(kernel, m, d, args.splits, cap)


if __name__ == "__main__":
    main()
