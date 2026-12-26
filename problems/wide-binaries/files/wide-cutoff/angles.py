"""Direct angular integral for e <= 0.999 at two test separations.
Given g,S, use uniform V in [-1,1] and uniform sky azimuth phi in [0,2pi].
Require |cos(theta)| <= q where theta is radial to velocity angle,
cos(theta)=C V + S sqrt(1-V^2) cos(phi), C=sqrt(1-S^2).
Integrate phi exactly. Split V at all circle tangencies. Independent of K series.
dainuofei, CC BY 4.0. This comparison uses floating point throughout.
"""

import itertools
from functools import lru_cache

import numpy as np
from scipy.optimize import brentq
from scipy.special import beta, betainc, roots_legendre

b = 0.001 * 1.999
pi = np.pi


@lru_cache(None)
def nodes(n):
    z, w = roots_legendre(n)
    return (1 + np.sin(z * pi / 2)) / 2, w * (pi / 4) * np.cos(z * pi / 2)


def azimuth(g, d, n):
    hi = np.arccos((g + d) / 2)
    lo = np.arccos(min(1, g / 0.001))
    t, wt = nodes(n)

    def projected(a):
        S = np.cos(a)
        wh = np.sqrt(np.maximum(0, 4 * np.sin((hi + a) / 2) * np.sin((hi - a) / 2) / (2 * S - g)))
        return (2 / pi) * np.sqrt(2 * S - g) / S**2, wh

    base, w = projected(t * hi)
    K = hi * np.sum(wt * base * w)
    if lo >= hi:
        return 0, K
    # A cap crosses an endpoint of the allowed V band at one of these
    # isolated roots. Include them to smooth the remaining angle integral.
    knots = [lo, hi]

    def cross(fun, l, r):
        if fun(l) * fun(r) < 0:
            knots.append(brentq(fun, l, r, xtol=3e-16))
            return knots[-1]

    C0 = np.sqrt(b / g)
    A = lambda y: np.sqrt(max(0, 2 * np.cos(y) - g - d))
    Z = lambda y: np.sqrt(d) * np.tan(y)
    cross(lambda y: A(y) - Z(y) - C0, lo, hi)
    cross(lambda y: A(y) - Z(y) + C0, lo, hi)
    cross(lambda y: np.sqrt(2 * np.cos(y) - g) * np.tan(y) - C0, lo, hi)
    top = cross(lambda y: d * (2 * np.cos(y) - g - d) - (np.sin(y) * np.cos(y) ** 2) ** 2, lo, hi)
    plus = lambda y: A(y) + Z(y) - C0
    if top is None:
        cross(plus, lo, hi)
    else:
        cross(plus, lo, top)
        cross(plus, top, hi)
    ks = np.array(sorted(set(knots)))
    angle = (ks[:-1, None] + np.diff(ks)[:, None] * t).ravel()
    wt = (np.diff(ks)[:, None] * wt).ravel()
    base, w = projected(angle)
    S = np.cos(angle)
    C = np.sin(angle)
    R = g / S
    q = np.sqrt(np.maximum(0, (R - 0.001) * (1.999 - R) / (R * (2 - R))))
    s = S * np.sqrt(b / (R * (2 - R)))
    a = q * C
    limits = np.clip(np.vstack([np.zeros_like(w), w, a - s, a + s, -a - s, -a + s]), 0, w).T
    limits.sort(axis=1)
    x, wx = nodes(n // 2)
    prob = np.zeros_like(w)
    for l, h in zip(limits.T, limits.T[1:]):
        if np.max(h - l) == 0:
            continue
        V = l[:, None] + (h - l)[:, None] * x
        offset = C[:, None] * V
        scale = S[:, None] * np.sqrt(1 - V**2)
        low = (-q[:, None] - offset) / scale
        high = (q[:, None] - offset) / scale
        kept = (np.arccos(np.clip(low, -1, 1)) - np.arccos(np.clip(high, -1, 1))) / pi
        prob += (h - l) * (kept * wx).sum(axis=1)
    return np.sum(base * wt * prob), K


# gamma = -1/2. The unnormalized radial density after the tilt is
# proportional to sqrt(r (r-.001)(1.999-r)).
def radial(x, n):
    t, w = nodes(n)
    removed = total = 0
    knots = [0.001, 0.002, 0.005, 0.01, 0.025, 0.05, 0.1, 0.2, 0.5, 1, 1.999, x]
    knots = np.unique(knots)
    for l, h in itertools.pairwise(knots):
        r = l + (h - l) * t
        weight = (2 / pi) * np.sqrt((r - 0.001) * (1.999 - r) * r) * w * (h - l)
        total += weight.sum()
        if h <= x:
            removed += weight.sum()
        else:
            removed += (weight * betainc(0.75, 0.5, (x / r) ** 2)).sum()
    return removed / total, total * beta(0.75, 0.5) / 2


def estimate(d, x, n):
    H = 2 - d
    edge = d / 1999
    a = (H - np.sqrt(H**2 - 4 * b)) / 2

    def touch(g):
        return g * d * (4 / (g + d) ** 2 - 1) - b

    knots = [edge, 0.001, a, H - a, brentq(touch, edge, H / 3), brentq(touch, H / 3, H), H, x]
    knots += list(np.geomspace(0.001, H / 2, 7))
    knots += list(H - np.geomspace(0.001, H / 2, 5))
    knots = np.unique(sorted(knots))
    t, w = nodes(n)
    total = removed = 0
    for l, h in itertools.pairwise(knots):
        g = l + (h - l) * t
        kept, full = np.array([azimuth(u, d, n) for u in g]).T
        if not (np.all(kept >= 0) and np.all(kept <= full + 1e-11)):
            raise ValueError("angular probability")
        mass = (h - l) * np.sum(w * g * kept)
        total += mass
        if h <= x:
            removed += mass
    dd, den = radial(x, n)
    return total / den, (dd - removed / total) / (1 - dd)


if __name__ == "__main__":
    for d, x, lower, upper in ((1, 0.05, 0.00294, 0.00332), (1.44, 0.0075, 0.000146, 0.000336)):
        rows = []
        for n in (36, 72, 120):
            baseline, gain = estimate(d, x, n)
            print(f"d={d} x={x} n={n} baseline={baseline:.12g} gain={gain:.12g}", flush=True)
            if not lower < gain < upper:
                raise ValueError("model comparison")
            rows.append((baseline, gain))
        if np.ptp(rows, axis=0).max() > 1e-8:
            raise ValueError("increase order")
