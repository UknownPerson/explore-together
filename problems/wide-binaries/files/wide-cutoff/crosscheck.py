"""Numerical checks with SciPy and Cartesian orbits, independent of the bounds.
Run after radial.py. dainuofei CC BY 4.0.
"""

import csv
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from flint import ctx
from scipy.integrate import quad
from scipy.special import beta, betainc, roots_legendre
from thermal import Kernel, require


def direct(m, d, x=None):
    """Integrate first in radius, then in theta with S=sin(theta).
    If x is provided, integrate the lost mass directly to avoid subtraction.
    """
    p = m / 2

    def fun(theta):
        s = np.sin(theta)
        q = max(0, 2 * s - d)
        ratio = 1 if x is None or q <= x else betainc(1 + p, 1.5, x / q)
        return q ** (p + 1.5) / s**2 * ratio

    lo = np.arcsin(d / 2)
    mid = [] if x is None else [np.arcsin(min(1, (x + d) / 2))]
    ans, _err = quad(fun, lo, np.pi / 2, points=mid, epsabs=1e-27, epsrel=3e-12, limit=200)
    return ans * 2 / np.pi * beta(1 + p, 1.5)


def peaks(kernel):
    gains = []
    for m in (2, 3, 4, 5):
        den = direct(m, 0)
        require(abs(den - float(kernel.N(m, 0, 0))) < 1e-12, "direct denominator")
        for d in (F(1), F(36, 25)):
            n = direct(m, float(d))
            lo, hi, top = kernel.maximum(m, d, 60)
            x = float((lo + hi) / 2)
            base = kernel.tail(m, 0, d)
            require(abs(n / den - float(base)) < 1e-13, "baseline")
            dl = direct(m, 0, x) / den
            nl = direct(m, float(d), x) / n
            gain = (dl - nl) / (1 - dl)
            rel = gain / float(top / base - 1) - 1
            print(
                "m",
                m,
                "d",
                d,
                "x",
                f"{x:.12g}",
                "gain",
                f"{gain:.12g}",
                "relative error",
                f"{rel:.2g}",
            )
            gains.append(abs(rel))
    require(max(gains) < 1e-8, "peak integration")
    print("max relative error", max(gains))


def radial_direct(gamma, alpha, x, n):
    """Quadrature in eccentricity and eccentric anomaly; split at 1-e cos E=x."""
    c = (1 - gamma) / 2
    if alpha == "circle":
        return betainc(c, 0.5, x * x), 1.0
    alpha = float(alpha)
    nodes, weights = roots_legendre(n)
    t, wt = nodes[:, None] * 0.5 + 0.5, weights[:, None] * 0.5
    a, w = t.T, wt.T
    top = 0.999
    critical = min(top, 1 - x)
    numerator = total = 0.0
    # Each segment starts or ends at the contact of the cut with pericenter.
    for e, de, split in (
        (critical * t * (2 - t), 2 * critical * (1 - t), False),
        (critical + (top - critical) * t**2, 2 * (top - critical) * t, True),
    ):
        if split and top == critical:
            continue
        mass = (1 + alpha) * e**alpha / top ** (1 + alpha) * wt * de
        angle = np.arccos(np.clip((1 - x) / e, 0, 1)) if split else np.zeros_like(e)
        for E, h, inside in (
            (a * angle, angle, True),
            (angle + (np.pi - angle) * a * a, 2 * (np.pi - angle) * a, False),
        ):
            if inside and not split:
                continue
            r = 1 - e * np.cos(E)
            prob = mass * w * h / np.pi * r ** (-gamma)
            total += np.sum(prob)
            numerator += np.sum(
                prob if inside else prob * betainc(c, 0.5, np.minimum(1, (x / r) ** 2))
            )
    return numerator / total, total


def radial():
    data = Path(__file__).with_name("bounds.csv")
    spreads = []
    vals = {}
    misses = []
    with data.open() as stream:
        for row in csv.DictReader(stream):
            m, g, x = row["model"], float(row["gamma"]), float(row["x"])
            a = radial_direct(g, m, x, 96)
            b = radial_direct(g, m, x, 192)
            for value, old, prefix in zip(b, a, ("eps", "radial")):
                l = F(row[prefix + "_lo"])
                r = F(row[prefix + "_hi"])
                for order, v in ((96, old), (192, value)):
                    f = F(float(v))
                    err = max(l - f, f - r)
                    require(err <= F("3e-15"), (m, g, x, prefix, order, v, l, r))
                    if err > 0:
                        misses.append((m, g, x, prefix, order, float(err)))
                spreads.append(abs(old / value - 1))
            vals[m, g, x] = b[0]
    require(len(vals) == 96, "bounds.csv rows")
    print("outside raw intervals (before float allowance)", misses)
    print("radial comparisons", len(vals), "max relative change", max(spreads))
    require(max(spreads) < 1e-5, "radial sensitivity")
    require(abs(vals["circle", -2, 0.5] - (1 / 3 - np.sqrt(3) / (2 * np.pi))) < 1e-14, "circle")
    return vals


def cartesian(e, E, nx, ny):
    co, si = np.cos(E), np.sin(E)
    h = np.sqrt(1 - e * e)
    r = 1 - e * co
    pos = nx * (co - e) + ny * h * si
    vel = (-nx * si + ny * h * co) / r
    g = np.sqrt(np.maximum(0, r * r - pos * pos))
    u2 = g * ((si * si + (h * co) ** 2) / r**2 - vel * vel)
    return r, g, u2


def monte(kernel, vals):
    seed = 273126
    rng = np.random.default_rng(seed)
    n = 2**20
    phases = np.linspace(0, 2 * np.pi, 1024)
    _, g, u2 = cartesian(0, phases, 0, 0)
    require(np.max(abs(g - 1)) < 1e-14 and np.max(abs(np.sqrt(u2) - 1)) < 1e-14, "face-on")
    require(np.max(abs(np.sqrt(u2 / 4) - 0.5)) < 1e-14, "mass x4")
    e = np.sqrt(rng.random(n))
    E = 2 * np.pi * rng.random(n)
    nz = rng.uniform(-1, 1, n)
    phi = 2 * np.pi * rng.random(n)
    rho = np.sqrt(1 - nz * nz)
    r, g, u2 = cartesian(e, E, rho * np.cos(phi), rho * np.sin(phi))
    require(np.max(g + u2) <= 2 + 1e-12 and np.min(u2) > -1e-12, "support")
    print("seed", seed, "N", n, "raw sum R", r.sum(), "kept e<=.999", np.count_nonzero(e <= 0.999))
    print("mean R: uniform E and time", r.mean(), np.average(r, weights=r))
    require(abs(np.average(r, weights=r) - 1.25) < 0.004 and r.mean() < 1.01, "phase")
    print("event  denominator  simulation  target  estimated_se")

    def compare(label, w, event, target):
        norm = w.sum()
        prob = w[event].sum() / norm
        se = np.sqrt(np.sum((w * (event - prob)) ** 2)) / norm
        print(label, *(f"{i:.10g}" for i in (norm, prob, target, se)))
        require(abs(prob - target) < 6 * se, label)

    for x in (F(0), F(1, 10), F(1, 2)):
        weights = r * (g >= float(x))
        for d in (F(1), F(36, 25)):
            compare(f"full {x=} {d=}", weights, u2 > float(d), float(kernel.tail(3, x, d)))
    for k in (-0.5, 0, 0.5, 1):
        compare(f"trimmed {k=}", r * g**k * (e <= 0.999), g < 0.1, vals["1", -1 - k, 0.1])
    # Deliberately wrong phase measure.
    print("unweighted E, u>1", np.mean(u2 > 1))
    require(abs(np.mean(u2 > 1) - float(kernel.tail(3, 0, 1))) > 0.03, "negative control")


if __name__ == "__main__":
    ctx.prec = 304
    kernel = Kernel(120)
    peaks(kernel)
    monte(kernel, radial())
