"""Independent integration and review of the public 8-pair counterexample.
Uses the same prepared positions, no density arrays or integration code from kernel.py.
dainuofei, CC BY 4.0. Run python crosscheck.py WORK_DIRECTORY.
"""

import csv
import itertools
import math
import sys
from fractions import Fraction as Q
from pathlib import Path

import numpy as np


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def categories(rows):
    # Check the complete sample with thresholds coded from the saved ordinal.
    stage = rows["level"]
    main = rows["shift"] == 0
    result = [
        np.log10(rows["s"][m])
        for m in (main & (stage >= 4), main & (stage == 3), ~main & (stage >= 4))
    ]
    require([len(z) for z in result] == [285715, 154919, 6535], "categories")
    return result


def split_sums(events, x):
    # Locate each quadrature point between consecutive events. Use cumulative
    # exponential weights on either side, with no hyperbolic interpolation.
    cuts = np.searchsorted(events, x)
    left = np.r_[0, np.cumsum(np.exp(events))]
    right = np.r_[np.cumsum(np.exp(-events[::-1]))[::-1], 0]
    return left[cuts] * np.exp(-x) + right[cuts] * np.exp(x)


def independent(samples, h):
    # Use a mesh spaced at 1/32 of h plus breakpoints at all observed separations.
    # Use composite Gauss quadrature with extra breakpoints at every pair.
    loc = [(v - 3) / h for v in samples]
    left = min(z[0] for z in loc)
    right = max(z[-1] for z in loc)
    reg = np.arange(left, right, 1 / 32)
    edges = np.unique(np.concatenate([*loc, reg]))
    widths = np.diff(edges)
    centers = edges[:-1] + widths / 2
    nodes, weights = np.polynomial.legendre.leggauss(4)

    def value(x):
        f, u, s = [split_sums(v, x) for v in loc]
        return s * (1 + u / f) / 2

    # Integrate S*(1+U/F), including the tails directly.
    tails = value(np.array([left, right])).sum()
    integral = tails
    for t, w in zip(nodes, weights, strict=True):
        integral += w / 2 * (value(centers + t * widths / 2) @ widths)
    # Direct sums at selected points, including both tails.
    x = np.linspace(left - 1, right + 1, 17)
    for a in loc:
        exact = np.array([np.sum(np.exp(-np.abs(a - b))) for b in x])
        require(np.allclose(split_sums(a, x), exact, rtol=2e-11, atol=0), "direct kernel")
    return integral / 440634


def recount(path, rows):
    with (path / "counterexample.csv").open(encoding="utf-8") as f:
        table = list(csv.DictReader(f))
    require(float(table[0]["lower_au"]) == 0 and math.isinf(float(table[-1]["upper_au"])), "range")
    require(all(a["upper_au"] == b["lower_au"] for a, b in itertools.pairwise(table)), "adjacent")
    bounds = np.array([float(row["lower_au"]) for row in table] + [np.inf])
    require(
        (np.diff(bounds) > 0).all()
        and {1, 2, 5, 10, 20, 30, 50, 100, 200}.issubset(set(bounds / 1000)),
        "old boundaries",
    )
    for label, g in [("Q", 3), ("F", 4)]:
        for name, tag in [("main", 0), ("shift", 1)]:
            x = rows["s"][(rows["level"] >= g) & (rows["shift"] == tag)]
            counts = np.histogram(x, bounds)[0]
            require(
                np.array_equal(counts, [int(z[label + "_" + name]) for z in table]), "occupancies"
            )
    ratio = sum(Q(int(z["Q_main"]) * int(z["F_shift"]), int(z["F_main"])) for z in table) / 440634
    require(ratio > Q(8305, 440634) and min(int(z["F_main"]) for z in table) == 8, "reversal")
    print("Recount:", len(table), "bins, ratio", float(ratio))


def main(path):
    rows = np.load(path / "rows.npy", allow_pickle=False)
    recount(path, rows)
    samples = categories(rows)
    with (path / "smooth.csv").open(encoding="utf-8") as f:
        checks = [x for x in csv.DictReader(f) if x["transition"] == "QF"]
    require(len(checks) == 8, "widths")
    errors = []
    for row in checks:
        h = float(row["h_dex"])
        got = independent(samples, h)
        require(float(row["low"]) <= got <= float(row["high"]), "cell endpoint test")
        errors.append(abs(got - float(row["weighted"])))
    require(max(errors) < 1e-10, "integration")
    print("Largest discrepancy from smooth.csv:", max(errors))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
