"""A continuous, mass-preserving separation reweighting for the two Gaia tables.
dainuofei, CC BY 4.0. Inputs from prepare.py, no network calls.
"""

import argparse
import csv
from pathlib import Path

import numpy as np

STAGES = " APQFH"
WIDTHS = (0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2)


def check(ok, why):
    if not ok:
        raise ValueError(why)


def stage(rows, code, omit=-1):
    j = STAGES.index(code)
    m = rows["shift"] == 0
    ok = (rows["sky"] != omit) & (rows["level"] >= j - 1)
    before = int(np.count_nonzero(ok & ~m))
    # Drop only the shift pairs failing the later cut. Each affects
    # the reference ratio, but has zero weight in the new numerator.
    take = ok & (m | (rows["level"] >= j))
    r = rows[take]
    m = r["shift"] == 0
    later = r["level"] >= j
    return np.log10(r["s"]), m & later, m & ~later, ~m, before


def integrate(x, f, u, s, h, order=4):
    """Integrate the reweighted ratio. Sum densities omit the common 1/(2h)."""
    nf, nu, ns = [int(mask.sum()) for mask in (f, u, s)]
    n = nf + nu
    check(nf > 0 and ns > 0 and h > 0 and x[-1] - x[0] < 680 * h, "empty sample or exponent range")
    base = np.exp((x - (x[0] + x[-1]) / 2) / h)

    def density(mask):
        a = np.cumsum(mask * base) / base
        b = np.cumsum((mask / base)[::-1])[::-1] * base
        # Self counted on both sides. Equal locations are allowed.
        return (a - mask) + b

    F, U, S = map(density, (f, u, s))
    check(np.all(F > 0) and np.all(U >= 0) and np.all(S > 0), "densities")
    r = U / F
    step = np.diff(x) / h
    check(np.all(step >= 0), "sort order")
    # Each interval contains no centers in its interior. Density is
    # linear in exp(t), exp(-t), with endpoints giving its integral.
    half = np.tanh(step / 2) * 0.5

    def masses(v):
        return (v[1:] + v[:-1]) * half

    for v, expected in [(F, nf), (U, nu), (S, ns)]:
        total = (v[0] + v[-1]) / 2 + masses(v).sum()
        check(abs(total - expected) < 1e-10 * max(1, expected), "mass")
    weights = masses(S)
    # U/F is constant outside the sample range, monotone on each interval.
    tails = (S[0] * r[0] + S[-1] * r[-1]) / 2
    lo = ns + tails + weights @ np.minimum(r[:-1], r[1:])
    hi = ns + tails + weights @ np.maximum(r[:-1], r[1:])
    # Integrate U/F with respect to S inside each cell. Normalize the
    # Gauss weights by the exact cell mass, including cells of zero width.
    z, w = np.polynomial.legendre.leggauss(order)
    num = np.zeros_like(step)
    den = np.zeros_like(step)
    for t, a in zip((z + 1) / 2, w, strict=True):
        l = np.sinh((1 - t) * step)
        q = np.sinh(t * step)
        # Common factor 1/sinh(step) cancels from both ratios.
        l[step == 0] = 1

        def blend(v, l=l, q=q):
            return v[:-1] * l + v[1:] * q

        p = a * blend(S)
        num += p * (blend(U) / blend(F))
        den += p
    score = ns + tails + weights @ (num / den)
    check(lo - 1e-9 <= score <= hi + 1e-9 and np.isfinite(score), "quadrature envelope")
    return {
        "main_before": n,
        "main_after": nf,
        "shift_after": ns,
        "after": ns / nf,
        "weighted": score / n,
        "low": lo / n,
        "high": hi / n,
        "extra_tail": tails / n,
    }


def evaluate(case, h, order=4):
    result = integrate(*case[:4], h, order)
    result["shift_before"] = case[4]
    result["before"] = case[4] / result["main_before"]
    result["change_pp"] = 100 * (result["weighted"] - result["before"])
    return result


def write(path, records):
    with path.open("w", encoding="utf-8", newline="") as fp:
        out = csv.DictWriter(fp, list(records[0]), lineterminator="\n")
        out.writeheader()
        for row in records:
            out.writerow(
                {a: format(b, ".13g") if isinstance(b, float) else b for a, b in row.items()}
            )


def nearest(data, x):
    i = np.searchsorted(data, x)
    left = data[np.maximum(i - 1, 0)]
    right = data[np.minimum(i, len(data) - 1)]
    return np.where(abs(x - left) <= abs(x - right), left, right)


def narrow(case):
    x, f, u, s, base = case
    anchors = x[s]
    y, z = nearest(x[f], anchors), nearest(x[u], anchors)
    d = abs(anchors - y) - abs(anchors - z)
    i = int(np.argmax(d))
    print("Positive distance gaps", int(np.sum(d > 0)), "of", len(d))
    print("s_S,s_F,s_U in au:", *[f"{10 ** a[i]:.12f}" for a in (anchors, y, z)])
    print("largest gap (dex)", d[i])
    check(
        d[i] > 0.00013 and np.exp(0.00013 / 5e-6 - 3) / int(f.sum()) > base - int(s.sum()),
        "narrow reversal",
    )


def test():
    x = np.array([-2.5, 0, 0.4, 0.4, 1.8, 2.0, 2.0])
    f = np.array([1, 0, 0, 0, 1, 0, 0], dtype=bool)
    u = np.array([0, 1, 0, 1, 0, 0, 0], dtype=bool)
    s = ~(f | u)
    for h in (0.01, 0.1, 1, 10):
        a = integrate(x, f, u, s, h)
        b = integrate(-x[::-1], f[::-1], u[::-1], s[::-1], h)
        check(abs(a["weighted"] / b["weighted"] - 1) < 1e-11, "reflection")
        # When shift and main after-cut profiles coincide the average ratio is 1.
        # Use the integral envelope here; sparse examples have wide cells.
        e = integrate(x, f, u, f, h, order=32)
        check(e["low"] <= 1 + 1e-12 and e["high"] >= 1 - 1e-12, "common profile")
        if h >= 0.1:
            check(abs(e["weighted"] - 1) < 1e-10, "exact profile")
        for same, estimate in [(f, s.sum() / f.sum()), (np.zeros_like(f), s.sum() / f.sum())]:
            a = integrate(x, f, same, s, h)
            check(abs(a["weighted"] - estimate) < 1e-12, "constant ratio")
    print("identity, tied positions and reflection checks passed")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("output", type=Path)
    args = p.parse_args()
    test()
    rows = np.load(args.output / "rows.npy", allow_pickle=False)
    q = stage(rows, "F")
    narrow(q)
    result = []
    for code in ("F", "Q", "P", "H"):
        case = q if code == "F" else stage(rows, code)
        for h in WIDTHS if code == "F" else (0.05,):
            r = evaluate(case, h)
            result.append(dict(transition=STAGES[STAGES.index(code) - 1] + code, h_dex=h, **r))
            print(
                code,
                h,
                *[round(100 * r[key], 9) for key in ("before", "low", "weighted", "high", "after")],
                flush=True,
            )
    write(args.output / "smooth.csv", result)
    leave = []
    for j in range(72):
        leave.append(dict(region=j, **evaluate(stage(rows, "F", j), 0.05)))
    write(args.output / "leave.csv", leave)
    print(
        "Leave-one-region envelope (pp)",
        min(100 * (r["low"] - r["before"]) for r in leave),
        max(100 * (r["high"] - r["before"]) for r in leave),
    )


if __name__ == "__main__":
    main()
