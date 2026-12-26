"""Continuous, common widths and independent clock offsets. dainuofei, CC BY 4.0.
Input: Sugiyama et al., 10.17632/nd39zk6fhh.1. See methods.md. Python >=3.10.
Coordinates are projected once per station. No interpolation across missing times.
"""

import argparse
from bisect import bisect_left as left
from functools import lru_cache
from itertools import pairwise, product
from math import hypot
from pathlib import Path

import bow
import compare

# Unit = 1/8 millisecond. Width boundaries are multiples of 4 units.
MIN = 480000
DAY = 1440 * MIN
HR = 60 * MIN
Q = 15 * MIN
W0, W1 = 2 * HR, 12 * HR
DAYS = (19, 21)


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def peaks(aws):
    for phase in range(-30, 30, 5):
        choose = []
        for day in DAYS:
            bins = []
            for hour in range(24):
                a = day * 1440 + hour * 60 + phase
                bins.append((sum(aws[t][1] for t in range(a, a + 60, 5)), (a + 30) * MIN))
            z = sorted(bins, reverse=True)
            require(z[0][0] > z[1][0], "peak")
            choose.append(z[0][1])
        yield phase, tuple(choose)


def read(gps, snap):
    obs = sorted(set(gps))
    require(len(obs) == len({t for t, _, _ in obs}), "conflicting positions")
    times = [((t + 500) // 1000 * 8000 if snap else 8 * t) for t, _, _ in obs]
    require(all(a < b for a, b in pairwise(times)), "order")
    coords = [(x, y) for t, y, x in obs]
    scales = bow.scales(sum(y for x, y in coords) * 1e-9 / len(obs))[0]
    # Even the bounding samples before and after the possible windows are present.
    for day in DAYS:
        i = left(times, day * DAY - 3 * HR) - 1
        j = left(times, (day + 1) * DAY + 20 * MIN)
        require(0 < i < j < len(times), "coverage")
        require(
            all(
                abs(times[k] - (day * DAY - 3 * HR + (k - i - 1) * Q)) <= 8 for k in range(i, j + 1)
            ),
            "gap on track",
        )
    return times, coords, scales


def possible(t, centre):
    """Indices i,j,k give the disjoint windows [i,j),[j,k).
    Eliminate t0 from L <= t0 <= U, t[i-1] < t0-w <= t[i],
    t[k-1] < t0+w <= t[k]. L may be open.
    """
    A, U0 = centre + 90 * MIN, centre + 150 * MIN
    require(
        centre % DAY + 90 * MIN - W1 >= -3 * HR and centre % DAY + 150 * MIN + W1 <= DAY + 20 * MIN,
        "support",
    )
    for j in range(left(t, A), left(t, U0) + 1):
        L = max(A, t[j - 1])
        U = min(U0, t[j])
        opened = int(L == t[j - 1])
        if L > U or (opened and L == U):
            continue
        for i in range(left(t, L - W1), left(t, U - W0) + 1):
            # Combine equal bounds by assigning the strict ones priority.
            for k in range(left(t, L + W0), left(t, U + W1) + 1):
                low = max(W0, L - t[i] + opened, t[k - 1] - U + 1, (t[k - 1] - t[i]) // 2 + 1)
                high = min(W1, t[k] - L - opened, U - t[i - 1] - 1, (t[k] - t[i - 1]) // 2 - 1)
                if low <= high:
                    yield (i, j, k), (low, high)


def at(t, c, w):
    """Independently enumerate all t0 at a fixed width, via the moving cuts."""
    lo, hi = c + 90 * MIN, c + 150 * MIN
    choices = {lo, hi}
    for a in (-w, 0, w):
        for r in t[left(t, lo + a) : left(t, hi + a)]:
            choices.update((r - a, r - a + 1))
    return {tuple(left(t, z) for z in (x - w, x, x + w)) for x in choices}


def rows(t, c):
    return {key: (l, h) for key, (l, h) in possible(t, c)}


def enumerate_pairs(t, centres):
    combos = {}
    for phase, (c1, c2) in centres:
        a, b = rows(t, c1), rows(t, c2)
        for c, r in ((c1, a), (c2, b)):
            widths = {W0, W1}
            for l, h in r.values():
                widths.update([l - 1, l, h, h + 1])
            for w in sorted(x for x in widths if W0 <= x <= W1):
                require(at(t, c, w) == {k for k, (l, h) in r.items() if l <= w <= h}, "width break")
        for (x, (l, r)), (y, (p, q)) in product(a.items(), b.items()):
            lo, hi = max(l, p), min(r, q)
            if lo <= hi:
                require(x[2] <= y[0], "overlap")
                combos.setdefault((x, y), []).append((lo, hi, phase, c1, c2))
    return combos


def refit(coords, t, scales):
    @lru_cache(None)
    def one(i, j):
        times = t[i:j]
        n = len(times)
        total = sum(times)
        u = [n * x - total for x in times]
        den = sum(v * v for v in u)
        mul = n * DAY / den
        v = [
            sum(q * r[d] for q, r in zip(u, coords[i:j])) * mul * scale
            for d, scale in enumerate(scales)
        ]
        w = mul * sum(map(abs, u))
        speed = hypot(*v)
        require(speed > 0.005 * w, "directions")
        return speed, w

    return one


def witness(t, xy, m):
    lo, hi, phase, c1, c2 = m
    w = (lo + hi) // 2
    out = [phase, w / MIN]
    for (i, j, k), c, day in zip(xy, (c1, c2), DAYS):
        l = max(c + 90 * MIN, t[i - 1] + w + 1, t[j - 1] + 1, t[k - 1] - w + 1)
        h = min(c + 150 * MIN, t[i] + w, t[j], t[k] - w)
        require(l <= h, "feasibility")
        centre = (l + h) // 2
        require((i, j, k) == tuple(left(t, z) for z in (centre - w, centre, centre + w)), "witness")
        out.extend([(c - day * DAY) / MIN, (centre - c) / MIN, j - i, k - j])
    return out


def report(gps, centres, snap):
    tag = "nominal" if snap else "original"
    for s in (1, 2, 3):
        t, coords, scale = read(gps[2014, s], snap)
        combos = enumerate_pairs(t, centres)
        solve = refit(coords, t, scale)
        table = []
        for xy, bands in combos.items():
            four = [solve(p, q) for i, j, k in xy for p, q in ((i, j), (j, k))]
            (a, b, c, d), (u, v, r, z) = zip(*four)
            B = c - a
            G = (b - a) - (d - c)
            for eps in (0, 5):
                margin = min(B - eps * 0.001 * (u + r), G - eps * 0.001 * (u + v + r + z))
                table.append(
                    (
                        eps,
                        xy,
                        margin,
                        max(bands, key=lambda h: h[1]),
                        B,
                        G,
                        min(B / (u + r), G / (u + v + r + z)) * 1000,
                    )
                )
        if snap:
            for m in (2, 3, 4, 6, 8, 12):
                require(
                    sum(
                        any(l <= m * HR <= h for l, h, *_ in intervals)
                        for intervals in combos.values()
                    )
                    == 83,
                    "fixed counts",
                )
        for eps in (0, 5):
            sub = [
                (m[1], margin, xy, m, b, g, r) for e, xy, margin, m, b, g, r in table if e == eps
            ]
            bad = [row for row in sub if row[1] <= 0]
            last, margin, key, m, B, G, radius = max(bad, key=lambda x: x[0])
            edge = last + int(last % 4 == 3)
            require(edge % 4 == 0, "endpoint type")
            survivors = [row for row in sub if row[0] > last]
            require(min(row[1] for row in survivors) > 0, "margin")
            print(
                tag,
                s,
                eps,
                "pairs",
                len(sub),
                "bad",
                len(bad),
                "last",
                edge / MIN,
                "open",
                last != edge,
                "margin after",
                min(row[1] for row in survivors),
                "min abs",
                min(abs(row[1]) for row in sub),
                "rad for >=6h",
                min(row[6] for row in sub if row[0] >= 6 * HR),
            )
            yield (
                tag,
                s,
                eps,
                len(sub),
                len(bad),
                edge // 4,
                int(last == edge),
                margin,
                min(row[1] for row in survivors),
                min(abs(row[1]) for row in sub),
                min(row[6] for row in sub if row[0] >= 6 * HR),
                *witness(t, key, m),
                B,
                G,
                radius,
            )


def edges(gps, centres, snap):
    """One common shift on the two days. Test both sides of the last bad band."""
    t, coords, scales = read(gps[2014, 3], snap)
    solve = refit(coords, t, scales)
    for phase, shift, threshold, eps in ((15, 142.5, 157.5, 0), (0, 112.5, 322.5, 5)):
        centres_pair = [x + int(shift * MIN) for x in dict(centres)[phase]]
        w = int(threshold * MIN)
        require(all((c - w) in t and (c + w) in t for c in centres_pair), "boundary times")
        for change in (-1, 0, 1):
            y = w + change
            ix = [[left(t, c + j * y) for j in (-1, 0, 1)] for c in centres_pair]
            windows = [(l, h) for key in ix for l, h in pairwise(key)]
            (a, b, c, d), (u, v, r, z) = zip(*(solve(l, h) for l, h in windows))
            G = b - a + c - d
            gap = G - eps * 0.001 * (u + v + r + z)
            require(c - a > eps * 0.001 * (u + r) and (gap < 0) == (change < 0), "sharp example")
            print("GPS3", eps, threshold, change, [h - l for l, h in windows], "G", G, "lower", gap)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--inputs", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    gps, aws = compare.load(args.inputs / "all.zip")
    centres = list(peaks(aws[2014]))
    header = (
        "times",
        "station",
        "error_mm",
        "distinct",
        "failures",
        "last_bad_half_ms",
        "bad_inclusive",
        "margin_at_bad",
        "min_margin_after",
        "min_abs_margin",
        "min_radius_6_to_12_mm",
        "phase_min",
        "width_min",
        "peak19",
        "shift19",
        "pre19",
        "post19",
        "peak21",
        "shift21",
        "pre21",
        "post21",
        "B",
        "minus_D",
        "radius_mm",
    )
    result = [header]
    for snap in (True, False):
        result.extend(report(gps, centres, snap))
        edges(gps, centres, snap)
    bow.write_table(args.out, "continuous", result)


if __name__ == "__main__":
    main()
