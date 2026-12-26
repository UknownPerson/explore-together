"""Optional alternate count and rigorous sign check. dainuofei, CC BY 4.0.
Use the same input reader. Sweep critical widths, without eliminating the centre.
All times below are in 1/8 ms. Positions are projected by real-ball arithmetic.
"""

import argparse
import csv
from bisect import bisect_left
from functools import lru_cache
from itertools import combinations, pairwise, product
from pathlib import Path

import compare
import continuous as primary
from flint import arb, ctx

MIN = 60000 * 8
DAY = 1440 * MIN
L, H = 120 * MIN, 720 * MIN
SCALE = 10**13


def verify(test, where):
    if not test:
        raise ValueError(where)


def sweep(t, phases, common=False):
    last = {}
    for m1, m2 in phases:
        # Boundary locations in the centre variable are r + lambda*w.
        # Within a day, enumerate ties between lines with different slopes.
        points = {L, H}
        ranges = []
        for centre in (m1, m2):
            a, b = centre + 90 * MIN, centre + 150 * MIN
            support = [(a, 0), (b, 0)]
            for sign in (-1, 0, 1):
                support.extend(
                    (r, sign)
                    for r in t
                    if r + min(sign * L, sign * H) <= b and r + max(sign * L, sign * H) >= a
                )
            ranges.append((a, b, support))
        if common:
            lines = set()
            for a, b, support in ranges:
                lines.update((r - a, sign) for r, sign in support)
            ranges = [(0, 60 * MIN, sorted(lines))]
        for a, b, support in ranges:
            for (r, x), (s, y) in combinations(support, 2):
                if x == y:
                    continue
                w = (s - r) // (x - y)
                if L < w < H and a <= r + x * w <= b:
                    points.add(w)

        def choices(w, data, mids=(m1, m2)):
            a, b, support = data
            # At a tie, [start, end) membership is the same as at its left limit.
            cuts = {r + sign * w for r, sign in support if a <= r + sign * w <= b}

            def triple(c):
                return tuple(bisect_left(t, c + k * w) for k in (-1, 0, 1))

            if common:
                return {tuple(triple(c + 90 * MIN + m) for m in mids) for c in cuts}
            return {triple(c) for c in cuts}

        prev = None
        for stop in sorted(points):
            test = [(stop, stop)]
            if prev is not None:
                test.append(((stop + prev) // 2, stop - 1))
            for w, last_tick in test:
                pairs = (
                    choices(w, ranges[0]) if common else product(*(choices(w, x) for x in ranges))
                )
                for key in pairs:
                    last[key] = max(last.get(key, 0), last_tick)
            prev = stop
    return last


def interval(value):
    # Roundoff of the floating proposal is immaterial. Both signs must be certified.
    m = round(float(value) * SCALE)
    verify(value * SCALE > m - 1 and value * SCALE < m + 1, "grid")
    return m


def estimate(data, t):
    unit = arb.pi() / (180 * 10**9)
    phi = unit * sum(x for _, x, _ in data) / len(data)
    f = arb(10**9) / 298257223563
    e2 = f * (2 - f)
    g = 1 - e2 * phi.sin() ** 2
    length = 6378137 * unit / g.sqrt()
    scales = (length * (1 - e2) / g, length * phi.cos())

    @lru_cache(None)
    def fit(i, j):
        n = j - i
        dx, dy, den = 0, 0, 0
        for u, v in combinations(range(i, j), 2):
            dt = t[v] - t[u]
            dx += dt * (data[v][1] - data[u][1])
            dy += dt * (data[v][2] - data[u][2])
            den += dt**2
        speed = ((dx * scales[0]) ** 2 + (dy * scales[1]) ** 2).sqrt() * DAY / den
        nbar = sum(t[i:j])
        w = arb(DAY) * sum(abs(n * x - nbar) for x in t[i:j]) / den
        verify(speed > 5 * w / 1000, "minimum speed")
        return interval(speed), interval(w)

    return fit


def run(gps, aws, records, snap, station):
    mode = "nominal" if snap else "original"
    loc = sorted(set(gps[2014, station]))
    t = [8 * (u - u % 1000 if snap else u) for u, *_ in loc]
    verify(all(u % 1000 in (0, 1) for u, *_ in loc), "millisecond grid")
    phases = []
    # Decimal increments read from V1 by compare.py.
    for p in range(-30, 30, 5):
        q = []
        for d in (19, 21):
            a = d * 1440 + p
            z = sorted(
                (sum(aws[2014][i][1] for i in range(m, m + 60, 5)), m)
                for m in range(a, a + 1440, 60)
            )
            verify(z[-1][0] > z[-2][0], "peak tie")
            q.append(MIN * (z[-1][1] + 30))
        phases.append(q)
    ends = sweep(t, phases)
    primary_ends = {
        k: max(s[1] for s in v)
        for k, v in primary.enumerate_pairs(t, list(primary.peaks(aws[2014]))).items()
    }
    verify(ends == primary_ends, "different membership or endpoint")
    shared = sweep(t, phases, True)
    verify(all(ends[k] >= v for k, v in shared.items()), "common is a subset")
    fit = estimate(loc, t)
    obs = []
    dual = []
    for (x, y), end in ends.items():
        pts = [fit(i, j) for key in (x, y) for i, j in pairwise(key)]
        (a, b, c, d), (u, v, r, z) = zip(*pts)
        # Each computed speed or W differs by <1/SCALE. Use integer margins.
        obs.append((c - a, b + c - a - d, u + r, u + v + r + z, end))
        if (x, y) in shared:
            dual.append((*obs[-1][:-1], shared[x, y]))
    for eps in (0, 5):
        report_row = records[mode, station, eps]
        bounds = [(end, min(1000 * B - eps * U, 1000 * G - eps * V)) for B, G, U, V, end in obs]
        err = 4 * (1000 + eps)
        verify(min(abs(q) for _, q in bounds) > err, "unresolved sign")
        bad = [e for e, q in bounds if q < 0]
        last = max(bad)
        verify(
            len(obs) == int(report_row["distinct"]) and len(bad) == int(report_row["failures"]),
            "counts",
        )
        verify(
            last == 4 * int(report_row["last_bad_half_ms"]) - 1 + int(report_row["bad_inclusive"]),
            "last bad",
        )
        after = min(q for e, q in bounds if e > last)
        vmin = min(abs(q) for e, q in bounds)
        verify(vmin - err > 5 * 10**10, "distance to zero")
        if eps == 5:
            verify(after - err > 466 * 10**11, "uniform 5 mm margin")
        else:
            verify(after - err > 196 * 10**11, "uniform zero margin")
        if eps == 5 and station == 3:
            # 5.64314 mm works; at 5.64315 mm at least one direction fails.
            for e in (564314, 564315):
                sign = min(
                    min(B * 10**8 - e * U, G * 10**8 - e * V)
                    for B, G, U, V, end in obs
                    if end >= 360 * MIN
                )
                verify(abs(sign) > 4 * (10**8 + e) and (sign > 0) == (e == 564314), "radius")
        if eps == 5 and station != 3:
            verify(
                all(
                    min(B * 1000 - 6 * U, G * 1000 - 6 * V) > 4024
                    for B, G, U, V, end in obs
                    if end >= 360 * MIN
                ),
                "6 mm",
            )
        print(mode, station, eps, len(ends), len(bad), last, after - err, vmin - err)
        narrow = [
            end for B, G, U, V, end in dual if min(B * 1000 - eps * U, G * 1000 - eps * V) < 0
        ]
        if station == 3:
            verify(
                max(narrow) == last == (3225 if eps else 1575) * MIN // 10 - 1, "joint threshold"
            )
        print(" same shift", len(shared), len(narrow), max(narrow, default=0))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    opts = parser.parse_args()
    ctx.prec = 160
    with (opts.out / "continuous.csv").open(newline="") as stream:
        records = {
            (r["times"], int(r["station"]), int(r["error_mm"])): r for r in csv.DictReader(stream)
        }
    gps, aws = compare.load(opts.inputs / "all.zip")
    for snap, station in product((True, False), (1, 2, 3)):
        run(gps, aws, records, snap, station)
