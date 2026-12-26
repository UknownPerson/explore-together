"""Post-comparison calculations for UknownPerson's Bowdoin proposal.
No code or live inputs from the proposal are loaded. CC BY 4.0, dainuofei.
"""

import argparse
import csv
import json
from collections import Counter
from decimal import Decimal
from hashlib import sha256
from itertools import combinations, pairwise, product
from math import cos, hypot, radians
from pathlib import Path
from zipfile import ZipFile

import bow

DATES = ((2014, 19), (2014, 20), (2014, 21), (2017, 10))
PINS17 = (
    "2ee8ce0097b1469629fa5f94351be3089760ec59964422c3b24104b9b0fc101c",
    "6f94eafc7f7cb5ea8d7fbc08c71eae6be62022a1ade15021ea080c004071081c",
    "92642bdda5129be7c43eca77415d38c452c4919f9ac6d4f572db057d762eb322",
)
CLOCKS = ("label", "UTC", "GPST")
H = 3_600_000  # milliseconds
DAY = 24 * H
QUARTER = H // 4


def require(test, why):
    if not test:
        raise ValueError(why)


def load(path):
    """Geographic coordinates as exact nanodegrees, file clock as integer ms."""
    gps, aws = {}, {}
    with ZipFile(path) as z:
        for year in (2014, 2017):
            a = f"AWS/bowdoin_aws_{year}.dat"
            buf = z.read(bow.ROOT + a)
            require(sha256(buf).hexdigest() == bow.HASHES[a], a)
            w = {}
            for r in csv.reader(buf.decode("ascii").splitlines()):
                key = bow.stamp(r[0]) // 60
                require(key not in w and key % 5 == 0, "duplicate or irregular AWS")
                w[key] = (Decimal(r[7]), Decimal(r[8]))
            aws[year] = w
            for i in (1, 2, 3):
                n = f"GPS/{year}/B{year % 100}0{i}_15min.dat"
                buf = z.read(bow.ROOT + n)
                pin = PINS17[i - 1] if year == 2017 else bow.HASHES[n]
                require(sha256(buf).hexdigest() == pin, n)
                obs = []
                for line in buf.decode("ascii").splitlines():
                    d, h, lat, lon, *_ = line.split()
                    time, ms = h.split(".")
                    require(
                        len(ms) == 3 and len(lat.split(".")[1]) == len(lon.split(".")[1]) == 9,
                        "unexpected precision",
                    )
                    t = bow.stamp(d + " " + time) * 1000 + int(ms)
                    obs.append((t, int(lat.replace(".", "")), int(lon.replace(".", ""))))
                gps[year, i] = obs
    return gps, aws


def rainfall(aws):
    yield (
        "year",
        "day",
        "file_boundary_h",
        "n",
        "right_mm",
        "left_mm",
        "max_residual_mm",
        "counter_only_mm",
    )
    for y, d in DATES:
        for h in (0, 2):
            start = d * 1440 + h * 60
            ts = list(range(start + 5, start + 1441, 5))
            differences, rain = [], []
            w = aws[y]
            for t in ts:
                previous = 0 if t % 1440 == 5 else w[t - 5][0]
                differences.append(w[t][0] - previous)
                rain.append(w[t][1])
            right = sum(rain)
            left = right + w[start][1] - w[start + 1440][1]
            maximum = max(abs(a - b) for a, b in zip(differences, rain))
            require(
                len(ts) == 288 and min(rain) >= 0 and maximum < Decimal(".00001"),
                "AWS counter/increment",
            )
            yield (y, d, h, len(ts), right, left, maximum, sum(differences))


def window(observations, start, width, step=QUARTER):
    """[start, start+width) in ms. Sum over all unordered pairs."""
    pts = [p for p in observations if start <= p[0] < start + width]
    count = len(pts)
    if count != width // step:
        return count, None
    require(
        0 <= pts[0][0] - start < step
        and all(abs(t - pts[0][0] - i * step) <= 2 for i, (t, _, _) in enumerate(pts)),
        "time gap",
    )
    denom = north = east = 0
    for (t, p, q), (u, r, s) in combinations(pts, 2):
        denom += (u - t) ** 2
        north += (u - t) * (r - p)
        east += (u - t) * (s - q)
    factor = radians(1e-9) * 6371000 * DAY / denom
    return count, factor * hypot(north, cos(radians(pts[0][1] * 1e-9)) * east)


def counterexample(vals):
    """Caller must first check pairing, presence, time and units."""
    if len(vals) != 6 or any(type(x) is not int or x < 0 or x > 65535 for x in vals):
        raise ValueError("six unsigned 16-bit integers required")
    p, q, a, b, c, d = vals
    # Compare signed increments in unbounded integer arithmetic.
    return (q - p) > 0 and (c - a) > 0 and (d - c) < (b - a)


def contract_tests():
    cases = [
        ((477, 1888, 1768, 2283, 2281, 2181), True),
        ((477, 1888, 1000, 1100, 1200, 1300), False),  # equal increments
        ((1, 1, 0, 5, 2, 3), False),
        ((1, 2, 5, 8, 5, 5), False),
        ((1, 2, 0, 65535, 65535, 65535), True),  # widened sum 131070
        ((1, 2, 1, 2, 2, 6), False),
    ]
    for args, ok in cases:
        require(counterexample(args) is ok, "witness control")
    for bad in (-1, 65536, None, True, 0.5):
        try:
            counterexample((1, 2, 3, 4, 5, bad))
        except ValueError:
            continue
        raise ValueError("invalid value accepted")
    # Exact ties to even. The integer contract is not a real-valued equivalence.
    require(round(Decimal("4.5")) == 4 and round(Decimal("5.5")) == 6, "rounding")
    near = tuple(map(Decimal, ("1000.1", "1000.4", "1000.3", "1000.2")))
    a, b, c, d = near
    require(
        c > a and d - c < b - a and not counterexample((1, 2, *map(round, near))),
        "rounding control",
    )


def select_grid(path):
    with path.open(newline="") as f:
        for r in csv.DictReader(f):
            t, w = int(r["file_min"]), int(r["width_min"])
            if t in (480, 600, 720, 840) and w in (600, 720) and r["edges"] in ("[)", "(]"):
                yield (int(r["station"]), int(r["day"]), t, w, r["edges"]), r


def collect(gps, rain, lookup):
    canonical = []
    pairs = []
    checks = []
    for clock, hour, width, s in product(CLOCKS, (8, 12), (10, 12), (1, 2, 3)):
        tag = (clock, hour, width, s)
        date_results = []
        frame_errors = []
        frozen = {"sphere": [], "wgs": []}
        for year, day in DATES:
            dt = {"label": 0, "UTC": 7200, "GPST": 7200 + {2014: 16, 2017: 18}[year]}[clock]
            t = day * DAY + hour * H + dt * 1000
            before, after = [window(gps[year, s], start, width * H) for start in (t - width * H, t)]
            n_pre, a = before
            n_post, b = after
            result = None if a is None or b is None else (a, b, b - a)
            date_results.append(result)
            pairs.append((*tag, year, day, dt, n_pre, n_post, a, b, (b - a if result else None)))
            if year == 2014 and day in (19, 21):
                # Only deduce which already-saved grid row to read.
                key = (
                    s,
                    day,
                    hour * 60 + (120 if dt else 0),
                    width * 60,
                    "(]" if clock == "GPST" else "[)",
                )
                r = lookup[key]
                for prefix, (n, v) in zip(("pre_", "post_"), (before, after)):
                    require(
                        n == int(r[prefix + "n"])
                        and (v is not None) == bool(int(r[prefix + "full"])),
                        "membership",
                    )
                    if v is not None:
                        frame_errors.append(abs(v - float(r[prefix + "sphere"])))
                        for geo, series in frozen.items():
                            series.append(float(r[prefix + geo]))
        r1, r0, r2, r3 = date_results
        require(r1 and r0 and r3, "control dates")
        require(r0[1] > r1[0] and r0[2] < 0, "20 July")
        require(abs(r3[2]) < 0.09, "2017")
        missing = clock != "label" and (hour, width, s) == (12, 12, 2)
        require(bool(r2) != missing, "NA")
        values = ["NA" if r is None else [f"{x:.4f}" for x in r] for r in date_results]
        canonical.append([*tag, values])
        base = gap = iw = None
        if r2:
            base, gap = r2[0] - r1[0], r1[2] - r2[2]
            require(base > 0 and gap > 0.24, "19 vs 21")
            ints = [round(v * 1000) for v in (*r1[:2], *r2[:2])]
            iw = ints[1] + ints[2] - ints[0] - ints[3]
            for offset in (0, 2):
                p, q = [rain[2014, d, offset] for d in (19, 21)]
                require(counterexample((p, q, *ints)), "quantized witness")
        old = []
        for series in frozen.values():
            if r2:
                a, b, c, d = series
                require(c > a and b - a + c - d > 0.24, "frozen ranking")
                old.extend((c - a, b - a + c - d))
            else:
                require(len(series) == 3, "frozen NA")
                old.extend((None, None))
        checks.append(
            (
                *tag,
                base,
                gap,
                iw,
                r0[1] - r1[0],
                r0[2],
                r2[2] if r2 else None,
                r3[2],
                max(frame_errors),
                *old,
            )
        )
    return pairs, checks, canonical


def linear_weights(stamps):
    u = [len(stamps) * t - sum(stamps) for t in stamps]
    den = sum(t * t for t in u)
    return [v * len(stamps) * DAY / den for v in u]


def tail_bounds(gps):
    """Adversarial missing-step bound. Keep the two incomplete rows as NA."""
    yield (
        "clock",
        "known",
        "missing",
        "reference_steps",
        "max_seen_m",
        "u0_mpd",
        "C_per_day",
        "tie_m",
        "gap024_m",
        "min_gap_at_max",
        "min_gap_at_2max",
        "min_gap_2max_and_5mm",
        "gap_at_101pct_tie",
    )
    obs = gps[2014, 2]
    ref = [p for p in obs if p[0] >= 19 * DAY]
    require(all(b[0] - a[0] == QUARTER for a, b in pairwise(ref)), "reference gap")
    n = 48
    for clk, seconds in (("UTC", 7200), ("GPST", 7216)):
        split = 21 * DAY + 12 * H + seconds * 1000
        starts = (split - 2 * DAY - 12 * H, split - 2 * DAY, split - 12 * H, split)
        blocks = [[p for p in obs if a <= p[0] < a + 12 * H] for a in starts]
        m = len(blocks[-1])
        require(
            [len(v) for v in blocks] == [48, 48, 48, 47 if clk == "UTC" else 46], "unexpected tail"
        )
        lat_k = radians(1e-9) * 6371000
        lon_k = lat_k * cos(radians(blocks[-1][0][1] * 1e-9))
        maximum = max(hypot((q[1] - p[1]) * lat_k, (q[2] - p[2]) * lon_k) for p, q in pairwise(ref))
        velocities = []
        sensitivities = []
        inputs = []
        for k, block in enumerate(blocks):
            # Fix the nominal projection for the coordinate-error exercise.
            t0, phi, lam = block[0]
            coords = [
                ((x - phi) * lat_k, (y - lam) * lat_k * cos(radians(phi * 1e-9)))
                for t, x, y in block
            ]
            require(all(p[0] - t0 == j * QUARTER for j, p in enumerate(block)), "grid")
            weights = linear_weights([t0 + j * QUARTER for j in range(n)])
            # All missing coordinates include the displacement up to the last fix.
            obs_w = weights[: len(block) - 1] + [sum(weights[len(block) - 1 :])]
            sensitivities.append(sum(map(abs, obs_w)))
            vec = tuple(sum(w * p[j] for w, p in zip(obs_w, coords)) for j in (0, 1))
            v = hypot(*vec)
            if k != 3:
                require(abs(window(obs, starts[k], 12 * H)[1] - v) < 1e-12, "known fit")
            inputs.append((coords, weights, obs_w, tuple(x / v for x in vec)))
            velocities.append(v)
        coeff = sum(sum(weights[j:]) for j in range(m, n))
        a, b, c, u0 = velocities
        gap0 = b - a + c - u0
        tie, weak = gap0 / coeff, (gap0 - 0.24) / coeff
        lower = gap0 - 2 * maximum * coeff - 0.005 * sum(sensitivities)

        def construct(limit, eps, inputs=inputs):
            # Increase a,d and decrease b,c in their own directions. Complete
            # missing steps in the u0 direction and refit the full trajectories.
            speeds = []
            for (xy, w, w_obs, unit), sign in zip(inputs, (1, -1, -1, 1)):
                alt = [
                    tuple(x[j] + eps * unit[j] * sign * ((r > 0) - (r < 0)) for j in (0, 1))
                    for x, r in zip(xy, w_obs)
                ]
                while len(alt) < n:
                    alt.append(tuple(alt[-1][j] + limit * unit[j] for j in (0, 1)))
                speeds.append(hypot(*(sum(r * x[j] for r, x in zip(w, alt)) for j in (0, 1))))
            return speeds[1] - speeds[0] + speeds[2] - speeds[3]

        flip = construct(1.01 * tie, 0)
        require(
            abs(construct(tie, 0)) < 1e-12
            and flip < 0
            and abs(construct(weak, 0) - 0.24) < 1e-12
            and abs(construct(2 * maximum, 0.005) - lower) < 1e-12,
            "sharp bound",
        )
        yield (
            clk,
            m,
            n - m,
            len(ref) - 1,
            maximum,
            u0,
            coeff,
            tie,
            weak,
            gap0 - maximum * coeff,
            gap0 - 2 * maximum * coeff,
            lower,
            flip,
        )


def digest(groups):
    return sha256(json.dumps(sorted(groups), separators=(",", ":")).encode()).hexdigest()


def compare_printout(path, pairs, rain, full):
    """Optional, only for text from a separately inspected local run of the source."""
    from ast import literal_eval

    lines = path.read_text(encoding="utf-8").splitlines()
    require(len(lines) == 37 and lines[0].startswith("mm "), "not a 36-row printout")
    amounts = literal_eval(lines[0][3:])
    for row, h in zip(amounts, (0, 2)):
        require(
            len(row) == 4
            and all(abs(float(rain[y, d, h]) - p) < 1e-8 for p, (y, d) in zip(row, DATES)),
            "rain output",
        )
    lookup = {r[:6]: r[9:] for r in pairs}
    errors = []
    for line in lines[1:]:
        clock, hour, width, station, values = line.split(maxsplit=4)
        groups = literal_eval(values)
        require(len(groups) == 4, "dates")
        for (y, day), row in zip(DATES, groups):
            key = (clock, int(hour), int(width), int(station), y, day)
            computed = lookup.pop(key)
            if row == "NA":
                require(computed[-1] is None, "NA")
            else:
                require(len(row) == 3 and computed[-1] is not None, "triplet")
                errors.extend(abs(a - b) for a, b in zip(row, computed))
    require(not lookup and len(errors) == 426 and len(amounts) == 2, "output size")
    require(max(errors) <= (1e-8 if full else 0.00005 + 1e-8), "comparison tolerance")
    print("numeric comparisons", len(errors), "largest absolute error", max(errors))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inputs", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--reference", type=Path, help="optional original four-place printout")
    ap.add_argument("--unrounded", type=Path, help="optional full precision printout")
    args = ap.parse_args()
    out = args.out
    contract_tests()
    gps, aws = load(args.inputs / "all.zip")
    precipitation = list(rainfall(aws))
    rain = {r[:3]: round(r[4] * 100) for r in precipitation[1:]}
    require(
        [[rain[y, d, h] for y, d in DATES] for h in (0, 2)]
        == [[477, 0, 1888, 1016], [467, 0, 1907, 1076]],
        "daily rain",
    )
    lookup = dict(select_grid(out / "grid.csv"))
    pairs, checks, canonical = collect(gps, rain, lookup)
    for ref, full in ((args.reference, False), (args.unrounded, True)):
        if ref:
            compare_printout(ref, pairs, {r[:3]: r[4] for r in precipitation[1:]}, full)
    identity = ("clock", "hour", "width_h", "station")
    bow.write_table(out, "days", precipitation)
    bow.write_table(
        out,
        "fits",
        [
            (*identity, "year", "day", "shift_s", "npre", "npost", "pre", "post", "increment"),
            *pairs,
        ],
    )
    bow.write_table(
        out,
        "verification",
        [
            (
                *identity,
                "B",
                "minus_D",
                "integer_minus_D_mm",
                "post20_minus_pre19",
                "inc20",
                "inc21",
                "inc17",
                "max_sphere_diff",
                "grid_sphere_B",
                "grid_sphere_minus_D",
                "grid_wgs_B",
                "grid_wgs_minus_D",
            ),
            *checks,
        ],
    )
    print("window counts", Counter((r[7], r[8]) for r in pairs))
    for i, name in enumerate(
        (
            "B",
            "-D",
            "integer gap",
            "post20-pre19",
            "inc20",
            "inc21",
            "inc17",
            "sphere discrepancy",
            "grid_sphere_B",
            "grid_sphere_minus_D",
            "grid_wgs_B",
            "grid_wgs_minus_D",
        ),
        4,
    ):
        scores = [(r[i], *r[:4]) for r in checks if r[i] is not None]
        print(name, len(scores), min(scores), max(scores))
    bow.write_table(out, "tail", tail_bounds(gps))
    # Canonical result of the manually inspected and separately run source script.
    require(
        digest(canonical) == "47d5aff3132efb2122b9a13dba606dd2090836533eff0ad3950120df33037840",
        "rounded outputs differ from original",
    )
    print("canonical hash", digest(canonical))


if __name__ == "__main__":
    main()
