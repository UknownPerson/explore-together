"""Recompute the Bowdoin event contrast and register Fig. 6b. CC BY 4.0, dainuofei.
Source data and figure: Sugiyama et al., 10.17632/nd39zk6fhh.1 and
10.5194/tc-19-525-2025. All times internal to the code are seconds from
a notional July 0. No timezone is silently attached to the data files.
"""

import argparse
import csv
from bisect import bisect_left, bisect_right
from datetime import datetime
from hashlib import sha256
from io import BytesIO
from itertools import accumulate
from math import cos, fsum, hypot, radians, sin, sqrt
from pathlib import Path
from statistics import median
from urllib.request import Request, urlopen
from zipfile import ZipFile

H, DAY, Q = 3600, 86400, 900
ZIP = "https://data.mendeley.com/public-api/zip/nd39zk6fhh/download/1"
FIG = "https://tc.copernicus.org/articles/19/525/2025/tc-19-525-2025-f06-web.png"
PNG_HASH = "c66ab533a651ba317122b17782b191586fedefacbe8f54ad51a2be8423a42917"
ROOT = "GPS, AWS and glacier front position data from Bowdoin Glacier/"
HASHES = {
    "AWS/bowdoin_aws_2013.dat": "1409206d7658b25e66e1b64253ce912d739edd6f5524336802bad88d70b590ed",
    "AWS/bowdoin_aws_2014.dat": "20fc9b303349c6bfc2b32c93f034df2ea490cd4a7770c83b72dfe8d93d877d33",
    "AWS/bowdoin_aws_2017.dat": "8445523c98b7abb606b0eb527bfcd52ab4aed2b75243c7a6f1c1e39ddac1b6bc",
    "GPS/2014/B1401_15min.dat": "af33bd47607bd4695782ad160773cfddbcd1a311916eb403d23582615ee2ed4e",
    "GPS/2014/B1402_15min.dat": "a25f0dbaf360c94c15e359e7274796f00ae11f4ca9ffc045a6815295e295a83c",
    "GPS/2014/B1403_15min.dat": "e4fafd9ce1636c2057617fbdc8ea6d3b7c5307a78faa035e9067c029fb1446d3",
}


def get_inputs(folder, download):
    def read(name, url):
        path = folder / name
        if not path.exists() and download:
            agent = "Bowdoin-Replication/1.0 (OpenSciLang; research verification)"
            with urlopen(Request(url, headers={"User-Agent": agent}), timeout=60) as req:
                data = req.read(10_000_001)
            if len(data) > 10_000_000:
                raise ValueError("Unexpected download size")
            folder.mkdir(parents=True, exist_ok=True)
            with path.open("xb") as f:
                f.write(data)
        return path.read_bytes()

    files = {}
    with ZipFile(BytesIO(read("all.zip", ZIP))) as z:
        for name, digest in HASHES.items():
            member = z.getinfo(ROOT + name)
            if member.file_size > 500_000:
                raise ValueError(name)
            buf = z.read(member)
            if sha256(buf).hexdigest() != digest:
                raise ValueError("V1 file changed: " + name)
            files[name] = buf.decode("ascii").splitlines()
    png = read("f6web.png", FIG)
    if sha256(png).hexdigest() != PNG_HASH:
        raise ValueError("Figure changed: expected f06-web.png, 2067 x 1121")
    return files, png


def stamp(s):
    dt = datetime.strptime(s, "%Y/%m/%d %H:%M:%S")
    if dt.month != 7:
        raise ValueError(s)
    return dt.day * DAY + dt.hour * H + dt.minute * 60 + dt.second


def weather(files, year=2014):
    # 1-based cols 5 / 8 / 9 inferred as temperature / counter / increment.
    rows = csv.reader(files[f"AWS/bowdoin_aws_{year}.dat"])
    ans = {}
    for r in rows:
        t = stamp(r[0])
        if t in ans or t % 300 or len(r) != 11:
            raise ValueError(r)
        ans[t] = (float(r[4]), float(r[7]), float(r[8]))
    return ans


def positions(files, station):
    # All checks precede the removal of byte-identical duplicates.
    points, seen = {}, {}
    for line in files[f"GPS/2014/B140{station}_15min.dat"]:
        date, hms, lat, lon, _, flag, *rest = line.split()
        t = stamp(date + " " + hms.split(".")[0])
        if (
            not hms.endswith((".000", ".001"))
            or flag != "1"
            or len(rest) != 9
            or (t in seen and seen[t] != line)
        ):
            raise ValueError(line)
        seen[t] = line
        points[t] = (int(lon.replace(".", "")), int(lat.replace(".", "")))
    return Track(points)


def scales(lat):
    # metres per nanodegree, E/N on a fixed tangent plane per station
    phi = radians(lat)
    k = radians(1e-9)
    f = 1 / 298.257223563
    e2 = f * (2 - f)
    g = 1 - e2 * sin(phi) ** 2
    r = k * 6378137 / sqrt(g)
    return (
        (r * cos(phi), r * (1 - e2) / g),
        (k * 6371000 * cos(phi), k * 6371000),
        (111320e-9 * cos(phi), 111320e-9),
    )


class Track:
    """Prefix sums on integer seconds and nanodegrees give exact OLS numerators."""

    def __init__(self, points):
        self.t = sorted(points)
        self.points = points
        self.scale = scales(sum(y for x, y in points.values()) / len(points) * 1e-9)
        rows = [
            (t, t * t, x, t * x, y, t * y, int(t % Q != 0)) for t in self.t for x, y in [points[t]]
        ]
        self.sums = [list(accumulate(v, initial=0)) for v in zip(*rows)]

    def fit(self, a, b, edges="[)"):
        lo = (bisect_left if edges[0] == "[" else bisect_right)(self.t, a)
        hi = (bisect_right if edges[1] == "]" else bisect_left)(self.t, b)
        n = hi - lo
        ta, tb = a + int(edges[0] == "("), b - int(edges[1] == ")")
        expected = tb // Q - (ta - 1) // Q
        if n < 2:
            return n, False, ()
        t, tt, x, tx, y, ty, off = [v[hi] - v[lo] for v in self.sums]
        fac = DAY / (n * tt - t * t)
        vx, vy = (n * tx - t * x) * fac, (n * ty - t * y) * fac
        return (
            n,
            n == expected and off == 0,
            tuple(hypot(vx * sx, vy * sy) for sx, sy in self.scale),
        )

    def adjacent(self, t, w, edges="[)"):
        return (self.fit(t - w, t, edges), self.fit(t, t + w, edges))


def write_table(folder, name, rows):
    with (folder / (name + ".csv")).open("w", newline="", encoding="utf-8") as fp:
        w = csv.writer(fp, lineterminator="\n")
        for r in rows:
            w.writerow([format(v, ".10f") if isinstance(v, float) else v for v in r])


def xpixel(t):
    return 800.5 + (t / DAY - 16) * 97


def digitize(png):
    """Web Fig. 6b only: RGB line centres, temperature and hourly bar tops."""
    from PIL import Image

    img = Image.open(BytesIO(png)).convert("RGB")
    if img.size != (2067, 1121):
        raise ValueError(img.size)
    pix = img.load()
    curves = {k: {} for k in ("G1", "G2", "G3", "T")}
    for x in range(813, 1468):
        ys = [[], [], []]  # RGB order
        black = []
        for y in range(42, 935):
            rgb = pix[x, y]
            m = max(rgb)
            if m < 70 and y < 335 and not (x < 907 and y < 137):
                black.append(y)
            if 3 * m - sum(rgb) > 260:
                ys[rgb.index(m)].append(y)
        for key, col in zip(("G1", "G2", "G3"), (ys[0], ys[2], ys[1])):
            if col:
                curves[key][x] = 0.5 + (950.5 - median(col)) / 458
        if black:
            curves["T"][x] = (378.5 - median(black)) / 22.9
    rain = {}
    for day in (19, 21):
        for h in range(1, 24):
            t = day * DAY + h * H
            x = int(xpixel(t) + 0.5)
            # Avoid ticks at midnight and the top temperature trace.
            top = next((y for y in range(335, 949) if max(pix[x, y]) < 70), 950)
            rain[t] = (950.5 - top) / 114.5
    return curves, rain


def loss(pairs):
    diff = [a - b for a, b in pairs]
    return (fsum(map(abs, diff)) / len(diff), sqrt(fsum(d * d for d in diff) / len(diff)))


def clock_test(tracks, aws, curves, trim=0):
    """Same comparison times for all candidate lags within each score row set."""
    yield ("trace", "block", "radius_min", "x_shift_px", "n", "file_minus_plot_min", "mae", "rmse")
    offsets = range(-6 * H, 6 * H + Q, Q)
    for key, trace in curves.items():
        for minutes in (60, 45, 90, 120):
            radius = minutes * 60
            est = {}
            for t in range(16 * DAY - 6 * H, 22 * DAY + 6 * H, Q):
                if key == "T":
                    ts = range(t - radius, t + radius + 1, 300)
                    if all(u in aws for u in ts):
                        est[t] = fsum(aws[u][0] for u in ts) / len(ts)
                else:
                    _n, full, v = tracks[int(key[1])].fit(t - radius, t + radius, "[]")
                    if full:
                        est[t] = v[0]
            for start in (16, 19):
                for xshift in (0, -1, 1) if minutes == 60 else (0,):
                    pairs = []
                    for t in range(start * DAY + trim, (start + 3) * DAY - trim, Q):
                        x = int(xpixel(t) + 0.5) + xshift
                        if x in trace and all(t + dt in est for dt in offsets):
                            pairs.append((t, trace[x]))
                    for dt in offsets:
                        score = loss((a, est[t + dt]) for t, a in pairs)
                        yield (key, start, minutes, xshift, len(pairs), dt // 60, *score)


def rain_test(aws, bars):
    yield (
        "day",
        "bin_start_minus_label_min",
        "n",
        "mae_mm",
        "rmse_mm",
        "peak_label_h",
        "peak_mm",
        "at_08_mm",
    )
    for day in (19, 21):
        for off in range(-180, 181, 5):
            pts = [
                (t, fsum(aws[u][2] for u in range(t + off * 60, t + off * 60 + H, 300)))
                for t in bars
                if t // DAY == day
            ]
            peak, amount = max(pts, key=lambda q: q[1])
            yield (
                day,
                off,
                len(pts),
                *loss((bars[t], p) for t, p in pts),
                (peak % DAY) // H,
                amount,
                dict(pts)[day * DAY + 8 * H],
            )


def check_weather(files, bars):
    yield (
        "year",
        "day",
        "n",
        "left_mm",
        "right_mm",
        "counter_next_00",
        "max_counter_delta_error_mm",
        "left_peak_hour",
        "left_peak_mm",
        "time10_min",
        "time50_min",
        "plot_peak_hour",
        "plot_peak_mm",
    )
    for year, day in ((2013, 13), (2014, 19), (2014, 21), (2017, 10)):
        aws = weather(files, year)
        t = day * DAY
        a = [aws[u] for u in range(t, t + DAY + 1, 300)]
        rain = [r for temp, counter, r in a]
        left, right = fsum(rain[:-1]), fsum(rain[1:])
        errors = [abs(a[i][1] - a[i - 1][1] - a[i][2]) for i in range(2, len(a))]
        hourly = [fsum(rain[h * 12 : (h + 1) * 12]) for h in range(24)]
        quant = [
            next(i * 5 for i, v in enumerate(accumulate(rain)) if v >= f * left) for f in (0.1, 0.5)
        ]
        b = max(
            ((u % DAY // H, v) for u, v in bars.items() if year == 2014 and u // DAY == day),
            key=lambda e: e[1],
            default=("", ""),
        )
        yield (
            year,
            day,
            len(a) - 1,
            left,
            right,
            a[-1][1],
            max(errors),
            hourly.index(max(hourly)),
            max(hourly),
            *quant,
            *b,
        )


def dictionary(tracks):
    """Pre-comparison lookup table. Non-full fits are diagnostics only."""
    cols = ("n", "full", "wgs", "sphere", "degree")
    yield (
        "station",
        "day",
        "file_min",
        "width_min",
        "edges",
        *("pre_" + k for k in cols),
        *("post_" + k for k in cols),
    )

    def values(row):
        n, full, v = row
        return (n, int(full), *(v or ("", "", "")))

    for s, g in tracks.items():
        for d in (19, 21):
            for m in range(-360, 1801, 15):
                for w in range(120, 1441, 15):
                    for edges in ("[)", "(]", "[]", "()"):
                        pre, post = g.adjacent(d * DAY + m * 60, w * 60, edges)
                        yield (s, d, m, w, edges, *values(pre), *values(post))


def compare(track, t1, t2, w, edges="[)"):
    fits = (*track.adjacent(t1, w, edges), *track.adjacent(t2, w, edges))
    if not all(full for _, full, _ in fits):
        return None
    a, b, c, d = [v[0] for _, _, v in fits]
    return a, b, c, d, b - a, d - c, c - a, (d - c) - (b - a)


def slope_bound(n):
    # Sum of absolute OLS weights (time in days), for n regular 15-min points.
    u = [2 * i - n + 1 for i in range(n)]
    return 2 * (DAY / Q) * sum(map(abs, u)) / sum(a * a for a in u)


def radii(v, n):
    # Sufficient (strict inequalities below these radii) in millimetres.
    c = slope_bound(n)
    return (1000 * v[6] / (2 * c), -1000 * v[7] / (4 * c), 1000 * abs(v[5]) / (2 * c))


CONTRAST = ("pre1", "post1", "pre2", "post2", "inc1", "inc2", "B", "D")


def event_rows(tracks, aws):
    yield (
        "station",
        "anchor",
        "file_minus_aws_min",
        "aws_min1",
        "aws_min2",
        "width_h",
        *CONTRAST,
        "radius_B_mm",
        "radius_negD_mm",
        "radius_inc2_mm",
    )
    accum = []
    for day in (19, 21):
        p = [aws[t][2] for t in range(day * DAY, (day + 1) * DAY, 300)]
        accum.append(
            [
                next(i * 5 for i, v in enumerate(accumulate(p)) if v >= f * fsum(p))
                for f in (0.1, 0.5)
            ]
        )
    anchors = {
        "plot_peak": (480, 480),
        "q10": (accum[0][0], accum[1][0]),
        "q50": (accum[0][1], accum[1][1]),
    }
    for s, g in tracks.items():
        for anchor, (m1, m2) in anchors.items():
            for dt in (120, 0):
                for w in (2, 3, 4, 6, 8, 12):
                    v = compare(g, 19 * DAY + (m1 + dt) * 60, 21 * DAY + (m2 + dt) * 60, w * H)
                    yield (s, anchor, dt, m1, m2, w, *((*v, *radii(v, w * 4)) if v else ("",) * 11))


def binning(tracks, aws):
    """12 distinct 60-min partitions of the 5-min rain samples."""
    yield (
        "phase_min",
        "mid1_min",
        "mid2_min",
        "peak1_mm",
        "peak2_mm",
        "file_minus_aws_min",
        "station",
        "width_h",
        *CONTRAST,
    )
    for phase in range(-30, 30, 5):
        peaks = []
        for day in (19, 21):
            scores = []
            for h in range(24):
                a = day * DAY + h * H + phase * 60
                scores.append((fsum(aws[t][2] for t in range(a, a + H, 300)), a + H // 2))
            scores.sort(reverse=True)
            if scores[0][0] - scores[1][0] < 1e-5:
                raise ValueError("Tied peak: decide how to break it")
            peaks.append(scores[0])
        (p1, t1), (p2, t2) = peaks
        for dt in (90, 105, 120, 135, 150):
            for s, g in tracks.items():
                for w in (2, 3, 4, 6, 8, 12):
                    v = compare(g, t1 + dt * 60, t2 + dt * 60, w * H)
                    if v is None:
                        raise ValueError("Binning grid lost coverage")
                    yield (phase, t1 % DAY // 60, t2 % DAY // 60, p1, p2, dt, s, w, *v)


def controls(tracks, aws):
    yield (
        "day1",
        "day2",
        "station",
        "aws_n1",
        "aws_n2",
        "rain1_mm",
        "rain2_mm",
        "complete_GPS",
        "dry_pair",
        *CONTRAST,
    )
    for d in range(10, 17):
        rain = [
            [aws[t][2] for t in range(i * DAY + 2 * H, i * DAY + 14 * H, 300) if t in aws]
            for i in (d, d + 2)
        ]
        for s, g in tracks.items():
            v = compare(g, d * DAY + 10 * H, (d + 2) * DAY + 10 * H, 6 * H)
            valid = bool(v) and all(len(p) == 144 and not any(p) for p in rain)
            yield (
                d,
                d + 2,
                s,
                *map(len, rain),
                *map(fsum, rain),
                int(bool(v)),
                int(valid),
                *(v or ("",) * 8),
            )


def independent_slope(grid, t, w, ms=None, error=0, direction=0):
    """Direct centred dot products, [t,t+w). Test actual ms and worst-case error."""
    ms = ms or {}
    ti = [u for u in grid.t if 1000 * t <= 1000 * u + ms.get(u, 0) < 1000 * (t + w)]
    stamp_ms = [1000 * (u - t) + ms.get(u, 0) for u in ti]
    centre = fsum(stamp_ms) / len(ti)
    d = [v - centre for v in stamp_ms]
    den = fsum(v * v for v in d)
    weights = [v * (1000 * DAY) / den for v in d]
    coords = [
        [(grid.points[u][k] - grid.points[ti[0]][k]) * grid.scale[0][k] for u in ti] for k in (0, 1)
    ]
    vel = [fsum(v * a for v, a in zip(x, weights)) for x in coords]
    speed = hypot(*vel)
    if not error:
        return speed
    shifted = [
        [x + direction * error * (v / speed) * ((a > 0) - (a < 0)) for x, a in zip(z, weights)]
        for z, v in zip(coords, vel)
    ]
    return hypot(*(fsum(x * a for x, a in zip(z, weights)) for z in shifted))


def accuracy_checks(files, tracks):
    yield (
        "station",
        "width_h",
        "max_direct_diff",
        "max_ms_diff",
        "B",
        "D",
        "inc2",
        "radius_B_mm",
        "radius_negD_mm",
        "radius_inc2_mm",
        "D_max_5mm",
        "D_at_101pct_radius",
        "inc2_at_101pct_radius",
    )
    for s, g in tracks.items():
        ms = {stamp(r[:19]): int(r[20:23]) for r in files[f"GPS/2014/B140{s}_15min.dat"]}
        t1, t2 = 19 * DAY + 10 * H, 21 * DAY + 10 * H
        for width in (2, 3, 4, 6, 8, 12):
            w = width * H
            starts = (t1 - w, t1, t2 - w, t2)
            v = compare(g, t1, t2, w)
            rb, rd, ri = radii(v, 4 * width)

            def check_time(st, g=g, w=w, starts=starts, v=v):
                return max(
                    abs(independent_slope(g, t, w, ms=st) - speed) for t, speed in zip(starts, v)
                )

            def change(err_mm, signs, g=g, w=w, starts=starts):
                a, b, c, d = [
                    independent_slope(g, t, w, error=err_mm / 1000, direction=j)
                    for t, j in zip(starts, signs)
                ]
                return (d - c) - (b - a), d - c

            if check_time(None) > 1e-10:
                raise ValueError("prefix and dot products differ")
            signs = (1, -1, -1, 1)
            k = 1 if v[5] > 0 else -1
            flip_d = change(rd * 1.01, signs)[0]
            flip_i = change(ri * 1.01, (0, 0, k, -k))[1]
            if flip_d <= 0 or flip_i * v[5] >= 0:
                raise ValueError("perturbation failed")
            yield (
                s,
                width,
                check_time(None),
                check_time(ms),
                v[6],
                v[7],
                v[5],
                rb,
                rd,
                ri,
                change(5, signs)[0],
                flip_d,
                flip_i,
            )


def envelopes(tracks, aws):
    """Deduplicate by exact GPS sample membership, not by numerical closeness."""
    rows = list(binning(tracks, aws))[1:]
    peaks = {p: (m1, m2) for p, m1, m2, *_ in rows}
    yield (
        "policy",
        "station",
        "width_h",
        "distinct",
        "exceptions",
        "min_B",
        "max_D",
        "min_inc2",
        "max_inc2",
        "B_low_5mm",
        "D_high_5mm",
        "worst_D_file1_min",
        "worst_D_file2_min",
    )
    for policy in ("fixed", "common", "separate"):
        times = set()
        for m1, m2 in peaks.values():
            for d1 in range(90, 151, 15):
                for d2 in range(90, 151, 15):
                    if policy == "fixed" and (d1 != 120 or d2 != 120):
                        continue
                    if policy == "common" and d1 != d2:
                        continue
                    times.add((15 * ((m1 + d1 + 14) // 15), 15 * ((m2 + d2 + 14) // 15)))
        for s, g in tracks.items():
            for w in (2, 3, 4, 6, 8, 12):
                sols = {
                    (a, b): compare(g, 19 * DAY + a * 60, 21 * DAY + b * 60, w * H)
                    for a, b in sorted(times)
                }
                if not all(sols.values()):
                    raise ValueError("incomplete data for membership test")
                low = min(v[6] for v in sols.values())
                high = max(v[7] for v in sols.values())
                worst = max(sols, key=lambda k: sols[k][7])
                bound = 0.005 * slope_bound(4 * w)
                bad = sum(v[6] <= 0 or v[7] >= 0 for v in sols.values())
                yield (
                    policy,
                    s,
                    w,
                    len(times),
                    bad,
                    low,
                    high,
                    min(v[5] for v in sols.values()),
                    max(v[5] for v in sols.values()),
                    low - 2 * bound,
                    high + 4 * bound,
                    *worst,
                )


def synthetic():
    """Known integer displacements. Set the arbitrary coordinate unit to metres."""

    def series(u, v):
        pts = {}
        for centre, before, after in ((DAY, u[0], u[1]), (3 * DAY, v[0], v[1])):
            for j in range(-24, 25):
                dx, dy = before if j < 0 else after
                pts[centre + j * Q] = (1234 + j * dx, 789 + j * dy)
        g = Track(pts)
        # Input changes per 15 min encode m/d by construction.
        g.scale = ((Q / DAY, Q / DAY),)
        return g

    p, q, r = (3, 4), (0, -7), (-8, 0)
    for x, y, expect in (
        ((p, p), (p, p), (0, 0, 0, 0)),
        ((p, q), (r, q), (2, -1, 3, -3)),
        ((r, q), (p, q), (-1, 2, -3, 3)),
    ):
        g = series(x, y)
        got = compare(g, DAY, 3 * DAY, 6 * H)
        if any(abs(a - b) > 1e-12 for a, b in zip(got[4:], expect)):
            raise ValueError("synthetic contrast")
    if any(
        g.fit(DAY, DAY + 6 * H, e)[0] != n
        for e, n in (("[)", 24), ("(]", 24), ("[]", 25), ("()", 23))
    ):
        raise ValueError("endpoints")
    del g.points[DAY + Q]
    if compare(Track(g.points), DAY, 3 * DAY, 6 * H) is not None:
        raise ValueError("gap passed")
    g.points[DAY + Q + 38] = (0, 0)
    if compare(Track(g.points), DAY, 3 * DAY, 6 * H) is not None:
        raise ValueError("off-grid substitution passed")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inputs", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--download", action="store_true", help="get missing V1 zip and PNG")
    ap.add_argument("--grid", action="store_true", help="write the large lookup CSV")
    args = ap.parse_args()
    synthetic()
    files, png = get_inputs(args.inputs, args.download)
    aws = weather(files)
    tracks = {s: positions(files, s) for s in range(1, 4)}
    curves, bars = digitize(png)
    out = args.out
    out.mkdir(exist_ok=True, parents=True)
    for name, rows in (
        ("weather", check_weather(files, bars)),
        ("rain", rain_test(aws, bars)),
        ("clock", clock_test(tracks, aws, curves)),
        ("trimmed", clock_test(tracks, aws, curves, 8 * H)),
        ("events", event_rows(tracks, aws)),
        ("phases", binning(tracks, aws)),
        ("controls", controls(tracks, aws)),
        ("accuracy", accuracy_checks(files, tracks)),
        ("envelopes", envelopes(tracks, aws)),
    ):
        write_table(out, name, rows)
    if args.grid:
        write_table(out, "grid", dictionary(tracks))
    print("Synthetic tests, input hashes and direct refits passed.")
    for s, g in tracks.items():
        v = compare(g, 19 * DAY + 10 * H, 21 * DAY + 10 * H, 6 * H)
        print(f"GPS{s} at 08 LT, 6 h: B={v[6]:+.6f}, D={v[7]:+.6f}, inc21={v[5]:+.6f} m/d")


if __name__ == "__main__":
    main()
