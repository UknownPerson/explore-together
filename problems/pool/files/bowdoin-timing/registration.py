"""Registration controls added after checking the proposal. CC BY 4.0, dainuofei.
Inputs are the unmodified V1 archive and the publisher's Figure 6 web PNG.
"""

import argparse
import csv
from io import BytesIO
from itertools import groupby
from math import fsum
from pathlib import Path
from statistics import median

import bow
import compare
from PIL import Image

D, H, Q = bow.DAY, bow.H, bow.Q
# First midnight, last midnight, x at those ticks (zero-based).
AXES = {2013: (10, 16, 185.5, 769.5), 2014: (16, 23, 800.5, 1479.5), 2017: (8, 12, 1514.0, 1899.5)}


def col(year, t):
    a, b, x0, x1 = AXES[year]
    return int(x0 + (x1 - x0) * (t / D - a) / (b - a) + 0.5)


def rain_profiles(files, png):
    """Compare the 12 partitions at their own bin centres; days in Figure 6."""
    pix = Image.open(BytesIO(png)).convert("RGB").load()
    yield (
        "year",
        "day",
        "phase_min",
        "dx_px",
        "n",
        "mae_mm",
        "rmse_mm",
        "first_full_h",
        "index_phase_min",
        "missing_since_first",
        "peak_mid_min",
        "peak_mm",
        "pixel_mm",
    )
    for year, day in ((2013, 13), (2014, 19), (2014, 21), (2017, 10)):
        aws = bow.weather(files, year)
        # Exploratory mechanism: start at the first whole hour, count rows in
        # blocks of 12. Compare the implied phase, not a claim about author code.
        start = min(t for t in aws if t % H == 0)
        slots = list(range(start, day * D, 300))
        lost = sum(t not in aws for t in slots)
        idx = [t for t in sorted(aws) if t >= start][::12]
        phases = {((t // 60 + 30) % 60) - 30 for t in idx if t // D == day}
        if len(phases) != 1:
            raise ValueError("row phase changed")
        (phase_hat,) = phases
        y0 = {2013: 290, 2014: 335, 2017: 450}[year]

        def measured(x, y0=y0):
            top = next((y for y in range(y0, 949) if max(pix[x, y]) < 70), 950)
            return (950.5 - top) / 114.5

        for phase in range(-30, 30, 5):
            centres = [day * D + h * H + (phase + 30) * 60 for h in range(1, 24)]
            bins = [fsum(aws[u][2] for u in range(t - H // 2, t + H // 2, 300)) for t in centres]
            peak = bins.index(max(bins))
            for dx in (0, -1, 1):
                observed = [measured(col(year, t) + dx) for t in centres]
                yield (
                    year,
                    day,
                    phase,
                    dx,
                    len(bins),
                    *bow.loss(zip(bins, observed)),
                    start % D // H,
                    phase_hat,
                    lost,
                    centres[peak] % D // 60,
                    bins[peak],
                    observed[peak],
                )


def read_2017(png):
    # Same colour/vertical calibration as in panel b. Different annotation mask.
    px = Image.open(BytesIO(png)).convert("RGB").load()
    curves = {k: {} for k in ("G1", "G2", "G3", "T")}
    for x in range(1527, 1888):
        ys, temp = [[], [], []], []
        for y in range(42, 935):
            rgb = px[x, y]
            m = max(rgb)
            if m < 70 and y < 450 and not (x < 1615 and y < 137):
                temp.append(y)
            if 3 * m - sum(rgb) > 260:
                ys[rgb.index(m)].append(y)
        for k, vs in zip(("G1", "G2", "G3"), (ys[0], ys[2], ys[1])):
            if vs:
                curves[k][x] = 0.5 + (950.5 - median(vs)) / 458
        if temp:
            curves["T"][x] = (378.5 - median(temp)) / 22.9
    return curves


def mismatches(files, gps, png):
    """Hold support fixed across station permutations and competing lags."""
    yield ("year", "trace", "file", "lag_min", "n", "mae", "rmse")
    for year in (2014, 2017):
        a, b = AXES[year][:2]
        traces = bow.digitize(png)[0] if year == 2014 else read_2017(png)
        aws = bow.weather(files, year)
        est = {k: {} for k in traces}
        for i in (1, 2, 3):
            g = bow.Track({(t + 500) // 1000: (x, y) for t, y, x in gps[year, i]})
            for t in range(a * D - 6 * H, b * D + 6 * H, Q):
                _n, covered, v = g.fit(t - H, t + H, "[]")
                if covered:
                    est[f"G{i}"][t] = v[0]
        for t in range(a * D - 6 * H, b * D + 6 * H, Q):
            ts = range(t - H, t + H + 1, 300)
            if all(u in aws for u in ts):
                est["T"][t] = fsum(aws[u][0] for u in ts) / len(ts)
        shifts = range(-6 * H, 6 * H + Q, Q)
        for names in (("G1", "G2", "G3"), ("T",)):
            times = [
                t
                for t in range(a * D, b * D, Q)
                if all(col(year, t) in traces[k] for k in names)
                and all(t + dt in est[k] for k in names for dt in shifts)
            ]
            for trace in names:
                for who in names:
                    for dt in shifts:
                        score = bow.loss(
                            (traces[trace][col(year, t)], est[who][t + dt]) for t in times
                        )
                        yield (year, trace, who, dt // 60, len(times), *score)


def best_rows(path):
    yield (
        "trim_h",
        "trace",
        "block",
        "radius_min",
        "x_shift_px",
        "n",
        "mae_best_min",
        "rmse_best_min",
        "rmse_best",
        "rmse_0",
        "rmse_120",
    )
    for name, trim in (("clock", 0), ("trimmed", 8)):
        with (path / (name + ".csv")).open(newline="") as f:
            data = csv.reader(f)
            next(data)
            for key, rows in groupby(data, lambda row: row[:5]):
                scores = {int(r[5]): (float(r[6]), float(r[7])) for r in rows}
                m = min(scores, key=lambda d: scores[d][0])
                r = min(scores, key=lambda d: scores[d][1])
                yield (trim, *key, m, r, scores[r][1], scores[0][1], scores[120][1])


def chart(folder, files):
    """Static, dependency-free SVG. Curves are derived errors, not copied artwork."""

    def rows(name):
        with (folder / name).open(newline="") as f:
            return list(csv.DictReader(f))

    scores = rows("swap.csv")
    bounds = rows("envelopes.csv")
    cuts = set()
    for r in rows("phases.csv"):

        def ticks(k, r=r):
            m = int(r[k])
            return range((m + 90 + 14) // 15, (m + 150 + 14) // 15 + 1)

        cuts.update((t1, t2) for t1 in ticks("mid1_min") for t2 in ticks("mid2_min"))
    tracks = {i: bow.positions(files, i) for i in (1, 2, 3)}
    ink, muted, grid = "#152c42", "#4a6374", "#d5dfe5"
    colors = ("#bc3e21", "#005d9b", "#067566")
    lines = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1170 458" width="1170" height="458">',
        "<title>Bowdoin Glacier, July 2014. Clock alignment and increment differences.</title>",
        (
            "<desc>GPS curves match best at a two-hour offset, temperature at zero. "
            "Only the two-hour fits allow a reversal among the tested peak partitions.</desc>"
        ),
        '<rect width="1170" height="458" fill="white"/>',
        '<g font-family="Arial, PingFang SC, Hiragino Sans GB, Microsoft YaHei, sans-serif">',
    ]

    def text(x, y, s, sz=16, color=ink, anchor="start", weight=400):
        lines.append(
            f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{sz}" '
            f'font-weight="{weight}" fill="{color}">{s}</text>'
        )

    def line(x, y, u, v, color=grid, size=1, pattern="none"):
        lines.append(
            f'<path d="M{x:.2f} {y:.2f} L{u:.2f} {v:.2f}" stroke="{color}" '
            f'stroke-width="{size}" stroke-dasharray="{pattern}"/>'
        )

    def dot(x, y, color, r=3.5):
        lines.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{color}"/>')

    def point(x, y, k, color):
        if k == 1:
            lines.append(
                f'<rect x="{x - 3:.2f}" y="{y - 3:.2f}" height="6" width="6" fill="{color}"/>'
            )
        elif k == 2:
            lines.append(f'<path d="M{x:.2f} {y - 4:.2f} l4 7 h-8 Z" fill="{color}"/>')
        else:
            dot(x, y, color)

    text(25, 34, "Bowdoin Glacier   /   2014 年 7 月", 22, weight=700)
    for i, color in enumerate(colors):
        x = 807 + 120 * i
        line(x, 27, x + 26, 27, color, 2)
        point(x + 13, 27, i, color)
        text(x + 34, 33, f"GPS{i + 1}", 17, color, weight=700)
    line(25, 52, 1145, 52)
    top, bot, width = 135, 348, 292
    for i, (xmin, ymax, head, unit) in enumerate(
        (
            (78, 0.25, "A   冰速曲线配准", "均方根误差（m/d）"),
            (456, 2.0, "B   气温曲线配准", "均方根误差（°C）"),
            (835, 0.2, "C   两次增量之差", "21 日增量 − 19 日增量（m/d）"),
        )
    ):
        xmax = xmin + width
        text(xmin - 42, 83, head, 20, weight=700)
        text(xmin - 42, 111, unit, 16, muted)
        ymin = -0.8 if i == 2 else 0

        def sy(a, ymin=ymin, ymax=ymax):
            return bot - (a - ymin) * (bot - top) / (ymax - ymin)

        steps = 4 if i == 1 else 5
        for j in range(steps + 1):
            y = ymin + j * (ymax - ymin) / steps
            line(
                xmin,
                sy(y),
                xmax,
                sy(y),
                ink if abs(y) < 1e-9 else grid,
                1.5 if abs(y) < 1e-9 else 1,
            )
            text(xmin - 9, sy(y) + 5, f"{y:.2f}" if i == 0 else f"{y:.1f}", 14, muted, "end")
        if i < 2:

            def sx(hour, xmin=xmin):
                return xmin + width * (hour + 6) / 12

            for j in range(-6, 7, 2):
                text(sx(j), bot + 23, str(j), 15, muted, "middle")
            text((xmin + xmax) / 2, bot + 49, "文件时刻 − 图上时刻（h）", 16, anchor="middle")
            v = 2 if i == 0 else 0
            line(sx(v), top + 26, sx(v), bot - 2, muted, 1.4, "4 4")
            text(sx(v), top + 18, f"{v:+d} h" if v else "0 h", 16, ink, "middle", 700)
            for k, key in enumerate(("G1", "G2", "G3") if i == 0 else ("T",)):
                color = colors[k] if not i else "#693a90"
                data = [
                    (sx(int(r["lag_min"]) / 60), sy(float(r["rmse"])))
                    for r in scores
                    if r["year"] == "2014" and r["file"] == r["trace"] == key
                ]
                points = " ".join(f"{x:.2f},{y:.2f}" for x, y in data)
                lines.append(
                    f'<polyline points="{points}" fill="none" '
                    f'stroke="{color}" stroke-width="2.6" stroke-linejoin="round"/>'
                )
                point(*max(data, key=lambda p: p[1]), k, color)
        else:
            for j, w in enumerate((2, 3, 4, 6, 8, 12)):
                x = xmin + (j + 0.5) * width / 6
                text(x, bot + 23, str(w), 15, muted, "middle")
                for k, color in enumerate(colors):
                    these = [
                        r
                        for r in bounds
                        if r["policy"] == "separate"
                        and int(r["station"]) == k + 1
                        and int(r["width_h"]) == w
                    ]
                    (row,) = these
                    values = [
                        bow.compare(tracks[k + 1], 19 * D + t1 * Q, 21 * D + t2 * Q, w * H)[7]
                        for t1, t2 in cuts
                    ]
                    lo, hi = min(values), max(values)
                    if len(values) != int(row["distinct"]) or abs(hi - float(row["max_D"])) > 1e-9:
                        raise ValueError("wrong extrema")
                    xx = x + (k - 1) * 10
                    line(xx, sy(lo), xx, sy(hi), color, 3)
                    for value in (lo, hi):
                        point(xx, sy(value), k, color)
            text((xmin + xmax) / 2, bot + 49, "每侧窗宽（h）", 16, anchor="middle")
    line(25, 412, 1145, 412)
    text(25, 440, "A、B  同一曲线各时差共用样本，误差越小越接近论文图 6b。", 16, muted)
    text(607, 440, "C  每站有 83 种取样，竖线连接最小值和最大值。", 16, muted)
    lines.append("</g></svg>")
    (folder / "timing.svg").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inputs", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    files, png = bow.get_inputs(args.inputs, False)
    gps, _ = compare.load(args.inputs / "all.zip")
    out = args.out
    bow.write_table(out, "registration", best_rows(out))
    for name, rows in (
        ("rainbins", rain_profiles(files, png)),
        ("swap", mismatches(files, gps, png)),
    ):
        items = list(rows)
        bow.write_table(out, name, items)
        pos = 6
        key_length = 2 if name == "rainbins" else 3
        for key, group in groupby(items[1:], lambda row, n=key_length: row[:n]):
            best = sorted(group, key=lambda row: row[pos])
            print(key, "best", best[0][2:5], f"RMSE {best[0][pos]:.5f}")

    chart(out, files)


if __name__ == "__main__":
    main()
