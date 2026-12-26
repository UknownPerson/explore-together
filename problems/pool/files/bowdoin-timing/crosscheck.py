"""Optional numerical check with NumPy, no use of the main regression routines.
Derived work on Sugiyama et al. V1, doi:10.17632/nd39zk6fhh.1. CC BY 4.0, dainuofei.
"""

import argparse
import csv
from datetime import datetime
from hashlib import sha256
from itertools import product
from math import ceil, cos, radians, sin
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from bow import HASHES, ROOT
from compare import PINS17


def read_archive(path):
    def stamp(t):
        return t.day * 86400 + t.hour * 3600 + t.minute * 60 + t.second + t.microsecond / 1e6

    gps = {}
    with ZipFile(path) as z:

        def lines(name, digest):
            buf = z.read(ROOT + name)
            if sha256(buf).hexdigest() != digest:
                raise ValueError(name)
            return buf.decode("ascii").splitlines()

        for yr, i in product((2014, 2017), (1, 2, 3)):
            name = f"GPS/{yr}/B{yr % 100}0{i}_15min.dat"
            pin = HASHES[name] if yr == 2014 else PINS17[i - 1]
            values = []
            for row in lines(name, pin):
                d, h, lat, lon, *_ = row.split()
                t = stamp(datetime.strptime(d + " " + h, "%Y/%m/%d %H:%M:%S.%f"))
                values.append(
                    (
                        t,
                        float(lat),
                        float(lon),
                        int(lat.replace(".", "")),
                        int(lon.replace(".", "")),
                    )
                )
            gps[yr, i] = np.array(values)  # integer nanodegrees fit exactly in float64
        name = "AWS/bowdoin_aws_2014.dat"
        rain = {
            stamp(datetime.strptime(r[0], "%Y/%m/%d %H:%M:%S")) / 60: float(r[8])
            for r in csv.reader(lines(name, HASHES[name]))
        }
    return gps, rain


def fit(data, start, width, scale=None):
    q = data[(data[:, 0] >= start) & (data[:, 0] < start + width * 3600)]
    if len(q) != 4 * width:
        return None
    if scale is None:
        scale = np.radians([6371000, 6371000 * cos(radians(q[0, 1]))])
    time = (q[:, 0] - start) / 86400
    design = np.column_stack([time, np.ones(len(q))])
    # Same solve for four responses. Only the order of centring and converting
    # to fractional degrees differs between the two coordinate pairs.
    shifted = q[:, 1:] - q[0, 1:]
    shifted[:, 2:] *= 1e-9
    slopes = np.linalg.lstsq(design, shifted * np.tile(scale, 2), rcond=None)[0][0]
    return np.linalg.norm(slopes.reshape(2, 2), axis=1)


def peak_pairs(weather):
    pairs = set()
    for phase in range(-30, 30, 5):
        choices = []
        for day in (19, 21):
            starts = range(day * 1440 + phase, (day + 1) * 1440 + phase, 60)
            _, mid = max(
                (sum(p for t, p in weather.items() if a <= t < a + 60), a + 30) for a in starts
            )
            # Sweep every minute, independently on each date.
            choices.append({ceil((mid + d) / 15) * 900 for d in range(90, 151)})
        pairs.update(product(*choices))
    return pairs


def check(gps, weather, folder):
    def table(name):
        with (folder / (name + ".csv")).open(newline="") as stream:
            return list(csv.DictReader(stream))

    errors = []
    for r in table("fits"):
        data = gps[int(r["year"]), int(r["station"])]
        t = int(r["day"]) * 86400 + int(r["hour"]) * 3600 + int(r["shift_s"])
        w = int(r["width_h"])
        a, b = [fit(data, u, w) for u in (t - w * 3600, t)]
        for value, col in (
            (a, "pre"),
            (b, "post"),
            (b - a if b is not None and a is not None else None, "increment"),
        ):
            if bool(r[col]) != (value is not None):
                raise ValueError("coverage " + str(r))
            if value is not None:
                errors.append(abs(value - float(r[col])))
    worst = np.max(errors, axis=0)
    print("original windows:", len(errors), "max errors [degrees, nanodegrees]", worst)
    if len(errors) != 428 or max(worst) >= 1e-8:
        raise ValueError("window check")
    pairs = peak_pairs(weather)
    if len(pairs) != 83:
        raise ValueError("peak count")
    checks = []
    for r in table("envelopes"):
        if r["policy"] != "separate":
            continue
        i, w = int(r["station"]), int(r["width_h"])
        z = gps[2014, i].copy()
        z[:, 0] = np.rint(z[:, 0])
        z = np.unique(z, axis=0)
        phi = radians(np.mean(z[:, 1]))
        f = 1 / 298.257223563
        e2 = f * (2 - f)
        g = 1 - e2 * sin(phi) ** 2
        scale = np.radians([6378137 * (1 - e2) / g**1.5, 6378137 * cos(phi) / g**0.5])
        diagnostics = []
        for t, u in sorted(pairs):
            a, b, c, d = [fit(z, start, w, scale) for start in (t - 3600 * w, t, u - 3600 * w, u)]
            diagnostics.append((c - a, (d - c) - (b - a)))
        base, delta = np.array(diagnostics).transpose(1, 0, 2)
        if np.any(np.sum((base <= 0) | (delta >= 0), axis=0) != int(r["exceptions"])):
            raise ValueError("ordering")
        for key, val in (("min_B", base.min(axis=0)), ("max_D", delta.max(axis=0))):
            error = abs(val - float(r[key]))
            checks.append(error)
            if error[0] > 1e-8:
                print("raw-degree cancellation", i, w, key, error)
    print("peak extrema:", len(checks), "max errors [degrees, nanodegrees]", np.max(checks, axis=0))
    if len(checks) != 36 or np.max(checks, axis=0)[1] >= 1e-8:
        raise ValueError("centred grid")
    for r in table("tail"):
        n, k = 48, int(r["missing"])
        design = np.column_stack([np.arange(n) / 96, np.ones(n)])
        unit_steps = np.maximum(np.arange(n) - n + k + 1, 0)
        coeff = np.linalg.lstsq(design, unit_steps, rcond=None)[0][0]
        if abs(coeff - float(r["C_per_day"])) > 1e-9:
            raise ValueError("tail coefficient")
    print("Both unit-step coefficients and all exception counts agree.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inputs", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    check(*read_archive(args.inputs / "all.zip"), args.out)
