"""All independent changes of +/- 1 ppm to the S separations.
Re-extract from prepared rows. Run python corridor.py WORK_DIRECTORY.
dainuofei, CC BY 4.0.
"""

import sys
from bisect import bisect_left
from pathlib import Path

import numpy as np

PPM = 10**6
UNIT = 1 << 60
EDGES = [0, 1000, 2000, 5000, 10000, 20000, 30000, 50000, 100000, 200000, 10**6]


def check(ok, why):
    if not ok:
        raise ValueError(why)


def exact(x):
    n, d = x.as_integer_ratio()
    check(UNIT % d == 0, "grid denominator")
    return n * (UNIT // d)


def emit(q, retained, s, left, right, fp):
    # Coordinates in units of 1/(2^60 * 10^6) au, strictly inside each old bin.
    q = [exact(x) * PPM for x in q]
    z = [exact(x) for x in s]
    low = [(PPM - 1) * x for x in z]
    high = [(PPM + 1) * x for x in z]
    l, r = left * UNIT * PPM, right * UNIT * PPM
    check(l < q[0] <= q[-1] < r and l < low[0] <= high[-1] < r, "old boundary crossed")
    jumps = sum(bisect_left(q, b) - bisect_left(q, a) for a, b in zip(low, high, strict=True))
    possible, stable = 0, 0
    pts = [l, *q, r]
    low = [l, *low, r]
    high = [l, *high, r]
    f = 0
    for m in range(len(q) + 1):
        if m:
            f += int(retained[m - 1])
        # Include all shift counts k whose rank bounds permit a cut.
        first = max(0, bisect_left(high, pts[m]) - 1)
        last = min(len(z), bisect_left(low, pts[m + 1]) - 1)
        for k in range(first, last + 1):
            if max(pts[m], low[k]) >= min(pts[m + 1], high[k + 1]):
                continue
            fixed = max(pts[m], high[k]) < min(pts[m + 1], low[k + 1])
            fp.write(f"{f} {m - f} {k} {int(fixed)}\n")
            possible += 1
            stable += fixed
    fp.write("-1 -1 -1 -1\n")
    return jumps, possible, stable


def main(path):
    data = np.load(path / "rows.npy", allow_pickle=False)
    m = data["shift"] == 0
    q = data[m & (data["level"] >= 3)]
    s = data["s"][~m & (data["level"] >= 4)]
    x, y = np.searchsorted(q["s"], EDGES), np.searchsorted(s, EDGES)
    check(x[-1] == 440634 and y[-1] == 6535, "complete samples")
    c = 648000 / (206265 * np.pi)
    a = np.searchsorted(q["s"], s)
    b = np.searchsorted(q["s"], c * s)
    print("nominal conversion moves across", int((a - b).sum()), "candidate pairs")
    out = []
    with (path / "states.txt").open("w", encoding="ascii") as fp:
        for i in range(10):
            rows = q[x[i] : x[i + 1]]
            out.append(
                emit(
                    rows["s"].tolist(),
                    rows["level"] >= 4,
                    s[y[i] : y[i + 1]].tolist(),
                    EDGES[i],
                    EDGES[i + 1],
                    fp,
                )
            )
    print("potential swaps, possible prefixes, stable prefixes", np.sum(out, axis=0))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
