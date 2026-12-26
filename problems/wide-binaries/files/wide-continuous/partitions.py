"""Recheck optimization output, construct a reversal and try all old-bin mergers.
Run python partitions.py WORK_DIRECTORY. dainuofei, CC BY 4.0.
"""

import csv
import itertools
import subprocess
import sys
from collections import defaultdict
from decimal import Decimal
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

SCALE = 10**9
NQ, NF, NS, TARGET = 440634, 285715, 6535, 8305
EDGES = [0, 1000, 2000, 5000, 10000, 20000, 30000, 50000, 100000, 200000, float("inf")]


def check(ok, why):
    if not ok:
        raise ValueError(why)


def write(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as fp:
        w = csv.writer(fp, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def tiny(path):
    """Enumerate all partitions of short strings, including tied locations."""
    lines = [
        "FS,U,F,US,F,F,F",
        "F,F,F,F,F",
        "UU,F,S,S,F,S,F,F,S,F",
        "U,FSU,UF,FFF,SS",
        "FF,F,U,U,S,U,S,FF,F,US,F,S",
        "SFU,SFU,SFU,SFU,SFU",
    ]
    p = path / "small.txt"
    p.write_text("\n".join(lines) + "\n", encoding="ascii")
    got = subprocess.check_output(
        [str(path.resolve() / "refine"), str(p), "1", "2", "3", "4", "5"], text=True
    )
    for row in got.splitlines():
        k, i, answer, *ends = map(int, row.split())
        x = lines[i].split(",")
        opt = -1
        for flags in itertools.product((False, True), repeat=len(x) - 1):
            start = value = 0
            for j, cut in enumerate(flags + (True,), 1):
                if not cut:
                    continue
                group = "".join(x[start:j])
                f = group.count("F")
                if f < k:
                    break
                value += (SCALE * group.count("U") * group.count("S")) // f
                start = j
            else:
                opt = max(opt, value)
        check(opt == answer and ends[-1] == len(x), "small brute force")
    check(len(got.splitlines()) == 30, "small case count")
    print("30 brute-force partition checks passed")


def samples(path):
    rows = np.load(path / "rows.npy", allow_pickle=False)
    main = rows["shift"] == 0
    f = rows["level"] >= 4
    take = (main & (rows["level"] >= 3)) | f
    s = rows["s"][take]
    labels = np.where(main[take], np.where(f[take], b"F", b"U"), b"S")
    raw = (path / "order.txt").read_text(encoding="ascii").splitlines()
    edges = np.searchsorted(s, EDGES)
    check(len(raw) == 10 and np.all(np.diff(s) > 0), "input layout")
    for row, i, j in zip(raw, edges[:-1], edges[1:], strict=True):
        check(row.replace(",", "").encode("ascii") == labels[i:j].tobytes(), "order check")
    f, u, r = (np.r_[0, np.cumsum(labels == z)] for z in (b"F", b"U", b"S"))
    check((f[-1], u[-1], r[-1]) == (NF, NQ - NF, NS), "counts")
    return rows, s, edges, (f, u, r)


def compact_samples(path):
    raw = (path / "order.txt").read_text(encoding="ascii").splitlines()
    groups = [x.replace(",", "") for x in raw]
    labels = np.frombuffer("".join(groups).encode("ascii"), dtype="S1")
    edges = np.r_[0, np.cumsum(list(map(len, groups)))]
    f, u, r = (np.r_[0, np.cumsum(labels == z)] for z in (b"F", b"U", b"S"))
    check(len(groups) == 10 and (f[-1], u[-1], r[-1]) == (NF, NQ - NF, NS), "compact counts")
    return None, None, edges, (f, u, r)


def coarsen(path, indices, prefix):
    data = []
    for mask in range(512):
        cuts = [EDGES[z] for z in range(1, 10) if mask & (1 << (z - 1))]
        pos = [indices[z] for z in range(11) if EDGES[z] in [0, *cuts, float("inf")]]
        total = Q()
        for i, j in itertools.pairwise(pos):
            f, u, s = [int(v[j] - v[i]) for v in prefix]
            total += Q(s * (u + f), f)
        sign = (total > TARGET) - (total < TARGET)
        data.append(
            (mask, " ".join(map(str, cuts)), len(pos) - 1, sign, format(float(total / NQ), ".14g"))
        )
    write(path / "mergers.csv", ["mask", "cuts_au", "bins", "sign", "ratio"], data)
    print("Mergers: below, equal, above", *(sum(r[3] == k for r in data) for k in (-1, 0, 1)))
    print("Two bins:", [(r[1], r[-1]) for r in data if r[2] == 2])


def witness(path, rows, s, edges, prefix, groups):
    # Consecutive S=0 cells in the same old bin can be merged losslessly.
    end = [0]
    for b, cuts in enumerate(groups):
        for i, j in itertools.pairwise(cuts):
            if end[-1] > edges[b] and prefix[2][j] == prefix[2][end[-2]]:
                end[-1] = j
            else:
                end.append(j)
    if rows is None:
        # Match the numerical columns of the published witness by ranks alone.
        f, u, r = [np.diff(a[end]) for a in prefix]
        with Path(__file__).with_name("counterexample.csv").open(encoding="ascii") as fp:
            table = list(csv.DictReader(fp))
        for label, values in [("Q_main", f + u), ("F_main", f), ("F_shift", r)]:
            check(np.array_equal([int(row[label]) for row in table], values), "compact reversal")
        check(sum(int(row["Q_shift"]) for row in table) == TARGET, "shift control")
        return sum(Q(int(x) * int(y), int(z)) for x, y, z in zip(f + u, r, f, strict=True))
    original = dict(zip(edges.tolist(), EDGES))
    bounds = [original.get(j) if j in original else float((s[j - 1] + s[j]) / 2) for j in end]
    allcuts = np.searchsorted(rows["s"], bounds)

    def count(mask):
        return np.diff(np.r_[0, np.cumsum(mask)][allcuts])

    q = rows["level"] >= 3
    later = rows["level"] >= 4
    m = rows["shift"] == 0
    qm, qs, fm, fs = [count(z) for z in (q & m, q & ~m, later & m, later & ~m)]
    check([sum(v) for v in (qm, qs, fm, fs)] == [NQ, TARGET, NF, NS] and min(fm) == 8, "witness")
    check(np.array_equal(np.searchsorted(s, bounds), end), "cut convention")
    score = sum(Q(int(a) * int(b), int(c)) for a, b, c in zip(qm, fs, fm, strict=True))
    check(score > TARGET, "witness sign")
    exact = [str(Decimal.from_float(float(z))) if np.isfinite(z) else "inf" for z in bounds]
    write(
        path / "counterexample.csv",
        ["lower_au", "upper_au", "Q_main", "Q_shift", "F_main", "F_shift"],
        zip(exact[:-1], exact[1:], qm, qs, fm, fs, strict=True),
    )
    print("Reversal compressed to", len(qm), "bins, equivalent count", float(score))
    return score


def refinements(path, rows, s, edges, prefix):
    paths = defaultdict(list)
    totals = defaultdict(int)
    for line in (path / "refinements.txt").read_text(encoding="ascii").splitlines():
        k, b, cost, *ends = map(int, line.split())
        cuts = edges[b] + np.array([0, *ends])
        check(b == len(paths[k]) and cuts[-1] == edges[b + 1] and np.min(np.diff(cuts)) > 0, "path")
        f, u, r = (np.diff(v[cuts]) for v in prefix)
        check(min(f) >= k and int(np.sum(SCALE * u * r // f)) == cost, "objective")
        totals[k] += cost
        paths[k].append(cuts.tolist())
    out = []
    for k, groups in sorted(paths.items()):
        check(len(groups) == 10, "coverage")
        lo = NS * SCALE + totals[k]
        hi = lo + NS  # each term with positive fractional part uses at least one S
        check(
            (k < 9 and lo > TARGET * SCALE) or (k >= 9 and hi < TARGET * SCALE),
            "refinement threshold",
        )
        if k == 8:
            score = witness(path, rows, s, edges, prefix, groups)
            check(lo <= score * SCALE < hi, "rounded optimum")
        out.append(
            (k, lo, hi, format(lo / (SCALE * NQ), ".13g"), format(hi / (SCALE * NQ), ".13g"))
        )
    check(8 in paths and 9 in paths, "adjacent minima")
    write(
        path / "maxima.csv",
        ["k", "lower_ticks", "upper_ticks", "ratio_low_approx", "ratio_high_approx"],
        out,
    )


def single(path, s, prefix):
    data = np.loadtxt(path / "single.txt", dtype=np.int64)
    runs = []
    for k in (8, 9, 16):
        _, i, bonus = data[data[:, 0] == k].T
        valid = np.flatnonzero((prefix[0] >= k) & (prefix[0] <= NF - k))
        check(np.array_equal(i, valid), "single-cut coverage")
        score = bonus + NS * SCALE
        good = score + NS < TARGET * SCALE
        check(np.all(good | (score > TARGET * SCALE)), "indeterminate")
        print(
            "Single cut",
            k,
            len(i),
            int(sum(good)),
            "min/max equivalent counts (rounded down)",
            score.min() / SCALE,
            score.max() / SCALE,
            "closest lower tick distance",
            min(abs(score - TARGET * SCALE)),
        )
        splits = np.r_[0, 1 + np.flatnonzero(good[1:] != good[:-1]), len(i)]
        for start, stop in itertools.pairwise(splits):
            low, high = i[start], i[stop - 1]
            runs.append(
                (
                    k,
                    int(good[start]),
                    low,
                    high,
                    str(Decimal.from_float(float(s[low - 1]))) if s is not None else "",
                    str(Decimal.from_float(float(s[high]))) if s is not None else "",
                    score[start:stop].min(),
                    score[start:stop].max() + NS,
                )
            )
        if k == 9 and s is not None:
            for t in EDGES[1:-1]:
                j = np.searchsorted(i, np.searchsorted(s, t))
                print("at", t, "au", score[j] / SCALE)
    write(
        path / ("one_cut.csv" if s is not None else "one_cut_ranks.csv"),
        [
            "k",
            "always_lower",
            "first_prefix",
            "last_prefix",
            "lower_au_open",
            "upper_au_closed",
            "min_lower_ticks",
            "max_upper_ticks",
        ],
        runs,
    )


if __name__ == "__main__":
    root = Path(sys.argv[1])
    tiny(root)
    rows, s, indices, prefix = (
        compact_samples(root) if "--compact" in sys.argv[2:] else samples(root)
    )
    coarsen(root, indices, prefix)
    refinements(root, rows, s, indices, prefix)
    single(root, s, prefix)
