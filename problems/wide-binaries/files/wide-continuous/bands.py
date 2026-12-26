"""Integer enclosures of whole bandwidth ranges. Uses prepare.py output.
No fitted log or exponential values enter an inequality. dainuofei, CC BY 4.0.
"""

import csv
import itertools
import sys
from bisect import bisect_left
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

import numpy as np

N = 10000  # log10 cells per dex
B = 10**18
V = 10**24
TARGET = 8305 - 6535


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def grid_edges():
    # Guess one root, then certify by raising both endpoints to an integer power.
    with localcontext() as env:
        env.prec = 50
        p = int(V * Decimal(10) ** (Decimal(1) / N))
    require(p**N <= 10 * V**N < (p + 1) ** N, "grid ratio")
    low = high = 10 * V
    # Edge j in [low/V, high/V]. Start at 10 au. End at 10^5.4 au.
    for _ in range(44001):
        yield Q(low, V), Q(high, V)
        low = (low * p) // V
        high = (high * (p + 1) + V - 1) // V


def discretize(rows, path):
    m = rows["shift"] == 0
    f = rows["level"] >= 4
    r = rows[(m & (rows["level"] >= 3)) | f]
    s = r["s"].tolist()
    require(all(x < y for x, y in itertools.pairwise(s)), "expected distinct, sorted centers")
    # Python compares a finite float to a Fraction using the exact binary value.
    cuts = []
    for low, high in grid_edges():
        i = bisect_left(s, low)
        require(i == bisect_left(s, high), "ambiguous edge")
        cuts.append(i)
    require(cuts[0] == 0 and cuts[-1] == len(s), "axis extent")
    f = r["level"] >= 4
    m = r["shift"] == 0

    def histogram(mask):
        total = np.r_[0, np.cumsum(mask, dtype=np.int64)]
        return np.diff(total[cuts]).tolist() + [0]

    F, U, S = map(histogram, (m & f, m & ~f, ~m))
    require([sum(a) for a in (F, U, S)] == [285715, 154919, 6535], "counts")
    # No F or S left of the integration window. Keep all U in the recurrences.
    start = next(i for i in range(len(F)) if F[i] + S[i] > 0)
    require(sum(U[:start]) == 27, "left centers")
    print("Grid exact, start index, number of U before it:", start, sum(U[:start]), flush=True)
    narrow(r["s"][m & f].tolist(), r["s"][m & ~f].tolist(), r["s"][~m].tolist())
    # Keep within-cell order as well as cell counts. No catalog row values needed.
    bins = np.searchsorted(
        [1000, 2000, 5000, 10000, 20000, 30000, 50000, 100000, 200000], r["s"], side="right"
    )
    seq = np.where(m, np.where(f, b"F", b"U"), b"S").tobytes().decode("ascii")
    with (path / "sample.tsv").open("w", encoding="ascii", newline="") as dest:
        dest.write("cell\tbin\torder\n")
        for i, (j, k) in enumerate(itertools.pairwise(cuts)):
            if k == j:
                continue
            for b, group in itertools.groupby(range(j, k), key=bins.__getitem__):
                ids = list(group)
                dest.write(f"{i}\t{b}\t{seq[ids[0] : ids[-1] + 1]}\n")
    return F, U, S, start


def compact(path):
    source = Path(__file__).resolve().parent
    path.mkdir(parents=True, exist_ok=True)
    bins = [[] for _ in range(10)]
    F, U, S = counts = tuple([0] * 44001 for _ in range(3))
    prev = (-1, -1)
    with (source / "sample.tsv").open(encoding="ascii") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            i, b, seq = int(r["cell"]), int(r["bin"]), r["order"]
            require(prev < (i, b) and b >= prev[1] and 0 <= b < 10 and 0 <= i < 44000, "cell order")
            require(len(seq) > 0 and set(seq) <= set("FUS"), "letters")
            bins[b].append(seq)
            for group, label in zip(counts, "FUS", strict=True):
                group[i] += seq.count(label)
            prev = i, b
    require([sum(z) for z in counts] == [285715, 154919, 6535], "compact totals")
    with (path / "order.txt").open("w", encoding="ascii") as fp:
        for pieces in bins:
            fp.write(",".join("".join(pieces)) + "\n")
    start = next(i for i in range(len(F)) if F[i] + S[i] > 0)
    require(sum(U[:start]) == 27, "left centers")
    # This small interval includes consecutive Q main rows covering the example.
    with (source / "local.csv").open(encoding="ascii") as f:
        local = list(csv.DictReader(f))
    ranks = [int(z["rank_Qmain_or_Fshift"]) for z in local if z["group"] != "S"]
    require(ranks == list(range(435187, 435191)), "example neighbors")
    narrow(*([float(z["sep_AU"]) for z in local if z["group"] == label] for label in "FUS"))
    return F, U, S, start


def narrow(f, u, s):
    # At this S, the nearest F is on the left. This particular U suffices.
    center, left, removed = [
        Q.from_float(a[bisect_left(a, x)])
        for a, x in [(s, 131531.18), (f, 131484.25), (u, 131525.72)]
    ]
    j = bisect_left(f, center)
    require(Q.from_float(f[j - 1]) == left < removed < center, "narrow order")
    require(center * center < left * Q.from_float(f[j]), "nearest F on log axis")
    # log(10)<2.31, log(removed/left)>1-left/removed
    require(sum(Q(231, 100) ** k / factorial(k) for k in range(16)) > 10, "log(10)")
    require((1 - left / removed) / Q(231, 100) > Q(13, 100000), "gap")
    # h <= 0.000005 implies gap/h - 3 > 23.
    require(sum(Q(23) ** k / factorial(k) for k in range(40)) > TARGET * 285715, "lower bound")
    print("Narrow case certified at", *[float(z) for z in (center, left, removed)], flush=True)


def decay(t, up):
    x = t / N
    require(0 < x <= Q(1, 100), "decay domain")
    # Alternating expansion of exp(-x); truncate after 8 (upper) or 9 (lower).
    v = V * sum((-x) ** j / factorial(j) for j in range(9 if up else 10))
    return -(-v // 1) if up else v // 1


def profile(counts, alpha, up):
    # Return integer lower/upper bounds on B*sum exp(-t*distance).
    add = V - 1 if up else 0
    out = []
    p = 0
    for n in counts:
        p = n * B + (alpha * p + add) // V
        out.append(p)
    p = 0
    for i in range(len(out) - 1, -1, -1):
        out[i] += p
        p = (alpha * (p + counts[i] * B) + add) // V
    return out


def enclosure(data, a, b, up):
    # One side of the bound for EVERY inverse bandwidth a<=t<=b.
    F, U, S, L = data
    outside = sum(U[:L])
    ca = decay(a, True)
    cb = decay(b, False)
    require(0 < cb <= ca <= V, "decay endpoints")
    c = Q(V, cb)
    ff = profile(F, cb if up else ca, not up)
    uu = profile(U, ca if up else cb, up)
    ss = profile(S, ca if up else cb, up)
    require(min(ff[L:]) > 0, "denominator")
    if up:
        # U(t) S(t)/F(t) at any point in cell i is <= c^3 times
        # the grid product, where the three profiles use a,a,b respectively.
        total = sum((ss[i] * uu[i] + ff[i] - 1) // ff[i] for i in range(L, len(ff) - 1))
        bulk = c**3 * b * total / (2 * N * B)
        left = c**2 * Q(ss[L], ff[L]) * (outside + c * Q(uu[L], 2 * B))
        right = c**3 * Q(ss[-1] * uu[-1], 2 * B * ff[-1])
    else:
        total = sum(ss[i] * uu[i] // ff[i] for i in range(L, len(ff) - 1))
        bulk = a * total / (2 * N * B * c**3)
        left = Q(ss[L] * uu[L], 2 * B * ff[L]) / c**3
        right = Q(ss[-1] * uu[-1], 2 * B * ff[-1]) / c**3
    return bulk + left + right


def cover(data, a, b, up, rows, depth=0):
    z = enclosure(data, a, b, up)
    if z < TARGET if up else z > TARGET:
        ticks = -(-z * 10**6 // 1) if up else z * 10**6 // 1
        require((ticks < TARGET * 10**6 if up else ticks > TARGET * 10**6), "decimal rounding")
        rows.append([str(a), str(b), "upper" if up else "lower", ticks])
        return
    require(depth < 28, "interval not resolved")
    mid = (a + b) / 2
    cover(data, a, mid, up, rows, depth + 1)
    cover(data, mid, b, up, rows, depth + 1)


def moment(counts, alpha, up):
    # Integer bounds on both B*profile and B*N*distance-weighted profile.
    add = V - 1 if up else 0
    p = r = 0
    wave = []
    first = []
    for n in counts:
        r = (alpha * (r + p) + add) // V
        p = n * B + (alpha * p + add) // V
        wave.append(p)
        first.append(r)
    p = r = 0
    for i in range(len(counts) - 1, -1, -1):
        wave[i] += p
        first[i] += r
        p += counts[i] * B
        r = (alpha * (r + p) + add) // V
        p = (alpha * p + add) // V
    require(wave == profile(counts, alpha, up), "profile consistency")
    return wave, first


def derivative(data, a, b):
    # Full integration range now starts at 10 au, well below the smallest U.
    # The tails are precisely half the product ratio at the two endpoints.
    l = decay(b, False)
    h = decay(a, True)
    c = Q(V, l)
    (fl, _), (ul, u1), (sl, s1) = [moment(z, l, False) for z in data[:3]]
    (fh, f1), (uh, _), (sh, _) = [moment(z, h, True) for z in data[:3]]
    require(min(fl) > 0, "derivative denominator")
    direct = pos = neg = 0
    edge_pos = edge_neg = 0
    for i in range(len(fl)):
        # Before applying powers of c, bound the positive term from F'
        # and the magnitude of both negative terms from U' and S'.
        x = (uh[i] * sh[i] * (f1[i] + fh[i]) + fl[i] ** 2 - 1) // fl[i] ** 2
        y = (sl[i] * max(0, u1[i] - uh[i]) + ul[i] * max(0, s1[i] - sh[i])) // fh[i]
        if i == 0 or i == len(fl) - 1:
            edge_pos += x
            edge_neg += y
        if i < len(fl) - 1:
            direct += (uh[i] * sh[i] + fl[i] - 1) // fl[i]
            pos += x
            neg += y
    bulk = (c**3 * direct + (b * c**5 * pos - a * neg / c**3) / N) / (2 * N * B)
    tails = (c**5 * edge_pos - edge_neg / c**3) / (2 * N * B)
    return bulk + tails


def main(path):
    data = (
        compact(path)
        if "--compact" in sys.argv[2:]
        else discretize(np.load(path / "rows.npy", allow_pickle=False), path)
    )
    # t<=0.1. All centers fit in a 4.4 dex interval. Triangle inequality.
    require(Q(154919 * 6535, 285715) * (1 - Q(44, 100)) > TARGET, "very broad case")
    # With the entire axis of centers included in the bulk, no U is left of it.
    full = (*data[:3], 0)
    for h in [Q("0.7000"), Q("0.7008")]:
        low, high = [enclosure(full, 1 / h, 1 / h, z) for z in (False, True)]
        require(high < Q("1769.89") if h == Q("0.7") else low > Q("1770.06"), "root bracket")
        print("h", h, "extra count range (approx.)", float(low), float(high), flush=True)
    slope = derivative(data, Q(100, 71), Q(100, 69))
    print("d extra/dt upper, rounded up to integer:", -(-slope // 1), flush=True)
    require(slope < -500, "monotonicity in the transition band")
    out = []
    for a, b, up in [(Q(1, 10), Q(100, 71), False), (Q(100, 69), Q(100), True)]:
        group = []
        cover(data, a, b, up, group)
        require(
            Q(group[0][0]) == a
            and Q(group[-1][1]) == b
            and all(x[1] == y[0] for x, y in itertools.pairwise(group)),
            "coverage",
        )
        extreme = (max if up else min)(row[3] for row in group)
        print(
            "t", a, b, len(group), "upper" if up else "lower", extreme, "micro-counts", flush=True
        )
        out += group
    with (path / "bands.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["inverse_h_left", "inverse_h_right", "side", "extra_in_millionths"])
        w.writerows(out)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
