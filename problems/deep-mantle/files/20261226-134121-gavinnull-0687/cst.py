"""Independent parser for cst-coef.dat (Koelemeijer et al.)."""
import sys
from fractions import Fraction as Fr
from statistics import median

STONELEY = [(1, 11), (1, 12), (1, 13), (1, 14), (2, 15), (2, 16), (2, 17), (2, 25), (3, 26)]


def parse(path):
    lines = [l.split() for l in open(path) if l.strip()]
    modes, cur = {}, None
    for tok in lines:
        try:
            vals = [Fr(t) for t in tok]
        except ValueError:
            continue
        if len(tok) == 2 and all(t.lstrip('-').isdigit() for t in tok):
            cur = (int(tok[0]), int(tok[1]))
            modes[cur] = []
            pend = None
            continue
        if cur is None:
            continue
        modes[cur].append(vals)
    out = {}
    for k, rows in modes.items():
        d = {}
        assert len(rows) % 2 == 0, k
        for i in range(0, len(rows), 2):
            c, e = rows[i], rows[i + 1]
            s = (len(c) - 1) // 2
            assert len(c) == 2 * s + 1 == len(e), (k, i)
            d[s] = (c, e)
        out[k] = d
    return out


if __name__ == "__main__":
    m = parse(sys.argv[1])
    tot = deg2 = 0
    E, E2 = [], []
    for k in STONELEY:
        d = m[k]
        ss = sorted(d)
        n = sum(2 * s + 1 for s in ss)
        tot += n
        deg2 += 5
        for s in ss:
            E += d[s][1]
        E2 += d[2][1]
        print(f"{k[0]}S{k[1]} degrees {ss} ncomp {n}")
    print("total", tot, "deg2", deg2)
    f = lambda L: (float(min(L)), float(median(L)), float(max(L)))
    print("err min/med/max all", f(E), "deg2", f(E2))
    print("2S16 deg2 c", [float(x) for x in m[(2, 16)][2][0]], "e", [float(x) for x in m[(2, 16)][2][1]])
