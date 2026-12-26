"""Dense 21^4 grid over the 4-parameter box (and the widened charge range) for G(n); vectorized.
usage: grid.py frames.xyz   (50 fixed frames; the lower limits 0.513802/0.513801 matter for n != 200 only,
the 52-frame n=200 check at those limits is in extra.py)
"""
import sys
import numpy as np
import fixed

fr = [fixed.Frame(l, m) for l, m in fixed.frames(sys.argv[1])]
by = {}
for f in fr:
    by.setdefault(f.n, []).append(f)
N = 21
for qlo in (0.52, 0.51877065, 0.51877064, 0.513802, 0.513801):
    lo, hi = fixed.LO.copy(), fixed.HI.copy()
    lo[0] = qlo
    q, d, s, e = [np.linspace(lo[k], hi[k], N) for k in range(4)]
    Q2 = (q ** 2)[:, None, None, None]
    E4 = e[None, None, None, :]
    S = s[None, None, :, None]
    out = []
    for n, g in sorted(by.items()):
        best = {True: None, False: None}
        for f in g:
            Vd = np.array([f.V(x) for x in d])[None, :, None, None]
            E = 4 * E4 * (S ** 12 * f.P - S ** 6 * f.S) + Q2 * Vd
            b = best[f.ice]
            best[f.ice] = E if b is None else np.minimum(b, E)
        G = best[True] - best[False]
        out.append(f"n={n}: G in [{G.min():+.6f}, {G.max():+.6f}]")
    print(f"q from {qlo}: " + "; ".join(out))
