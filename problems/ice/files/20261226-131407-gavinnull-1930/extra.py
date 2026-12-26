"""Relaxed-geometry part: G from relax.py outputs, 52-frame critical charge (n=200 only), uniform O-framework
expansion controls. All relaxed endpoints are written to endpoints.xyz by geom.py.
usage: extra.py frames.xyz r0.52.json r0.518.json ... (each JSON from relax.py, TIP4P/Ice d, sigma, eps)
"""
import sys, json
import numpy as np
from scipy.optimize import brentq
import fixed, water

fr = [fixed.Frame(l, m) for l, m in fixed.frames(sys.argv[1])]
g200 = [f for f in fr if f.n == 200]
T = fixed.TICE
r518 = None
print("# full rigid-body relaxation of the 7 n=200 frames, TIP4P/Ice d, sigma, eps")
for js in sys.argv[2:]:
    data = json.load(open(js))
    rows = data["rows"]
    ice = min((r for r in rows if r["core"] >= water.CORE), key=lambda r: r["relaxed"])
    un = min((r for r in rows if r["core"] < water.CORE), key=lambda r: r["relaxed"])
    spread = max(max(r["relaxed"] for r in rows if (r["core"] >= water.CORE) == c) - min(r["relaxed"] for r in rows if (r["core"] >= water.CORE) == c) for c in (True, False))
    fixedG = fixed.gap(g200, (data["q"],) + T[1:])[0]
    print(f"q={data['q']}: fixed G={fixedG:+.5f}  relaxed G={ice['relaxed'] - un['relaxed']:+.6f}  (ice {ice['relaxed']:.6f} core {ice['core']}, "
          f"no ice {un['relaxed']:.6f}; within-class spread {spread:.1e}; max grad {max(r['maxgrad'] for r in rows):.1e}; cores after relax {sorted(set(r['core'] for r in rows))})")
    if abs(data["q"] - 0.518) < 1e-12:
        r518 = (un, ice)
if r518:
    extra = [fixed.Frame("R:" + ("i" if r["core"] >= water.CORE else "u"), r["xyz"]) for r in r518]
    g52 = g200 + extra
    corner = lambda q: (q,) + tuple(fixed.HI[1:])
    print("\n# 50 + 2 frames (q=0.518 endpoints added, then fixed)")
    ext, p = fixed.extreme(g52, fixed.LO, fixed.HI, -1)
    print(f"box max G_200 = {ext:+.4f} at {[round(float(x), 6) for x in p]}")
    print(f"corner root q* = {brentq(lambda q: fixed.gap(g52, corner(q))[0], 0.505, 0.518, xtol=1e-14):.10f}")
    G, a, b = fixed.gap(g52, (0.5138,) + T[1:])
    print(f"fixed G at q=0.5138, TIP4P/Ice: {G:+.5f} ({a.lab}|{b.lab})")
    for q in (0.513802, 0.513801):
        lo = fixed.LO.copy(); lo[0] = q
        print(f"q >= {q}: max G_200 over box = {fixed.extreme(g52, lo, fixed.HI, -1)[0]:+.2e}")
print("\n# uniform expansion of the O framework about its centroid, H follow their O; q=0.518, TIP4P/Ice d, sigma, eps")
for k in (1.003, 1.004, 1.025):
    gs = []
    for f in g200:
        sh = (f.O - f.O.mean(0)) * (k - 1)
        h = fixed.Frame(f.lab, [[(f.O[i] + sh[i]).tolist(), (f.H[i, 0] + sh[i]).tolist(), (f.H[i, 1] + sh[i]).tolist()] for i in range(f.n)])
        gs.append(h)
    p = (0.518,) + T[1:]
    G, a, b = fixed.gap(gs, p)
    pa, pb = a.parts(p), b.parts(p)
    print(f"x{k}: G={G:+.4f}  repulsion {pa[0] - pb[0]:+.3f} dispersion {pa[1] - pb[1]:+.3f} electrostatic {pa[2] - pb[2]:+.3f}  cores {a.core}/{b.core}")
