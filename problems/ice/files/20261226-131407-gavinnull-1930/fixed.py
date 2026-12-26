"""Independent check of ice-charge-window: fixed frames, 4-parameter TIP4P box.
Uses water.py only for reading, rigid() and the CHILL+ ice core; energies are recomputed here with numpy.
E = 4 eps (sigma^12 P - sigma^6 S) + q^2 V(d),  P = sum R^-12, S = sum R^-6 (O-O), V = Coulomb with q_H = 1, q_M = -2.
"""
import sys, math
import numpy as np
from scipy.optimize import minimize, brentq
import water

K = 1389.3526
KB = 0.00831446262
TIP4P = (0.52, 0.15, (2510400 / 2552.24) ** (1 / 6), 2552.24 ** 2 / (4 * 2510400))
T2005 = (0.5564, 0.1546, 3.1589, 93.2 * KB)
TICE = (0.5897, 0.1577, 3.1668, 106.1 * KB)
MODELS = {"tip4p": TIP4P, "tip4p-2005": T2005, "tip4p-ice": TICE}
LO = np.array([min(m[i] for m in MODELS.values()) for i in range(4)])
HI = np.array([max(m[i] for m in MODELS.values()) for i in range(4)])


def frames(path):
    lines = open(path, encoding="utf-8").read().splitlines()
    labels = [lines[i + 1].split("label=")[1] for i in range(len(lines)) if lines[i].strip().isdigit()]
    for lab, (_, mols) in zip(labels, water.read(path)):
        yield lab, [water.rigid(m)[0] for m in mols]


class Frame:
    def __init__(self, lab, mols):
        self.lab, self.n = lab, len(mols)
        x = np.array(mols)  # (n,3,3) O,H,H
        self.O, self.H = x[:, 0], x[:, 1:]
        z = self.H.sum(1) - 2 * self.O
        self.z = z / np.linalg.norm(z, axis=1)[:, None]
        iu = np.triu_indices(self.n, 1)
        r2 = ((self.O[:, None] - self.O[None]) ** 2).sum(-1)[iu]
        self.P, self.S = (r2 ** -6).sum(), (r2 ** -3).sum()
        self.core = len(water.ice(mols)[1])
        self.ice = self.core >= water.CORE
        self._v = {}

    def V(self, d):
        """Chebyshev interpolant of Vexact on [0.10, 0.20] (checked against Vexact in main)."""
        if not self._v:
            nodes = 0.15 + 0.05 * np.cos(np.pi * (np.arange(24) + 0.5) / 24)
            self._v["c"] = np.polynomial.chebyshev.Chebyshev.fit(nodes, [self.Vexact(x) for x in nodes], 23, domain=[0.10, 0.20])
        return float(self._v["c"](d))

    def Vexact(self, d):
        M = self.O + d * self.z
        s = np.concatenate([self.H[:, 0], self.H[:, 1], M])
        c = np.concatenate([np.ones(self.n), np.ones(self.n), -2 * np.ones(self.n)])
        mol = np.tile(np.arange(self.n), 3)
        i, j = np.triu_indices(3 * self.n, 1)
        keep = mol[i] != mol[j]
        i, j = i[keep], j[keep]
        r = np.sqrt(((s[i] - s[j]) ** 2).sum(-1))
        return K * (c[i] * c[j] / r).sum()

    def parts(self, p):
        q, d, sg, ep = p
        return 4 * ep * sg ** 12 * self.P, -4 * ep * sg ** 6 * self.S, q * q * self.V(d)

    def E(self, p):
        return sum(self.parts(p))


def gap(group, p):
    ei = [(f.E(p), f) for f in group if f.ice]
    eu = [(f.E(p), f) for f in group if not f.ice]
    a, b = min(ei, key=lambda t: t[0]), min(eu, key=lambda t: t[0])
    return a[0] - b[0], a[1], b[1]


def extreme(group, lo, hi, sign, ng=7):
    """sign=+1: minimise G over the box; sign=-1: maximise G. Grid then Nelder-Mead polish (clipped)."""
    axes = [np.linspace(lo[k], hi[k], ng) for k in range(4)]
    best = []
    for q in axes[0]:
        for d in axes[1]:
            for s in axes[2]:
                for e in axes[3]:
                    p = (q, d, s, e)
                    best.append((sign * gap(group, p)[0], p))
    best.sort(key=lambda t: t[0])
    span = hi - lo
    span[span == 0] = 1

    def f(u):
        p = tuple(lo + np.clip(u, 0, 1) * (hi - lo))
        return sign * gap(group, p)[0]
    res = best[0]
    for v0, p0 in best[:3]:
        r = minimize(f, (np.array(p0) - lo) / span, method="Nelder-Mead", options={"xatol": 1e-9, "fatol": 1e-9, "maxiter": 3000})
        if r.fun < res[0]:
            res = (r.fun, tuple(lo + np.clip(r.x, 0, 1) * (hi - lo)))
    return sign * res[0], res[1]


def main():
    fr = [Frame(l, m) for l, m in frames(sys.argv[1])]
    print(f"frames {len(fr)}; box lo {LO.tolist()} hi {HI.tolist()}")
    by = {}
    for f in fr:
        by.setdefault(f.n, []).append(f)
    # sanity: energy against water.energy for one frame per model
    for lab in ("B:tip4p-n90", "B:tip4p-2005-n90-ice", "B:tip4p-ice-n123"):
        f = next(x for x in fr if x.lab == lab)
        m = lab[2:].rsplit("-n", 1)[0]
        mols = [[f.O[i].tolist(), f.H[i, 0].tolist(), f.H[i, 1].tolist()] for i in range(f.n)]
        print(f"sanity {lab}: numpy {f.E(MODELS[m]):.6f} water.py {water.energy(mols, m):.6f}")
    err = max(abs(f.V(d) - f.Vexact(d)) for f in fr[::7] for d in (0.15, 0.1523, 0.1546, 0.1577))
    print(f"max |Chebyshev V - exact V| over sampled frames and d: {err:.2e} kJ/mol per e^2")
    print("\n# frames: label n core ice")
    for f in fr:
        print(f"{f.lab} {f.n} {f.core} {int(f.ice)}")
    print("\n# G = min E(ice) - min E(no ice) at the three models, and box extremum (q in [0.52,0.5897])")
    for n, g in sorted(by.items()):
        row = []
        for m, p in MODELS.items():
            G, a, b = gap(g, p)
            row.append(f"{m} {G:+.3f} ({a.lab}|{b.lab})")
        G0 = gap(g, TIP4P)[0]
        sign = 1 if G0 > 0 else -1
        ext, p = extreme(g, LO, HI, sign)
        corners = [gap(g, tuple(LO[k] if (c >> k) & 1 == 0 else HI[k] for k in range(4)))[0] for c in range(16)]
        print(f"n={n} frames={len(g)}: " + "; ".join(row))
        print(f"   box {'min' if sign > 0 else 'max'} G = {ext:+.5f} at q,d,sigma,eps = {[round(float(x), 6) for x in p]}; corner range [{min(corners):+.3f}, {max(corners):+.3f}]")
    # 175 switch: TIP4P d,sigma,eps, q 0.52 -> 0.5897
    print("\n# n=175, TIP4P d/sigma/eps, q from 0.52 to 0.5897")
    for q in (0.52, 0.5897):
        G, a, b = gap(by[175], (q,) + TIP4P[1:])
        print(f"q={q}: G={G:+.3f} lowest ice {a.lab} lowest no-ice {b.lab}")
    # pair flips quoted in the record
    print("\n# single pairs")
    def pair(n, u, i, p):
        fu = next(f for f in by[n] if f.lab == u); fi = next(f for f in by[n] if f.lab == i)
        return fi.E(p) - fu.E(p)
    print("150 TIP4P-search pair, TIP4P:", f"{pair(150, 'B:tip4p-n150', 'B:tip4p-n150-ice', TIP4P):+.3f}",
          " q->0.5897:", f"{pair(150, 'B:tip4p-n150', 'B:tip4p-n150-ice', (0.5897,) + TIP4P[1:]):+.3f}")
    print("150 class minimum of the 4 tip4p frames at q=0.5897:",
          f"{gap([f for f in by[150] if f.lab in ('B:tip4p-n150', 'B:tip4p-n150-ice', 'C:tip4p-n150-from-tip4p-ice', 'C:tip4p-n150-ice-from-tip4p-ice')], (0.5897,) + TIP4P[1:])[0]:+.3f}")
    print("175 TIP4P-search pair in TIP4P/Ice with q->0.52:", f"{pair(175, 'C:tip4p-ice-n175-from-tip4p', 'C:tip4p-ice-n175-ice-from-tip4p', (0.52,) + TICE[1:]):+.3f}")
    # lowering q: critical charge for n=200 and sign pattern
    print("\n# lowering the lower q bound")
    corner = lambda q: (q,) + tuple(HI[1:])
    G, a, b = gap(by[200], corner(0.52))
    print(f"n=200 at q=0.52, d/sigma/eps upper: G={G:+.5f} ({a.lab}|{b.lab})")
    fu = next(f for f in by[200] if f.lab == b.lab); fi = next(f for f in by[200] if f.lab == a.lab)
    pu, pi_ = fu.parts(corner(1.0)), fi.parts(corner(1.0))
    print(f"pair split at corner: repulsion {pi_[0]-pu[0]:+.6f} dispersion {pi_[1]-pu[1]:+.6f} electrostatic coefficient {pi_[2]-pu[2]:+.6f} q^2")
    qs = brentq(lambda q: gap(by[200], corner(q))[0], 0.50, 0.52, xtol=1e-15)
    print(f"corner root of G_200(q): q* = {qs:.15f}")
    el = fi.Vexact(HI[1]) - fu.Vexact(HI[1])
    print(f"same root with exact V (no interpolation): q* = {math.sqrt(-(pi_[0] - pu[0] + pi_[1] - pu[1]) / el):.16f}")
    for q in (0.51877065, 0.51877064):
        ext, p = extreme(by[200], np.array([q, LO[1], LO[2], LO[3]]), np.array([q, HI[1], HI[2], HI[3]]), -1)
        print(f"q={q}: max G_200 over d,sigma,eps = {ext:+.3e} at {[round(float(x), 6) for x in p]}")
    # all other sizes keep sign on the widened box q in [0.51877064, 0.5897]?
    lo2 = LO.copy(); lo2[0] = 0.51877064
    for n, g in sorted(by.items()):
        if n == 200:
            continue
        sign = 1 if gap(g, TIP4P)[0] > 0 else -1
        ext, p = extreme(g, lo2, HI, sign)
        print(f"widened box n={n}: {'min' if sign > 0 else 'max'} G = {ext:+.4f}")
    print("\n# q=0.518 with TIP4P/Ice d,sigma,eps")
    for n in (175, 200, 293):
        G, a, b = gap(by[n], (0.518,) + TICE[1:])
        print(f"n={n}: G={G:+.4f} ({a.lab}|{b.lab})")
    print("\n# n=200 fixed G with TIP4P/Ice d,sigma,eps at the record's charges")
    for q in (0.520, 0.518, 0.51380, 0.51379, 0.51378, 0.513):
        print(f"q={q}: G={gap(by[200], (q,) + TICE[1:])[0]:+.5f}")


if __name__ == "__main__":
    main()
