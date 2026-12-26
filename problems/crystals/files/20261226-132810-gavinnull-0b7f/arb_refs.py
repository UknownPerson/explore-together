"""High-precision Ewald sums in Arb for the four layered references (independent code).

Same splitting as ljv_ewald.py but in ball arithmetic, with explicit truncation
bounds.  Layer ratios t are refined by Newton steps with finite differences
(the refinement is only a candidate generator; the energies printed are
rigorous enclosures of E*(t) = -C6^2/(2 C12) at the printed decimal t).
"""
import json
import sys
from math import ceil, sqrt

import numpy as np
from flint import arb, ctx

sys.path.insert(0, ".")
from ljv_ewald import STRUCT  # noqa: E402

ctx.prec = 320
ALPHA = 3
CUT = 80.0  # exp(-80) ~ 1.8e-35
PI = arb.pi()
SQ3 = arb(3).sqrt()


def geom(name, t):
    s, tau = STRUCT[name]
    T = sum(t)
    third = arb(1) / 3
    B = [[arb(1), arb(0), arb(0)], [arb(1) / 2, SQ3 / 2, arb(0)],
         [tau * arb(1) / 2, tau * SQ3 / 6, T]]
    X, z = [], arb(0)
    for si, ti in zip(s, t):
        X.append([si * arb(1) / 2, si * SQ3 / 6, z])
        z = z + ti
    return B, X


def fl(v):
    return float(v.mid())


def csums(name, t):
    p = len(t)
    B, X = geom(name, t)
    Bf = np.array([[fl(v) for v in r] for r in B])
    Xf = np.array([[fl(v) for v in r] for r in X])
    V = B[0][0] * B[1][1] * B[2][2]
    rc = sqrt(CUT / ALPHA)
    Binv = np.linalg.inv(Bf)
    lim = np.ceil((rc + 3.5) * np.linalg.norm(Binv, axis=0)).astype(int)
    res = {3: arb(0), 6: arb(0)}
    qmin = 1e9
    rng = [range(-l, l + 1) for l in lim]
    for i in range(p):
        for j in range(p):
            d = Xf[j] - Xf[i]
            for n0 in rng[0]:
                for n1 in rng[1]:
                    for n2 in rng[2]:
                        v = d + n0 * Bf[0] + n1 * Bf[1] + n2 * Bf[2]
                        q = v @ v
                        if q < 1e-12 or q > rc * rc + 1e-6:
                            continue
                        qmin = min(qmin, q)
                        comp = [X[j][k] - X[i][k] + n0 * B[0][k] + n1 * B[1][k] + n2 * B[2][k] for k in range(3)]
                        r2 = comp[0] * comp[0] + comp[1] * comp[1] + comp[2] * comp[2]
                        y = ALPHA * r2
                        ey = (-y).exp()
                        for s in (3, 6):
                            poly, term = arb(0), arb(1)
                            for k in range(s):
                                poly += term
                                term = term * y / (k + 1)
                            res[s] += ey * poly / r2 ** s
    assert qmin > 0.9 ** 2 + 1e-6  # atom separation > 0.9 (used in the truncation bound)
    assert np.linalg.norm(Bf, axis=1).max() < 2 * np.pi / 1.5 - 1e-6  # reciprocal separation > 1.5
    # reciprocal space: rows of 2*pi*inv(B)^T
    gc = 2 * sqrt(ALPHA * CUT)
    glim = np.ceil(gc * np.linalg.norm(Bf, axis=1) / (2 * np.pi)).astype(int)
    Gf = 2 * np.pi * Binv.T
    # exact inverse for lower-triangular-like B (B upper rows known): solve numerically in arb
    from flint import arb_mat
    Bm = arb_mat(B)
    Gm = Bm.inv().transpose() * (2 * PI)
    G = [[Gm[a, b] for b in range(3)] for a in range(3)]
    rec = {3: arb(0), 6: arb(0)}
    for m0 in range(-glim[0], glim[0] + 1):
        for m1 in range(-glim[1], glim[1] + 1):
            for m2 in range(-glim[2], glim[2] + 1):
                gf = m0 * Gf[0] + m1 * Gf[1] + m2 * Gf[2]
                g2f = gf @ gf
                if g2f < 1e-12 or g2f > gc * gc + 1e-6:
                    continue
                g = [m0 * G[0][k] + m1 * G[1][k] + m2 * G[2][k] for k in range(3)]
                g2 = g[0] * g[0] + g[1] * g[1] + g[2] * g[2]
                cs, sn = arb(0), arb(0)
                for x in X:
                    ph = g[0] * x[0] + g[1] * x[1] + g[2] * x[2]
                    cs += ph.cos()
                    sn += ph.sin()
                SF = cs * cs + sn * sn
                x = g2 / (4 * ALPHA)
                gam = PI.sqrt() * x.sqrt().erfc()
                a = arb(1) / 2
                for s_ in range(1, 6):
                    gam = (gam - x ** (a - 1) * (-x).exp()) / (a - 1)
                    a = a - 1
                    if s_ == 2:
                        rec[3] += SF * (g2 / 4) ** (arb(3) / 2) * gam
                rec[6] += SF * (g2 / 4) ** (arb(9) / 2) * gam
    fac = {3: 2, 6: 120}
    out = {}
    for s in (3, 6):
        R = PI ** (arb(3) / 2) / V * (rec[s] + p * p * arb(ALPHA) ** (s - arb(3) / 2) / (s - arb(3) / 2))
        tot = (res[s] + (R - p * arb(ALPHA) ** s / s) / fac[s]) / p
        # Truncation bound, evaluated in arb.  Every omitted point has r > rc > K0 = floor(rc), so it lies
        # in some shell K <= r < K+1 with K >= K0.  Real space: atom separation > 0.9 => at most
        # ((K+1.45)/0.45)^3 points with r < K+1 (we use K+2.45); Q(s,y) <= s e^-y y^(s-1)/(s-1)! for
        # y >= s-1, decreasing in r.  Shells K >= 60 are bounded by 2*term(60): the ratio of successive
        # terms there is < 8 e^-363 < 1/2.
        def rterm(K):
            y = ALPHA * arb(K) ** 2
            return p * ((arb(K) + arb("2.45")) / arb("0.45")) ** 3 * s * (-y).exp() * y ** (s - 1) / fac[s] / arb(K) ** (2 * s)
        err = sum((rterm(K) for K in range(int(rc), 60)), arb(0)) + 2 * rterm(60)
        # Reciprocal: |Gamma(3/2-s,x)| <= x^(1/2-s) e^-x; |SF| <= p^2; nonzero |g| >= 2pi/max|a_k| > 1.5, so
        # at most ((Kg+1.75)/0.75)^3 points with |g| < Kg+1; summand ~ g^-2 e^-x is decreasing.
        # Shells Kg >= 400 are bounded by 2*gterm(400): successive ratio < 8 e^-(801/12) < 1/2.
        def gterm(Kg):
            k2 = arb(Kg) ** 2
            x = k2 / (4 * ALPHA)
            cnt = ((arb(Kg) + arb("1.75")) / arb("0.75")) ** 3
            return PI ** (arb(3) / 2) / V * p * cnt * (k2 / 4) ** (s - arb(3) / 2) * x ** (arb(1) / 2 - s) * (-x).exp() / fac[s]
        err += sum((gterm(Kg) for Kg in range(int(gc), 400)), arb(0)) + 2 * gterm(400)
        out[2 * s] = tot + arb(0, 1) * err
    return out[6], out[12]


def estar(name, t):
    c6, c12 = csums(name, t)
    return -c6 * c6 / (2 * c12), c6, c12


refs = json.load(open("refs.json"))
out = {}
for name in ["hcp", "dhcp", "hhcc", "fcc"]:
    if name == "fcc":
        t = [(arb(2) / 3).sqrt()]
    else:
        t = [arb(repr(v)) for v in refs[name]["t"]]
        p = len(t)
        for it in range(2):
            h = arb("1e-12")
            f0 = estar(name, t)[0]
            g = [None] * p
            H = [[None] * p for _ in range(p)]
            fp = []
            for i in range(p):
                tp = list(t); tp[i] += h
                tm = list(t); tm[i] -= h
                a, b = estar(name, tp)[0], estar(name, tm)[0]
                g[i] = (a - b) / (2 * h)
                H[i][i] = (a - 2 * f0 + b) / (h * h)
            for i in range(p):
                for j in range(i + 1, p):
                    v = []
                    for si, sj in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                        tt = list(t); tt[i] += si * h; tt[j] += sj * h
                        v.append(estar(name, tt)[0])
                    H[i][j] = H[j][i] = (v[0] - v[1] - v[2] + v[3]) / (4 * h * h)
            from flint import arb_mat
            step = arb_mat([[arb(x.mid()) for x in r] for r in H]).solve(arb_mat([[arb(x.mid())] for x in g]))
            t = [arb((t[i] - step[i, 0]).mid()) for i in range(p)]
            print(name, "iter", it, "max|grad|", max(abs(fl(x)) for x in g), flush=True)
    E, c6, c12 = estar(name, t)
    a = (c12 / c6) ** (arb(1) / 6)
    out[name] = (E, t)
    print(name, "E* =", E.str(40, radius=True))
    print("   a =", a.str(25), " t/a... t =", [x.str(20) for x in t], flush=True)
d = out["dhcp"][0] - out["hhcc"][0]
print("E_dhcp - E_hhcc =", d.str(25, radius=True))
