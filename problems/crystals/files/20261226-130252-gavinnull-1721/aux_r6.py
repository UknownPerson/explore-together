"""Auxiliary (non-rigorous) checks for dual-R6.json: locate min G, bracket lam*, check the
Fourier formula against direct quadrature of the axis projection g(u).
Usage: python aux_r6.py dual-R6.json"""
import json
import sys

import numpy as np
from mpmath import mp, mpf, quad, sin, cos, findroot, diff

j = json.load(open(sys.argv[1], encoding="utf-8"))
q = j["common_denominator"]
r = np.array(j["shell_radius_numerators"], dtype=float) / q
w = np.array(j["shell_weight_numerators"], dtype=float) / q
D, R = j["D_numerator"] / q, float(j["R"])


def G(k):
    k = np.asarray(k, dtype=float)
    s = (w[None, :] * np.sin(np.outer(k, r)) / np.outer(k, r)).sum(1)
    return s - D * (np.sin(k * R) - k * R * np.cos(k * R)) / k**3


ks = np.arange(1e-3, 360, 2e-4)
g = np.concatenate([G(c) for c in np.array_split(ks, 200)])
i = g.argmin()
print(f"float scan: min G = {g[i]:.10f} at k = {ks[i]:.5f}; second-lowest local minima:")
loc = np.where((g[1:-1] < g[:-2]) & (g[1:-1] < g[2:]))[0] + 1
for t in loc[np.argsort(g[loc])][:4]:
    print(f"   k = {ks[t]:.4f}  G = {g[t]:.8f}  F(lam=0.998646) = {1 + 0.998646 * g[t]:.3e}")

mp.dps = 40
rr = [mpf(n) / q for n in j["shell_radius_numerators"]]
ww = [mpf(n) / q for n in j["shell_weight_numerators"]]
DD, RR = mpf(j["D_numerator"]) / q, mpf(j["R"])
Gm = lambda k: sum(b * sin(k * a) / (k * a) for a, b in zip(rr, ww)) - DD * (sin(k * RR) - k * RR * cos(k * RR)) / k**3
k0 = findroot(lambda k: diff(Gm, k), mpf(ks[i]))
gmin = Gm(k0)
print(f"refined: k* = {k0}  G(k*) = {gmin}  lam* = -1/G(k*) = {-1 / gmin}")

# Fourier formula check: G(k) = 2 int_0^R g(u) cos(ku) du, g piecewise quadratic.
pts = sorted(set([mpf(0)] + rr + [RR]))


def proj(k):
    tot = mpf(0)
    for a, b in zip(pts, pts[1:]):
        S = sum(wi / (2 * ri) for ri, wi in zip(rr, ww) if ri >= b)
        tot += quad(lambda u: (S - DD * (RR**2 - u**2) / 4) * cos(k * u), [a, b])
    return 2 * tot


for k in (mpf("0.7"), mpf("13.25"), k0):
    print(f"k = {float(k):.6f}: closed form {mp.nstr(Gm(k), 20)}  projection quadrature {mp.nstr(proj(k), 20)}")
