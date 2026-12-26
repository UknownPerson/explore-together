"""Map the published two-point dual certificates to the hypotheses of LJG.weak_duality_general.

The Lean statement uses a list S of (radius, weight), an exterior radius R and a coefficient tau:
  Fhat(k) = 1 + sum w sin(k r)/(k r) - tau (sin kR - kR cos kR)/k^3      (k > 0)
  conclusion: 0 <= H(0) + sum w V(r) + tau (R^-9/9 - 2 R^-3/3),  i.e. -H(0)/2 <= E.
Scaling the non-origin part by lam and distances by c gives
  S' = [(c r, lam w)], R' = c R, tau' = lam tau / c^3,  Fhat'(k) = 1 + lam (F(c k) - 1).
This script (mpmath, 50 digits; point evaluations only, not a proof of F >= 0) checks that E for
(S', R', tau') equals the published ceilings and that Fhat' = 1 + lam (F(c.) - 1) at sample k.
Usage: python map_check.py REPO_ROOT
"""
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp

mp.mp.dps = 50


def V(r):
    return r ** -12 - 2 * r ** -6


def fhat(S, R, tau, k):
    s = sum(w * mp.sin(k * r) / (k * r) for r, w in S)
    return 1 + s - tau * (mp.sin(k * R) - k * R * mp.cos(k * R)) / k ** 3


def energy(S, R, tau):
    return (sum(w * V(r) for r, w in S) + tau * (R ** -9 / 9 - 2 * R ** -3 / 3)) / 2


def A(S, R, tau, n):
    return sum(w * r ** -n for r, w in S) + tau * R ** (3 - n) / (n - 3)


def mapped(S, R, tau, lam, c):
    return [(c * r, lam * w) for r, w in S], c * R, lam * tau / c ** 3


def report(name, S, R, tau, lam, published, ks):
    a6, a12 = A(S, R, tau, 6), A(S, R, tau, 12)
    c = (a12 / a6) ** (mp.mpf(1) / 6)
    S2, R2, t2 = mapped(S, R, tau, lam, c)
    e = energy(S2, R2, t2)
    print(f"{name}: lam = {mp.nstr(lam, 15)}  c = {mp.nstr(c, 15)}")
    print(f"  E(S', R', tau')        = {mp.nstr(e, 15)}")
    print(f"  -lam A6^2/(2 A12)      = {mp.nstr(-lam * a6 ** 2 / (2 * a12), 15)}")
    print(f"  published ceiling      = {published}")
    dev = max(abs(fhat(S2, R2, t2, k) - (1 + lam * (fhat(S, R, tau, c * k) - 1))) for k in ks)
    print(f"  max |Fhat' - (1 + lam(F(c k) - 1))| at {len(ks)} sample k: {mp.nstr(dev, 3)}")
    return S2, R2, t2, c


def main(root):
    root = Path(root)
    d5 = json.loads((root / "problems/crystals/files/crystal-two-point-limit/dual-R5.json").read_text())
    S5 = [(mp.mpf(Q(r).numerator) / Q(r).denominator, mp.mpf(Q(w).numerator) / Q(w).denominator)
          for r, w in d5["shells"]]
    R5 = mp.mpf(Q(d5["R"]).numerator) / Q(d5["R"]).denominator
    t5 = mp.mpf(Q(d5["tau"]).numerator) / Q(d5["tau"]).denominator
    d6 = json.loads((root / "problems/crystals/files/20261226-123952-uknownperson-7813/dual-R6.json")
                    .read_text())
    den = mp.mpf(d6["common_denominator"])
    S6 = [(mp.mpf(r) / den, mp.mpf(w) / den)
          for r, w in zip(d6["shell_radius_numerators"], d6["shell_weight_numerators"])]
    R6, t6 = mp.mpf(d6["R"]), mp.mpf(d6["D_numerator"]) / den
    ks = [mp.mpf(k) / 7 for k in range(1, 400, 13)]

    print(f"dual-R5 as published (lam = c = 1): E = {mp.nstr(energy(S5, R5, t5), 15)}"
          "   (published -8.847483574253)")
    report("dual-R5 rescaled (crystal-dual-rescale)", S5, R5, t5, mp.mpf("1.00326016176"),
           "-8.878496067952", ks)
    S2, R2, t2, c = report("dual-R6 rescaled (20261226-123952-uknownperson-7813)", S6, R6, t6,
                           mp.mpf(499323) / 500000, "-8.941643688036", ks)
    # control: lam = 0.998647 (reported to fail at k0 = 73761413801/1250000000 for F(k))
    lam_bad = mp.mpf(998647) / 1000000
    k0 = mp.mpf(73761413801) / 1250000000
    S3, R3, t3 = mapped(S6, R6, t6, lam_bad, c)
    print(f"control dual-R6, lam = 0.998647: Fhat'(k0/c) = {mp.nstr(fhat(S3, R3, t3, k0 / c), 6)}"
          "   (negative expected)")
    print(f"        dual-R6, lam = 0.998646: Fhat'(k0/c) = {mp.nstr(fhat(S2, R2, t2, k0 / c), 6)}"
          "   (positive expected)")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ".")
