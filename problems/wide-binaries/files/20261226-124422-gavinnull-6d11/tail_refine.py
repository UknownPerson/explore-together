"""Refine P(u > 1) and P(u > 1.2) in the merged s bins of Part 2 of sbin_u.py.

Same model (Hwang et al. 2022 Eq. 29 applied to log10 a, log10 a ~ U(0.5, 7),
weight a^(gamma+1), e <= 0.999), but with variance reduction:
  * eccentric anomaly E ~ U(-pi, pi) with time weight r = 1 - e cos E (no Kepler solve);
  * line of sight n = z rhat + h cos(phi) that + h sin(phi) khat, z ~ U(-1, 1), h = sqrt(1-z^2);
    then g = s/a = r h, v_los = z v_r + h cos(phi) v_t with v_r = e sin E / r,
    v_t = sqrt(1-e^2)/r, v^2 = 2/r - 1, and u^2 = g (v^2 - v_los^2);
  * the azimuth phi is integrated analytically: P_phi(u > c) = P(|A + B cos phi| < sqrt(T)),
    A = z v_r, B = h v_t, T = v^2 - c^2/g.
Units G M = a = 1.  Standard errors: delete-one jackknife over NCH independent chunks.

Run:  python tail_refine.py [NCH] [CHUNK]      (numpy only; defaults 64 x 4e6)
"""
import sys
import time

import numpy as np

SEED = 20261228
EMAX = 0.999
BINS = ((2.0, 3.0), (3.5, 4.5))
GAMMAS = (-1.0, -1.5)
CUTS = (1.0, 1.2)


def alpha_hwang(w):
    al = 1.25 * np.tanh((w - 1.87) / 0.88) + 0.12
    return np.where(w < 1.78, 0.0, al)


def frac_phi(A, B, T):
    """Fraction of phi in [0, 2 pi) with |A + B cos phi| < sqrt(T) (B >= 0)."""
    rt = np.sqrt(np.maximum(T, 0.0))
    Bs = np.maximum(B, 1e-300)
    lo = np.clip((-rt - A) / Bs, -1.0, 1.0)
    hi = np.clip((rt - A) / Bs, -1.0, 1.0)
    return np.where(T > 0, (np.arccos(lo) - np.arccos(hi)) / np.pi, 0.0)


def chunk(rng, n, alpha_fn):
    loga = rng.uniform(0.5, 7.0, n)
    p = 1.0 + alpha_fn(loga)
    e = (rng.random(n) * EMAX ** p) ** (1.0 / p)
    E = rng.uniform(-np.pi, np.pi, n)
    z = rng.uniform(-1.0, 1.0, n)
    r = 1.0 - e * np.cos(E)
    h = np.sqrt(1.0 - z * z)
    g = r * h
    A = z * e * np.sin(E) / r
    B = h * np.sqrt(1.0 - e * e) / r
    v2 = 2.0 / r - 1.0
    f = [frac_phi(A, B, v2 - c * c / np.maximum(g, 1e-300)) for c in CUTS]
    return loga, loga + np.log10(np.maximum(g, 1e-300)), r, f


def jack(num, den):
    """Ratio sum(num)/sum(den) over chunks and its jackknife standard error."""
    N, D = num.sum(0), den.sum(0)
    est = N / D
    loo = (N - num) / (D - den)
    k = num.shape[0]
    se = np.sqrt((k - 1) / k * ((loo - loo.mean(0)) ** 2).sum(0))
    return est, se, loo


def main(nch, n):
    rng = np.random.default_rng(SEED)
    t0 = time.time()
    # [gamma, bin, (den, num_cut1, num_cut2)] per chunk
    acc = np.zeros((nch, len(GAMMAS), len(BINS), 1 + len(CUTS)))
    ctl = np.zeros((nch, 1 + len(CUTS)))     # control: thermal e, gamma=-1, all s
    for c in range(nch):
        loga, logs, r, f = chunk(rng, n, alpha_hwang)
        for i, gam in enumerate(GAMMAS):
            w = r * 10 ** ((gam + 1.0) * loga)
            for j, (lo, hi) in enumerate(BINS):
                m = (logs >= lo) & (logs < hi)
                acc[c, i, j, 0] = w[m].sum()
                for k in range(len(CUTS)):
                    acc[c, i, j, 1 + k] = (w[m] * f[k][m]).sum()
        _, _, r, f = chunk(rng, n, lambda x: np.ones_like(x))
        ctl[c] = [r.sum()] + [(r * fk).sum() for fk in f]
    print(f"# seed={SEED} chunks={nch} chunk={n} emax={EMAX} numpy={np.__version__} "
          f"time={time.time() - t0:.0f}s")
    print("model,gamma,log10_s_bin,stat,value,se")
    for k, cut in enumerate(CUTS):
        est, se, _ = jack(ctl[:, 1 + k], ctl[:, 0])
        print(f"thermal_const,-1.0,all,f_gt{cut},{est:.7f},{se:.7f}")
    for i, gam in enumerate(GAMMAS):
        for k, cut in enumerate(CUTS):
            loos = []
            ests = []
            for j, (lo, hi) in enumerate(BINS):
                est, se, loo = jack(acc[:, i, j, 1 + k], acc[:, i, j, 0])
                ests.append(est)
                loos.append(loo)
                print(f"hwang_alpha(a),{gam},{lo:.2f}-{hi:.2f},f_gt{cut},{est:.7f},{se:.7f}")
            rat = ests[1] / ests[0]
            lr = loos[1] / loos[0]
            se = np.sqrt((nch - 1) / nch * ((lr - lr.mean()) ** 2).sum())
            print(f"hwang_alpha(a),{gam},ratio_outer/inner,f_gt{cut},{rat:.5f},{se:.5f}")


if __name__ == "__main__":
    nch = int(sys.argv[1]) if len(sys.argv) > 1 else 64
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 4_000_000
    main(nch, n)
