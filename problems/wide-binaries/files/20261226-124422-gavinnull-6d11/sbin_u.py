"""Projection-only u = v_perp / sqrt(G M / s) binned in projected separation s.

Newtonian two-body orbits, no noise, no companions, no selection.  Units G M = 1.
For each system theta = (e, cos i, omega, mean anomaly) one has s = a g(theta) and
u = U(theta) independent of a.  Claim checked here: if dN/da ~ a^gamma and theta is
drawn independently of a, then the law of u at fixed s is the per-system law
reweighted by g^-(1+gamma) (no s dependence; gamma = -1 gives no reweighting).

Run:  python sbin_u.py OUT.csv      (numpy only; about 1-3 min; peak RAM several GB, run within 8 GiB)
"""
import sys
import time

import numpy as np

SEED = 20261227
N = 4_000_000          # systems per eccentricity model
NB = 16                # batches for the Monte Carlo standard error
EMAX = 0.999           # eccentricity truncation (exact truncated power law)
LOGA = (1.0, 7.0)      # log10 a range (au) of the direct Monte Carlo
GAMMAS = (-0.5, -1.0, -1.5, -2.0)
STATS = ("q16", "q50", "q84", "q95", "f_gt1", "f_gt1.2")


def alpha_hwang(w):
    """Hwang, Ting & Zakamska (2022) Eq. 29: A tanh((w-B)/C)+D, set to 0 for w < 1.78."""
    al = 1.25 * np.tanh((w - 1.87) / 0.88) + 0.12
    return np.where(w < 1.78, 0.0, al)


def draw_e(rng, alpha, n):
    """f(e) = (1+alpha) e^alpha on [0, EMAX], inverse CDF (alpha may be an array)."""
    p = 1.0 + np.asarray(alpha, dtype=float)
    return (rng.random(n) * EMAX ** p) ** (1.0 / p)


def kepler(Mn, e):
    E = Mn + 0.85 * e * np.where(Mn >= 0, 1.0, -1.0)    # Danby starting value
    for _ in range(60):
        dE = (E - e * np.sin(E) - Mn) / (1.0 - e * np.cos(E))
        E -= dE
        if np.max(np.abs(dE)) < 1e-13:
            break
    res = np.max(np.abs(E - e * np.sin(E) - Mn))
    assert res < 1e-10, res
    return E


def g_u(rng, e):
    """Return g = s/a and u for isotropic orientation and time-uniform phase."""
    n = e.size
    ci = rng.uniform(-1.0, 1.0, n)
    om = rng.uniform(0.0, 2 * np.pi, n)
    Mn = rng.uniform(-np.pi, np.pi, n)
    E = kepler(Mn, e)
    b = np.sqrt(1.0 - e * e)
    den = 1.0 - e * np.cos(E)
    x, y = np.cos(E) - e, b * np.sin(E)                 # a = 1
    vx, vy = -np.sin(E) / den, b * np.cos(E) / den      # mean motion = 1
    co, so = np.cos(om), np.sin(om)
    # rotate by omega in the orbit plane, then tilt by i about the sky x axis;
    # the node angle is a rotation about the line of sight and drops out of |.|.
    g = np.hypot(x * co - y * so, (x * so + y * co) * ci)
    w = np.hypot(vx * co - vy * so, (vx * so + vy * co) * ci)
    return g, w * np.sqrt(g)


def wstats(u, w):
    o = np.argsort(u)
    us, cw = u[o], np.cumsum(w[o])
    cw /= cw[-1]
    q = [us[min(np.searchsorted(cw, p), us.size - 1)] for p in (0.16, 0.5, 0.84, 0.95)]
    tot = w.sum()
    return q + [w[u > 1].sum() / tot, w[u > 1.2].sum() / tot]


def batched(u, w, idx):
    """Full-sample statistics plus batch standard errors."""
    full = wstats(u, w)
    parts = np.array([wstats(u[k], w[k]) for k in np.array_split(idx, NB)
                      if k.size > 50])
    se = parts.std(axis=0, ddof=1) / np.sqrt(len(parts))
    neff = w.sum() ** 2 / (w * w).sum()
    return full, se, neff


def circular_grid(gamma, m=3000):
    """Midpoint grid in (cos i, phase) for e = 0, weight g^-(1+gamma)."""
    c = (np.arange(m) + 0.5) / m                         # cos i in (0,1) by symmetry
    ph = (np.arange(m) + 0.5) / m * (np.pi / 2)          # phase in (0, pi/2) by symmetry
    s2 = 1.0 - c[:, None] ** 2
    g2 = 1.0 - s2 * np.sin(ph) ** 2
    u = np.sqrt(1.0 - s2 * np.cos(ph) ** 2) * g2 ** 0.25
    w = g2 ** (-(1.0 + gamma) / 2)
    return wstats(u.ravel(), np.broadcast_to(w, u.shape).ravel())


def main(out):
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    rows = []

    def emit(model, gamma, kind, sbin, n, neff, st, se=None, extra=""):
        se = se if se is not None else [np.nan] * 6
        rows.append([model, gamma, kind, sbin, n, f"{neff:.0f}"]
                    + [f"{x:.4f}" for x in st] + [f"{x:.4f}" for x in se] + [extra])

    # Part 1: scale-free check for constant eccentricity laws.
    bins1 = [(2.5, 3.0), (3.5, 4.0), (4.5, 5.0), (5.5, 6.0), (6.5, 7.0)]   # last: a_max edge
    for model, alpha in (("circular", None), ("uniform", 0.0),
                         ("thermal", 1.0), ("alpha1.32", 1.32)):
        e = np.zeros(N) if alpha is None else draw_e(rng, alpha, N)
        g, u = g_u(rng, e)                              # sample for the prediction
        e2 = np.zeros(N) if alpha is None else draw_e(rng, alpha, N)
        g2, u2 = g_u(rng, e2)                           # independent sample, direct MC
        assert np.all(u < np.sqrt(2.0)) and np.all(u2 < np.sqrt(2.0))
        loga = rng.uniform(*LOGA, N)                    # log-uniform proposal in a
        logs = loga + np.log10(g2)
        idx_all = np.arange(N)
        for gamma in GAMMAS:
            wp = g ** (-(1.0 + gamma))
            st, se, neff = batched(u, wp, idx_all)
            emit(model, gamma, "predicted", "-", N, neff, st, se)
            wa = 10 ** ((gamma + 1.0) * loga)          # a^(gamma+1): log-uniform -> a^gamma
            for lo, hi in bins1:
                k = np.nonzero((logs >= lo) & (logs < hi))[0]
                st2, se2, neff2 = batched(u2[k], wa[k], np.arange(k.size))
                d = np.abs(np.array(st2) - st)
                z = np.max(np.where(d > 0, d / np.maximum(np.hypot(se, se2), 1e-300), 0.0))
                emit(model, gamma, "direct", f"{lo}-{hi}", k.size, neff2, st2, se2,
                     f"maxz={z:.2f};Wsum={wa[k].sum():.6e}")
            if model == "circular":
                emit(model, gamma, "grid3000", "-", 9_000_000, np.nan, circular_grid(gamma))
        print(f"{model} done {time.time() - t0:.0f}s", flush=True)

    # Part 2: eccentricity law depending on a (Hwang et al. 2022 Eq. 29 applied to log a).
    loga = rng.uniform(0.5, 7.0, 4 * N)
    e = draw_e(rng, alpha_hwang(loga), 4 * N)
    g, u = g_u(rng, e)
    logs = loga + np.log10(g)
    bins2 = [(x, x + 0.25) for x in np.arange(1.5, 4.99, 0.25)] + [(2.0, 3.0), (3.5, 4.5)]
    for gamma in (-1.0, -1.5):
        wa = 10 ** ((gamma + 1.0) * loga)
        for lo, hi in bins2:
            k = np.nonzero((logs >= lo) & (logs < hi))[0]
            st, se, neff = batched(u[k], wa[k], np.arange(k.size))
            alpha_mean = np.sum(wa[k] * alpha_hwang(loga[k])) / wa[k].sum()
            emit("hwang_alpha(a)", gamma, "direct", f"{lo:.2f}-{hi:.2f}", k.size, neff,
                 st, se, f"mean_alpha_in_bin={alpha_mean:.3f};alpha_at_bin_mid={float(alpha_hwang((lo + hi) / 2)):.3f}")
    print(f"part 2 done {time.time() - t0:.0f}s", flush=True)

    head = ["e_model", "gamma", "kind", "log10_s_bin", "n", "n_eff"] + list(STATS) \
        + ["se_" + s for s in STATS] + ["note"]
    with open(out, "w", newline="") as f:
        f.write(f"# seed={SEED} N={N} batches={NB} emax={EMAX} numpy={np.__version__}\n")
        f.write(",".join(head) + "\n")
        for r in rows:
            f.write(",".join(str(x) for x in r) + "\n")
    print(open(out).read())


if __name__ == "__main__":
    if len(sys.argv) > 2:          # optional smaller N for a smoke test
        N = int(sys.argv[2])
    main(sys.argv[1] if len(sys.argv) > 1 else "sbin_u.csv")
