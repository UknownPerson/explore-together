"""Supplementary checks for tl_pfamily.py (added after review).

Uses the peak values printed in tl_pfamily.log section 1 (5 decimals), so it needs no data files.
Same family, grid and error model as tl_pfamily.py.

Usage: python -I tl_pfamily_supp.py
"""
import numpy as np
from scipy.stats import chi2 as chi2dist

RE0 = 1000.0
PGRID = np.round(np.arange(-1.0, 2.0 + 1e-9, 0.001), 6)
D95 = 3.841458820694124
# case, Re_tau, T u_tau/R (Rome) or file s (Y), peak  -- from tl_pfamily.log section 1
ROME = [("B", 495.6, 192.9, 7.42343), ("C", 1132.2, 50.4, 7.97278), ("D", 1972.0, 45.1, 8.38672),
        ("E", 3026.8, 26.9, 8.69968), ("F", 6006.4, 18.2, 9.09203), ("G", 12054.5, 6.99, 9.40401)]
Y = [("Y549", 549.0, 0.02168, 7.59121), ("Y998", 998.0, 0.01841, 7.96943),
     ("Y2001", 2001.0, 0.02162, 8.52247), ("Y5197", 5197.0, 0.01969, 9.11501)]
S_TIME = {"S1": 0.0625, "S2": 0.125, "S2b": 0.125, "S3": 0.125}
S_EXTRA = {"S1": 0.0, "S2": 0.0, "S2b": 0.025, "S3": 0.077}


def g(p, re):
    x = np.log(np.asarray(re, float) / RE0)
    return x if abs(p) < 1e-12 else -np.expm1(-p * x) / p


def sig(S, rome_idx, y_idx=()):
    s = [np.sqrt((S_TIME[S] / np.sqrt(ROME[i][2])) ** 2 + 0.004 ** 2 + S_EXTRA[S] ** 2) for i in rome_idx]
    s += [np.sqrt(Y[i][2] ** 2 + 0.004 ** 2 + S_EXTRA[S] ** 2) for i in y_idx]
    return np.array(s)


def chi2_of(X, y, s):
    Xw, yw = X / s[:, None], y / s
    beta = np.linalg.lstsq(Xw, yw, rcond=None)[0]
    r = yw - Xw @ beta
    return float(r @ r), beta


def design(p, re, grp, extra=None):
    ng = grp.max() + 1
    X = np.zeros((len(re), ng + 1))
    X[np.arange(len(re)), grp] = 1.0
    X[:, ng] = g(p, re)
    if extra is not None:
        X = np.column_stack([X, extra])
    return X


def prof(label, S, rome_idx, y_idx=(), extra=None):
    re = np.array([ROME[i][1] for i in rome_idx] + [Y[i][1] for i in y_idx])
    P = np.array([ROME[i][3] for i in rome_idx] + [Y[i][3] for i in y_idx])
    grp = np.array([0] * len(rome_idx) + [1] * len(y_idx))
    s = sig(S, rome_idx, y_idx)
    ex = None if extra is None else extra(re)
    chi = np.array([chi2_of(design(p, re, grp, ex), P, s)[0] for p in PGRID])
    i = int(np.argmin(chi))
    npar = grp.max() + 2 + (0 if ex is None else 1) + 1
    dof = len(P) - npar
    ok = chi - chi[i] <= D95
    edge = ("<" if ok[0] else "") + (">" if ok[-1] else "")
    c0 = chi[np.argmin(abs(PGRID))]
    c4 = chi[np.argmin(abs(PGRID - 0.25))]
    print("%-28s %-3s n=%2d dof=%d p_best=%+.3f chi2min=%6.2f (GOF prob %.3f) chi2(p=0)=%6.2f chi2(p=1/4)=%6.2f"
          " dchi2(p=0)=%6.2f dchi2(p=1/4)=%6.2f"
          "  95%% LR p in [%+.3f, %+.3f]%s" % (label, S, len(P), dof, PGRID[i], chi[i],
                                              chi2dist.sf(chi[i], dof) if dof > 0 else np.nan, c0, c4,
                                              c0 - chi[i], c4 - chi[i], PGRID[ok].min(), PGRID[ok].max(),
                                              (" (grid edge " + edge + ")") if edge else ""))


def main():
    print("== A. Higher-end subsets under the inflated error models S2b, S3")
    for S in ("S2b", "S3"):
        prof("Rome B-G", S, range(6))
        prof("Rome C-G", S, range(1, 6))
        prof("Rome D-G", S, range(2, 6))
        prof("Rome C-G + Y998-5197", S, range(1, 6), (1, 2, 3))

    print("\n== B. Low end alone: does a single p fit B-E?")
    for S in ("S1", "S2", "S2b"):
        prof("Rome B-E", S, range(4))

    print("\n== C. Four-parameter form A + B g_p + C/Re_tau (profile over p)")
    for S in ("S1", "S2"):
        prof("Rome B-G, +C/Re", S, range(6), extra=lambda re: 1000.0 / re)

    print("\n== D. Monte Carlo: joint correct selection (true p covered AND other baseline excluded)")
    rng = np.random.default_rng(20261226)
    re = np.array([c[1] for c in ROME]); P = np.array([c[3] for c in ROME])
    grp = np.zeros(6, int)
    Hs = []
    for p in PGRID:
        X = design(p, re, grp)
        Hs.append(X)
    for S in ("S1", "S2"):
        s = sig(S, range(6))
        W = 1.0 / s
        M = np.array([(np.eye(6) - (W[:, None] * X) @ np.linalg.pinv(W[:, None] * X)) * W[None, :] for X in Hs])
        for pt in (0.0, 0.25):
            _, beta = chi2_of(design(pt, re, grp), P, s)
            mu = design(pt, re, grp) @ beta
            Yd = mu[:, None] + rng.normal(0, 1, (6, 4000)) * s[:, None]
            r = np.einsum("pij,jr->pir", M, Yd)
            chi = np.einsum("pir,pir->pr", r, r)
            cmin = chi.min(axis=0)
            it, io = np.argmin(abs(PGRID - pt)), np.argmin(abs(PGRID - (0.25 - pt)))
            cov = chi[it] - cmin <= D95
            exc = chi[io] - cmin > D95
            print("  %-3s true p=%.2f: coverage %.4f ; other excluded %.4f ; joint correct %.4f ;"
                  " both excluded %d / 4000" % (S, pt, cov.mean(), exc.mean(), (cov & exc).mean(),
                                                int((~cov & exc).sum())))


if __name__ == "__main__":
    main()
