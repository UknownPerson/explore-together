"""Near-wall peak P(Re_tau): one-parameter family linking the log law and Re^-p laws.

P = A + B * g_p(Re),  g_p(Re) = (1 - (Re/Re0)^(-p)) / p,  g_0 = ln(Re/Re0),  Re0 = 1000.
p = 0 is the log law, p = 1/4 the Re^-1/4 law; for p > 0 the limit is P_inf = A + B/p.

Usage: python -I tl_pfamily.py ROME_DIR PROFILES_CSV
  ROME_DIR      holds stat_new/Pipe_profiles_Retau{500,...,12000}.dat (database names)
  PROFILES_CSV  profiles.csv from record pipe-y5197-drift (only the Y rows are used)
"""
import csv
import hashlib
import os
import sys

import numpy as np
from scipy.optimize import brentq

RE0 = 1000.0
WIN = (5.0, 40.0)
ROME = [  # case, file tag, table Re_tau, table T u_tau/R  (database README.txt)
    ("B", 500, 495.6, 192.9), ("C", 1140, 1132.2, 50.4), ("D", 2000, 1972.0, 45.1),
    ("E", 3000, 3026.8, 26.9), ("F", 6000, 6006.4, 18.2), ("G", 12000, 12054.5, 6.99)]
YCASES = [("Y549", 549.0), ("Y998", 998.0), ("Y2001", 2001.0), ("Y5197", 5197.0)]
S_TIME = {"S1": 0.0625, "S2": 0.125, "S2b": 0.125, "S3": 0.125}  # record 20261226-084215-gavinnull-793e
S_EXTRA = {"S1": 0.0, "S2": 0.0, "S2b": 0.025, "S3": 0.077}
S_PEAK = 0.004
PGRID = np.round(np.arange(-1.0, 2.0 + 1e-9, 0.001), 6)
D95 = 3.841458820694124  # chi2_1 0.95 quantile


def peak3(y, v):
    m = (y >= WIN[0]) & (y <= WIN[1])
    idx = np.flatnonzero(m)
    k = idx[np.argmax(v[idx])]
    assert idx[0] < k < idx[-1], "peak at window edge"
    x0, x1, x2 = y[k - 1:k + 2]
    f0, f1, f2 = v[k - 1:k + 2]
    c = np.polyfit([x0, x1, x2], [f0, f1, f2], 2)
    yp = -c[1] / (2 * c[0])
    return yp, np.polyval(c, yp), k


def read_rome(d):
    out = []
    for case, tag, re, T in ROME:
        fn = os.path.join(d, "stat_new", "Pipe_profiles_Retau%d.dat" % tag)
        raw = open(fn, "rb").read()
        rows = [l.split() for l in raw.decode("ascii").splitlines()
                if l.strip() and not l.lstrip().startswith("%")]
        a = np.array(rows, float)
        yp, P, k = peak3(a[:, 0], a[:, 3])
        out.append(dict(case=case, re=re, T=T, P=P, yp=yp, Pgrid=a[k, 3], sha=hashlib.sha256(raw).hexdigest(),
                        fn="stat_new/Pipe_profiles_Retau%d.dat" % tag))
    return out


def read_y(fn):
    raw = open(fn, "rb").read()
    rows = list(csv.DictReader(raw.decode("utf-8").splitlines()))
    out = []
    for case, re in YCASES:
        r = [x for x in rows if x["case"] == case]
        y = np.array([float(x["y_plus"]) for x in r])
        v = np.array([float(x["uzuz_plus"]) for x in r])
        yp, P, k = peak3(y, v)
        out.append(dict(case=case, re=re, P=P, yp=yp, s=float(r[k]["stdev_uzuz_plus"])))
    return out, hashlib.sha256(raw).hexdigest()


def sig_of(c, S):
    base = S_TIME[S] / np.sqrt(c["T"]) if "T" in c else c["s"]
    return np.sqrt(base ** 2 + S_PEAK ** 2 + S_EXTRA[S] ** 2)


def g(p, re):
    x = np.log(np.asarray(re) / RE0)
    if abs(p) < 1e-12:
        return x
    return -np.expm1(-p * x) / p


def design(p, re, grp, ng):
    X = np.zeros((len(re), ng + 1))
    X[np.arange(len(re)), grp] = 1.0
    X[:, ng] = g(p, re)
    return X


def wls(X, y, s):
    W = 1.0 / s
    Xw, yw = X * W[:, None], y * W
    cov = np.linalg.inv(Xw.T @ Xw)
    beta = cov @ Xw.T @ yw
    r = yw - Xw @ beta
    return beta, cov, float(r @ r)


def proj_mats(re, grp, ng, s):
    """M_p with chi2(p) = |M_p y|^2 for every p in PGRID."""
    W = np.diag(1.0 / s)
    M = np.empty((len(PGRID), len(re), len(re)))
    for i, p in enumerate(PGRID):
        Xw = W @ design(p, re, grp, ng)
        H = Xw @ np.linalg.pinv(Xw)
        M[i] = (np.eye(len(re)) - H) @ W
    return M


def lr_interval(chi):
    i = int(np.argmin(chi))
    ok = chi - chi[i] <= D95
    lo, hi = PGRID[ok].min(), PGRID[ok].max()
    tag = ("<" if ok[0] else "") + ("" if not ok[-1] else ">")
    contiguous = np.all(ok[np.flatnonzero(ok)[0]:np.flatnonzero(ok)[-1] + 1])
    return PGRID[i], chi[i], lo, hi, tag, contiguous


def profile(cases, S, label, ng, grp, extra=True):
    re = np.array([c["re"] for c in cases])
    P = np.array([c["P"] for c in cases])
    s = np.array([sig_of(c, S) for c in cases])
    chi = np.array([wls(design(p, re, grp, ng), P, s)[2] for p in PGRID])
    pb, cmin, lo, hi, tag, cont = lr_interval(chi)
    dof = len(P) - ng - 2
    beta, cov, _ = wls(design(pb, re, grp, ng), P, s)
    c0 = chi[np.argmin(abs(PGRID - 0.0))]
    c4 = chi[np.argmin(abs(PGRID - 0.25))]
    line = ("%-22s %-3s n=%d dof=%d  p_best=%+.3f chi2min=%7.2f  chi2(p=0)=%7.2f chi2(p=1/4)=%7.2f"
            "  95%% LR p in [%+.3f, %+.3f]%s%s" % (label, S, len(P), dof, pb, cmin, c0, c4, lo, hi,
                                                 (" (grid edge " + tag + ")") if tag else "",
                                                 "" if cont else " (non-contiguous)"))
    print(line)
    if extra:
        # Birge-scaled interval: inflate sigma so chi2min/dof = 1 (only if > 1)
        bf = max(1.0, cmin / dof) if dof > 0 else 1.0
        chis = chi / bf
        _, _, lo2, hi2, tag2, _ = lr_interval(chis)
        Bv = beta[ng]
        pinf = beta[0] + Bv / pb if pb > 0 else np.inf
        # P_inf range over the LR set (Rome intercept, group 0), with p>0 only
        ok = (chi - cmin <= D95)
        pinfs = []
        for p in PGRID[ok]:
            b, _, _ = wls(design(p, re, grp, ng), P, s)
            pinfs.append(b[0] + b[ng] / p if p > 1e-12 else np.inf)
        pinfs = np.array(pinfs)
        env = []
        for p in PGRID[ok]:
            b, _, _ = wls(design(p, re, grp, ng), P, s)
            env.append([b[0] + b[ng] * g(p, rr) for rr in (20000.0, 24000.0)])
        env = np.array(env)
        print("    best-fit curves over 95%% set (series 0): P(20000) in [%.3f, %.3f], P(24000) in [%.3f, %.3f]"
              % (env[:, 0].min(), env[:, 0].max(), env[:, 1].min(), env[:, 1].max()))
        print("    best: A=%.4f B=%.4f (B>0: %s)  P_inf(best)=%s ;  P_inf over 95%% set: [%s, %s]"
              % (beta[0], Bv, Bv > 0, "%.3f" % pinf if np.isfinite(pinf) else "inf",
                 "%.3f" % np.min(pinfs), "%.3f" % np.max(pinfs) if np.all(np.isfinite(pinfs)) else "inf"))
        print("    Birge factor %.2f -> scaled 95%% LR p in [%+.3f, %+.3f]%s" %
              (bf, lo2, hi2, (" (grid edge " + tag2 + ")") if tag2 else ""))
    return chi


def holdout(rome, S):
    """Fit B-E for each p, predict F, G; z = (obs - pred)/sqrt(sig^2 + var_pred)."""
    tr, te = rome[:4], rome[4:]
    re = np.array([c["re"] for c in tr]); P = np.array([c["P"] for c in tr])
    s = np.array([sig_of(c, S) for c in tr])
    zs = []
    for p in PGRID:
        beta, cov, _ = wls(design(p, re, np.zeros(4, int), 1), P, s)
        row = []
        for c in te:
            x = design(p, [c["re"]], [0], 1)[0]
            pr = x @ beta
            row += [pr, (c["P"] - pr) / np.sqrt(sig_of(c, S) ** 2 + x @ cov @ x)]
        zs.append(row)
    zs = np.array(zs)
    ok = (abs(zs[:, 1]) <= 2) & (abs(zs[:, 3]) <= 2)
    i0, i4 = np.argmin(abs(PGRID)), np.argmin(abs(PGRID - 0.25))
    rng = "[%+.3f, %+.3f]" % (PGRID[ok].min(), PGRID[ok].max()) if ok.any() else "empty"
    zero = np.argmin(abs(zs[:, 3]))
    print("  %-3s |z_F|,|z_G|<=2 for p in %s ; z_G=0 at p=%+.3f ; p=0: zF=%+.2f zG=%+.2f ; "
          "p=1/4: zF=%+.2f zG=%+.2f" % (S, rng, PGRID[zero], zs[i0, 1], zs[i0, 3], zs[i4, 1], zs[i4, 3]))
    return zs


def solve_p(re3, P3):
    """Exact p for three points: (P3-P2)/(P2-P1) = (g3-g2)/(g2-g1). Returns nan if outside [-6,6]."""
    q = (P3[2] - P3[1]) / (P3[1] - P3[0])
    if not np.isfinite(q) or q <= 0:
        return np.nan

    def f(p):
        gg = g(p, re3)
        return (gg[2] - gg[1]) / (gg[1] - gg[0]) - q
    a, b = -6.0, 6.0
    if f(a) * f(b) > 0:
        return -np.inf if f(a) < 0 else np.inf
    return brentq(f, a, b, xtol=1e-12)


def main():
    rome = read_rome(sys.argv[1])
    ycs, ysha = read_y(sys.argv[2])
    print("== 1. Peaks (three-point quadratic in y+, window 5<=y+<=40)")
    for c in rome:
        print("  %-6s Re=%8.1f T=%6.2f  y+=%.3f P=%.5f  sigma S1/S2=%.4f/%.4f  %s %s" %
              (c["case"], c["re"], c["T"], c["yp"], c["P"], sig_of(c, "S1"), sig_of(c, "S2"), c["fn"], c["sha"]))
    for c in ycs:
        print("  %-6s Re=%8.1f           y+=%.3f P=%.5f  file s=%.5f" % (c["case"], c["re"], c["yp"], c["P"], c["s"]))
    print("  profiles.csv sha256 %s" % ysha)

    print("\n== 2. Noise-free controls (B-G Re grid, S2 sigmas)")
    re = np.array([c["re"] for c in rome]); s2 = np.array([sig_of(c, "S2") for c in rome])
    for ptrue in (0.0, 0.25, 0.5):
        ysyn = 8.0 + 0.7 * g(ptrue, re)
        chi = np.array([wls(design(p, re, np.zeros(6, int), 1), ysyn, s2)[2] for p in PGRID])
        print("  generated p=%.2f -> p_best=%+.3f chi2min=%.1e" % (ptrue, PGRID[np.argmin(chi)], chi.min()))

    print("\n== 3. Profile chi2 over p (grid %.1f..%.1f step 0.001)" % (PGRID[0], PGRID[-1]))
    chis = {}
    for S in ("S1", "S2", "S2b", "S3"):
        chis[S] = profile(rome, S, "Rome B-G", 1, np.zeros(6, int))
    for S in ("S1", "S2"):
        profile(rome[1:], S, "Rome C-G", 1, np.zeros(5, int))
        profile(rome[2:], S, "Rome D-G", 1, np.zeros(4, int))
    allc = rome + ycs
    grp = np.array([0] * 6 + [1] * 4)
    for S in ("S1", "S2", "S2b"):
        profile(allc, S, "Rome B-G + Y (2 offs)", 2, grp)
    sub = rome[1:] + ycs[1:]
    for S in ("S1", "S2"):
        profile(sub, S, "Rome C-G + Y998-5197", 2, np.array([0] * 5 + [1] * 3))
    noy998 = rome + [ycs[0]] + ycs[2:]
    for S in ("S1", "S2"):
        profile(noy998, S, "Rome B-G + Y w/o Y998", 2, np.array([0] * 6 + [1] * 3))
    print("  chi2(p) samples, Rome B-G:")
    for p in (-0.2, -0.1, 0.0, 0.1, 0.2, 0.25, 0.3, 0.4, 0.5, 0.75, 1.0):
        i = np.argmin(abs(PGRID - p))
        print("    p=%+.2f  " % p + "  ".join("%s %7.2f" % (S, chis[S][i]) for S in chis))

    print("\n== 3b. Sensitivity (S2 unless stated)")
    gm = [dict(c, P=c["Pgrid"]) for c in rome]
    profile(gm, "S2", "grid-max B-G", 1, np.zeros(6, int), extra=False)
    profile(gm[1:], "S2", "grid-max C-G", 1, np.zeros(5, int), extra=False)
    fp = [dict(c, P=9.0852) if c["case"] == "F" else c for c in rome]  # flowprop_2025.dat F value (record 36cb)
    profile(fp, "S2", "F=9.0852 B-G", 1, np.zeros(6, int), extra=False)
    profile(fp[1:], "S2", "F=9.0852 C-G", 1, np.zeros(5, int), extra=False)
    for S in ("S1", "S2"):
        profile(rome[:5], S, "Rome B-F (no G)", 1, np.zeros(5, int), extra=False)
        profile(rome[1:5], S, "Rome C-F (no G)", 1, np.zeros(4, int), extra=False)
        profile(rome[1:4] + rome[5:], S, "Rome C-E,G (no F)", 1, np.zeros(4, int), extra=False)
    for S in ("S1", "S2"):
        profile(ycs, S, "Y only 549-5197", 1, np.zeros(4, int), extra=False)

    print("\n== 4. Hold-out: fit B-E, predict F and G, as a function of p")
    for S in ("S1", "S2", "S2b"):
        holdout(rome, S)

    print("\n== 5. Local exponent from consecutive triplets (exact solve; MC with independent Gaussian errors)")
    rng = np.random.default_rng(20261226)
    for tri in [rome[i:i + 3] for i in range(4)] + [ycs[0:3], ycs[1:4]]:
        re3 = np.array([c["re"] for c in tri]); P3 = np.array([c["P"] for c in tri])
        p0 = solve_p(re3, P3)
        out = []
        for S in ("S1", "S2"):
            s3 = np.array([sig_of(c, S) for c in tri])
            draws = np.array([solve_p(re3, P3 + rng.normal(0, s3)) for _ in range(20000)])
            fin = draws[np.isfinite(draws)]
            nonmono = np.mean(np.isnan(draws))
            q = np.percentile(np.where(np.isnan(draws), -np.inf, draws), [2.5, 50, 97.5])
            out.append("%s: 95%% [%s, %s] (non-monotone %.1f%%) P(p<0)=%.3f P(p>1/4)=%.3f" % (
                S, "%+.2f" % q[0] if np.isfinite(q[0]) else "-inf", "%+.2f" % q[2] if np.isfinite(q[2]) else "+inf",
                100 * nonmono, np.mean(np.where(np.isnan(draws), -np.inf, draws) < 0),
                np.mean(np.where(np.isnan(draws), -np.inf, draws) > 0.25)))
        print("  %s%s%s: p=%+.3f | %s" % (tri[0]["case"], tri[1]["case"], tri[2]["case"], p0, " | ".join(out)))

    print("\n== 6. Monte Carlo calibration of the 95% LR interval (Rome B-G, Gaussian independent errors)")
    grp0 = np.zeros(6, int)
    P = np.array([c["P"] for c in rome])
    for S in ("S1", "S2"):
        s = np.array([sig_of(c, S) for c in rome])
        M = proj_mats(re, grp0, 1, s)
        for ptrue in (0.0, 0.25):
            beta, _, _ = wls(design(ptrue, re, grp0, 1), P, s)
            mu = design(ptrue, re, grp0, 1) @ beta
            Y = mu[:, None] + rng.normal(0, 1, (6, 4000)) * s[:, None]
            chi = np.einsum("pij,jr->pir", M, Y)
            chi = np.einsum("pir,pir->pr", chi, chi)
            cmin = chi.min(axis=0)
            it = np.argmin(abs(PGRID - ptrue)); io = np.argmin(abs(PGRID - (0.25 - ptrue)))
            cover = np.mean(chi[it] - cmin <= D95)
            excl_other = np.mean(chi[io] - cmin > D95)
            width = np.median(((chi - cmin) <= D95).sum(axis=0) * 0.001)
            print("  %-3s true p=%.2f: coverage %.3f ; excludes p=%.2f in %.3f ; median LR-set size %.2f"
                  " ; median chi2min %.2f" % (S, ptrue, cover, 0.25 - ptrue, excl_other, width, np.median(cmin)))


if __name__ == "__main__":
    main()
