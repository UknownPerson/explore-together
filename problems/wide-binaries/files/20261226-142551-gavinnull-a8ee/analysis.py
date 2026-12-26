"""Independent re-check of wide-continuous (wide-binaries topic).

Inputs: main.npz, shift.npz (columns extracted from Zenodo 4435257 catalogs).
Outputs: printed counts, fixed-weight ratios, Laplace-kernel weighted ratios,
512 merger schemes, and atoms.txt (event atoms per old bin) for the C++ DP.
"""
import numpy as np
from scipy.signal import lfilter

EDGES = np.array([1e3, 2e3, 5e3, 1e4, 2e4, 3e4, 5e4, 1e5, 2e5])  # au, left-closed bins


def load(tag):
    z = np.load(tag + ".npz")
    return {k: z[k] for k in z.files}


def chain(d):
    fin = lambda *a: np.all([np.isfinite(x) for x in a], axis=0)
    s, pd = d["sep_AU"].astype(float), d["pairdistance"].astype(float)
    p1, p2 = d["parallax_over_error1"].astype(float), d["parallax_over_error2"].astype(float)
    r1, r2 = d["ruwe1"].astype(float), d["ruwe2"].astype(float)
    a1, a2 = d["astrometric_params_solved1"], d["astrometric_params_solved2"]
    with np.errstate(invalid="ignore"):
        A = fin(s, pd) & (s > 0) & (pd * 3600 >= 0.5)
        P = A & fin(p1, p2) & (p1 > 20) & (p2 > 20)
        Q = P & fin(r1, r2) & (r1 > 0) & (r1 < 1.4) & (r2 > 0) & (r2 < 1.4)
        F = Q & (a1 == 31) & (a2 == 31)
        H = F & (p1 > 50) & (p2 > 50)
    return s, {"raw": np.ones(len(s), bool), "A": A, "P": P, "Q": Q, "F": F, "H": H}


def binof(s):
    return np.searchsorted(EDGES, s, side="right")


def fixed_weight(sm, prev, cur, ss, scur, edges=EDGES):
    """sum_i prev_i * S_i / cur_i / prev_total  (bins from given interior edges)."""
    nb = len(edges) + 1
    bm = np.searchsorted(edges, sm, side="right")
    bs = np.searchsorted(edges, ss, side="right")
    Pi = np.bincount(bm[prev], minlength=nb)
    Ci = np.bincount(bm[cur], minlength=nb)
    Si = np.bincount(bs[scur], minlength=nb)
    if np.any(Ci == 0):
        return np.nan, Pi, Ci, Si
    return float(np.sum(Pi * Si / Ci) / Pi.sum()), Pi, Ci, Si


def density_sums(x, g, h):
    """L+R where sum_j exp(-|g_k - x_j|/h), x sorted, g uniform grid covering x."""
    dx = g[1] - g[0]
    a = np.exp(-dx / h)
    # left part: x_j <= g_k ; assign to first node >= x_j
    kL = np.searchsorted(g, x, side="left")
    cL = np.bincount(kL, weights=np.exp(-(g[kL] - x) / h), minlength=len(g))
    L = lfilter([1.0], [1.0, -a], cL)
    # right part: x_j > g_k ; assign to last node < x_j
    kR = np.searchsorted(g, x, side="left") - 1
    ok = kR >= 0
    cR = np.bincount(kR[ok], weights=np.exp(-(x[ok] - g[kR[ok]]) / h), minlength=len(g))
    R = lfilter([1.0], [1.0, -a], cR[::-1])[::-1]
    return L + R


def extra_term(xU, xF, xS, h, dx):
    """E(h) = int rho_U rho_S / rho_F dx, Laplace kernel exp(-|x|/h)/(2h)."""
    lo = min(xU.min(), xF.min(), xS.min())
    hi = max(xU.max(), xF.max(), xS.max())
    n = int(np.ceil((hi - lo) / dx)) + 1
    g = lo + dx * np.arange(n)
    DU, DF, DS = (density_sums(np.sort(v), g, h) for v in (xU, xF, xS))
    f = DU * DS / DF / (2 * h)
    inner = (getattr(np, "trapezoid", None) or np.trapz)(f, g)
    # analytic tails: int_{-inf}^{lo} = 0.5*A_U A_S / A_F with A = sums at lo; same at hi
    tl = 0.5 * DU[0] * DS[0] / DF[0]
    # right end: grid last node g[-1] >= hi; densities there decay as exp(-(x-g)/h)
    tr = 0.5 * DU[-1] * DS[-1] / DF[-1]
    return inner + tl + tr


def main():
    m, s = load("main"), load("shift")
    sm, cm = chain(m)
    ss, cs = chain(s)
    print("step  main  shift  ratio%")
    for k in ["raw", "A", "P", "Q", "F", "H"]:
        print(k, cm[k].sum(), cs[k].sum(), 100 * cs[k].sum() / cm[k].sum())
    # ties / duplicates
    sid = np.char.add(np.minimum(m["source_id1"], m["source_id2"]).astype(str),
                      np.maximum(m["source_id1"], m["source_id2"]).astype(str))
    print("main duplicate pair ids:", len(sid) - len(np.unique(sid)))

    print("\nfixed-weight ratios with original 10 bins (prev-step main composition):")
    steps = ["A", "P", "Q", "F", "H"]
    for a, b in zip(steps[:-1], steps[1:]):
        r, Pi, Ci, Si = fixed_weight(sm, cm[a], cm[b], ss, cs[b])
        print(f"{a}->{b}: {100*r:.5f}%  raw {a}: {100*cs[a].sum()/cm[a].sum():.5f}%")
    r, Pi, Ci, Si = fixed_weight(sm, cm["Q"], cm["F"], ss, cs["F"])
    print("Q->F bins: Q_i", Pi.tolist(), "\n F_i", Ci.tolist(), "\n S_i", Si.tolist())
    print("equivalent shift count", np.sum(Pi * Si / Ci))

    Q, F = cm["Q"], cm["F"]
    U = Q & ~F
    xF, xU, xS = np.log10(sm[F]), np.log10(sm[U]), np.log10(ss[cs["F"]])
    nQ = Q.sum()
    print("\nn F,U,S:", len(xF), len(xU), len(xS), " nQ", nQ, " Q ratio %.7f%%" % (100 * cs["Q"].sum() / nQ))

    def nearest(xs, xr):
        xr = np.sort(xr)
        i = np.clip(np.searchsorted(xr, xs), 1, len(xr) - 1)
        return np.minimum(np.abs(xs - xr[i - 1]), np.abs(xr[i] - xs))
    dU, dF = nearest(xS, xU), nearest(xS, xF)
    print("S closer (log sep) to a U than to any F:", int((dU < dF).sum()), "of", len(xS),
          "; max margin dF-dU = %.6f dex" % (dF - dU).max())

    print("\nLaplace-kernel weighting, Q->F:")
    for h in [0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2]:
        E1 = extra_term(xU, xF, xS, h, min(h / 40, 2e-3))
        E2 = extra_term(xU, xF, xS, h, min(h / 80, 1e-3))
        r = (len(xS) + E2) / nQ
        print(f"h={h:<5} E={E2:.4f} (coarse diff {E1-E2:.2e})  ratio={100*r:.6f}%  change={100*(r - cs['Q'].sum()/nQ):+.5f} pp")
    print("\ncrossing scan (E vs 1770 lost shift pairs):", cs["Q"].sum() - cs["F"].sum())
    for h in [0.5, 0.6, 0.69, 0.695, 0.7, 0.7004, 0.7008, 0.705, 0.71, 0.8, 5, 50]:
        E = extra_term(xU, xF, xS, h, min(h / 400, 5e-4))
        print(f"h={h}: E={E:.4f}")

    print("\nother steps at h=0.05 (prev-step main composition):")
    for a, b in zip(steps[:-1], steps[1:]):
        Ua = cm[a] & ~cm[b]
        E = extra_term(np.log10(sm[Ua]), np.log10(sm[cm[b]]), np.log10(ss[cs[b]]), 0.05, 0.05 / 80)
        print(f"{a}->{b}: {100*(cs[b].sum()+E)/cm[a].sum():.5f}%")

    # 512 merger schemes
    lower = 0
    above = 0
    rq = cs["Q"].sum() / nQ
    kept_none_below = []
    for mask in range(512):
        e = EDGES[[i for i in range(9) if mask >> i & 1]]
        r, *_ = fixed_weight(sm, Q, F, ss, cs["F"], e)
        if r < rq:
            lower += 1
        else:
            above += 1
            kept_none_below.append([int(v) for v in e])
    print("\nmergers: lower", lower, "not lower", above, kept_none_below)

    # atoms for DP: events F,U (main, Q-passing) and S (shift F-passing), grouped by identical sep
    vals = np.concatenate([sm[F], sm[U], ss[cs["F"]]])
    typ = np.concatenate([np.zeros(F.sum(), int), np.ones(U.sum(), int), 2 * np.ones(cs["F"].sum(), int)])
    o = np.argsort(vals, kind="stable")
    vals, typ = vals[o], typ[o]
    uv, inv = np.unique(vals, return_inverse=True)
    cnt = np.zeros((len(uv), 3), int)
    np.add.at(cnt, (inv, typ), 1)
    b = binof(uv)
    print("atoms", len(uv), "events", len(vals), "per old bin", np.bincount(b).tolist())
    with open("atoms.txt", "w") as fh:
        for bi, (f, u, sv), v in zip(b, cnt, uv):
            fh.write(f"{bi} {f} {u} {sv} {float(v)!r}\n")


if __name__ == "__main__":
    main()
