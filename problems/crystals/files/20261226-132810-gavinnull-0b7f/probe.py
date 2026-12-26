"""Float probes of the lj-four local bound with the independent Ewald code.

Stage 1, for each stacking and each index-(4/p) sublattice: gradient at the
reference (should vanish), finite-difference Hessian, lambda_min(H/2, G).
Stage 2: adversarial search inside the edge-vector constraint set
 - 'fix' : minimise (E - E_ref)/N   (claim: >= c)
 - 'free': minimise E*_best-scale - E_ref (claim: >= 0), scaling direction projected out.
Not a proof; looks for counterexamples.
"""
import json
import sys
from multiprocessing import Pool

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, ".")
from ljv_ewald import best_scale, energy, hnfs, stack, supercell  # noqa: E402

REFS = json.load(open("refs.json"))
SIG = np.array([(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)], float)
GW = np.array([1, 1, 1, 2, 2, 2] + [1] * 9, float)
CLAIM = {"hcp": 2.15, "hhcc": 1.00, "dhcp": 0.99, "fcc": 0.48}


def Smat(z):
    s = z[:6]
    return np.array([[s[0], s[3], s[4]], [s[3], s[1], s[5]], [s[4], s[5], s[2]]])


def model(name, Mi):
    r = REFS[name]
    a = r["a"]
    cell, X = stack(name, a, a * np.array(r["t"]))
    p = len(X)
    M = hnfs(4 // p)[Mi]
    C, A, labels = supercell(cell, X, M)
    # label 0..3 ordering as returned; edges
    edges = []
    Cinv = np.linalg.inv(C)
    fr = A @ Cinv
    A = (fr - np.floor(fr)) @ C
    rng = np.arange(-4, 5)
    N = np.array(np.meshgrid(rng, rng, rng, indexing="ij")).reshape(3, -1).T
    for i in range(4):
        for j in range(4):
            V = A[j] - A[i] + N @ C
            r = np.linalg.norm(V, axis=1)
            for k in np.nonzero((r < 0.98) & (r > 1e-9))[0]:
                edges.append((i, j, V[k]))
    assert len(edges) == 48, len(edges)
    # linear maps v_e = J_e z
    J = []
    for i, j, Xe in edges:
        Je = np.zeros((3, 15))
        for col in range(15):
            z = np.zeros(15)
            z[col] = 1
            S = Smat(z)
            w = z[6:].reshape(3, 3)
            u = SIG @ w
            Je[:, col] = S @ Xe + u[j] - u[i]
        J.append((np.linalg.norm(Xe), Je))
    return C, A, J


def deform(C, A, z):
    S = Smat(z)
    u = SIG @ z[6:].reshape(3, 3)
    T = np.eye(3) + S
    return C @ T, A @ T + u


def Nnorm(z):
    return np.sum(GW * z * z)


def stage1(args):
    name, Mi = args
    C, A, J = model(name, Mi)
    E0 = energy(C, A)
    f = lambda z: energy(*deform(C, A, z))
    h = 1e-5
    g = np.array([(f(h * e) - f(-h * e)) / (2 * h) for e in np.eye(15)])
    h = 2e-4
    H = np.zeros((15, 15))
    I = np.eye(15)
    for i in range(15):
        for j in range(i, 15):
            H[i, j] = H[j, i] = (f(h * (I[i] + I[j])) - f(h * (I[i] - I[j])) - f(h * (-I[i] + I[j]))
                                 + f(-h * (I[i] + I[j]))) / (4 * h * h)
    gs = 1 / np.sqrt(GW)
    w, V = np.linalg.eigh(gs[:, None] * (H / 2) * gs[None, :])
    vec = gs[:, None] * V[:, :3]
    return name, Mi, E0, float(np.max(np.abs(g))), float(w[0]), vec.T.tolist()


def smax(J, d, rho0):
    return min(rho0 * L / np.linalg.norm(Je @ d) for L, Je in J if np.linalg.norm(Je @ d) > 1e-14)


def stage2(job):
    name, Mi, mode, rho0, start, seed = job
    C, A, J = model(name, Mi)
    E0 = energy(C, A)
    sc = np.zeros(15)
    sc[:3] = 1 / np.sqrt(3)

    def obj(d, frac=1.0):
        d = np.asarray(d, float)
        if mode == "free":
            d = d - np.dot(GW * d, sc) * sc
        nd = np.sqrt(Nnorm(d))
        if nd < 1e-12:
            return 1e3
        d = d / nd
        z = frac * smax(J, d, rho0) * d
        if mode == "fix":
            return (energy(*deform(C, A, z)) - E0) / Nnorm(z)
        return best_scale(*deform(C, A, z))[0] - E0

    rng = np.random.default_rng(seed)
    d0 = np.array(start) if start is not None else rng.standard_normal(15)
    r = minimize(obj, d0, method="Powell", options={"maxfev": 1500, "xtol": 1e-4, "ftol": 1e-10})
    vals = [obj(r.x, fr) for fr in (0.25, 0.5, 0.75, 1.0)]
    return name, Mi, mode, rho0, float(r.fun), [float(v) for v in vals]


if __name__ == "__main__":
    combos = [(n, Mi) for n, d in (("hcp", 2), ("hhcc", 1), ("dhcp", 1), ("fcc", 4)) for Mi in range(len(hnfs(d)))]
    with Pool(16) as pool:
        s1 = pool.map(stage1, combos)
        lam = {}
        for name, Mi, E0, g, w0, vecs in s1:
            lam[(name, Mi)] = (w0, vecs)
        summ = {}
        for name, Mi, E0, g, w0, vecs in s1:
            s = summ.setdefault(name, [1e9, 0, 0])
            s[0] = min(s[0], w0)
            s[1] = max(s[1], g)
            s[2] = E0
        for name, (w0, g, E0) in summ.items():
            print("stage1 %-5s E_ref=%.15f max|grad|=%.2e min lambda(H/2,G)=%.4f (claimed c=%.2f)"
                  % (name, E0, g, w0, CLAIM[name]), flush=True)
        jobs = []
        seed = 1
        for (name, Mi) in combos:
            vecs = lam[(name, Mi)][1]
            specs = [("fix", 0.11), ("free", 0.05)]
            if name == "hcp":
                specs += [("fix", 0.12), ("free", 0.055)]
            for mode, rho0 in specs:
                starts = [v for v in vecs[:2]] + [list(-np.array(v)) for v in vecs[:2]] + [None] * 3
                for st in starts:
                    jobs.append((name, Mi, mode, rho0, st, seed))
                    seed += 1
        res = pool.map(stage2, jobs, chunksize=1)
    best = {}
    for name, Mi, mode, rho0, fun, vals in res:
        key = (name, mode, rho0)
        cur = min([fun] + vals)
        if key not in best or cur < best[key][0]:
            best[key] = (cur, Mi, vals)
    for key in sorted(best):
        name, mode, rho0 = key
        cur, Mi, vals = best[key]
        what = "min (E-E_ref)/N" if mode == "fix" else "min E*-E_ref"
        print("stage2 %-5s %-4s rho0=%.3f %s = %.6g (sublattice %d; at 1/4..1 of boundary: %s)"
              % (name, mode, rho0, what, cur, Mi, ", ".join("%.4g" % v for v in vals)), flush=True)
    print("jobs", len(jobs))
