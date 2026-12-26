"""Rigid-body relaxation (numpy, own L-BFGS) of the n=200 frames for non-standard TIP4P parameters.
usage: relax.py frames.xyz q d sigma eps out.json i0 i1 -> relaxes the 200-molecule frames i0..i1-1 (file order),
prints fixed and relaxed energies and ice cores, and writes them with the relaxed coordinates to out.json.
"""
import sys, math
import numpy as np
import water

K = 1389.3526


def frames(path, n):
    lines = open(path, encoding="utf-8").read().splitlines()
    labels = [lines[i + 1].split("label=")[1] for i in range(len(lines)) if lines[i].strip().isdigit()]
    for lab, (_, mols) in zip(labels, water.read(path)):
        if len(mols) == n:
            yield lab, np.array([water.rigid(m)[0] for m in mols])


def egrad(x, q, d, A, C):
    """x (n,3,3) O,H,H. Energy and generalized gradient (n,6): d/d(shift), d/d(small rotation about O)."""
    n = len(x)
    O, H = x[:, 0], x[:, 1:]
    zr = H.sum(1) - 2 * O
    zn = np.linalg.norm(zr, axis=1)
    M = O + d * zr / zn[:, None]
    s = np.concatenate([H[:, 0], H[:, 1], M])
    c = np.concatenate([np.full(n, q), np.full(n, q), np.full(n, -2 * q)])
    mol = np.tile(np.arange(n), 3)
    D = s[:, None] - s[None]
    r2 = (D ** 2).sum(-1)
    same = mol[:, None] == mol[None]
    r2[same] = 1.0
    inv = 1 / np.sqrt(r2)
    e = K * c[:, None] * c[None] * inv
    e[same] = 0
    E = e.sum() / 2
    F = ((e * inv * inv)[:, :, None] * D).sum(1)  # force on each site
    DO = O[:, None] - O[None]
    R2 = (DO ** 2).sum(-1)
    np.fill_diagonal(R2, 1.0)
    r6 = R2 ** -3
    lj = A * r6 * r6 - C * r6
    np.fill_diagonal(lj, 0)
    E += lj.sum() / 2
    g = (12 * A * r6 * r6 - 6 * C * r6) / R2
    np.fill_diagonal(g, 0)
    FO = (g[:, :, None] * DO).sum(1)
    Fs = F.reshape(3, n, 3)  # H1, H2, M
    ftot = FO + Fs.sum(0)
    arms = np.stack([H[:, 0] - O, H[:, 1] - O, M - O])
    torque = np.cross(arms, Fs).sum(0)
    return E, np.concatenate([-ftot, -torque], axis=1)


def rotate(v, w):
    a = np.linalg.norm(w, axis=1)[:, None]
    nz = a[:, 0] > 1e-14
    k = np.zeros_like(w); k[nz] = w[nz] / a[nz]
    c, s = np.cos(a), np.sin(a)
    out = v * c + np.cross(k, v) * s + k * (k * v).sum(-1, keepdims=True) * (1 - c)
    out[~nz] = v[~nz]
    return out


def move(x, step):
    st = step.reshape(-1, 6)
    t, w = st[:, :3], st[:, 3:]
    O = x[:, 0] + t
    return np.stack([O, O + rotate(x[:, 1] - x[:, 0], w), O + rotate(x[:, 2] - x[:, 0], w)], axis=1)


def lbfgs(x, f, tol=1e-5, limit=20000, m=20):
    e, g = f(x); g = g.ravel()
    hist = []
    for it in range(limit):
        if np.abs(g).max() < tol:
            break
        d = -g.copy(); al = []
        for s, y, r in reversed(hist):
            a = r * s @ d; al.append(a); d -= a * y
        if hist:
            s, y, r = hist[-1]; d *= 1 / (r * y @ y)
        for (s, y, r), a in zip(hist, reversed(al)):
            b = r * y @ d; d += (a - b) * s
        slope = d @ g
        if slope >= 0:
            d, hist, slope = -g, [], -g @ g
        size = min(1.0, 0.1 / np.abs(d).max())
        while size > 1e-14:
            step = size * d
            xn = move(x, step)
            en, gn = f(xn); gn = gn.ravel()
            if en <= e + 1e-4 * size * slope + 1e-11:
                break
            size /= 2
        else:
            break
        y = gn - g; sy = step @ y
        if sy > 1e-14:
            hist = hist[-(m - 1):] + [(step, y, 1 / sy)]
        x, e, g = xn, en, gn
    return x, e, np.abs(g).max(), it


def main():
    """usage: relax.py frames.xyz q d sigma eps out.json i0 i1  (relax the n=200 frames with index i0..i1-1)"""
    import json
    path = sys.argv[1]
    q, d, sg, ep = map(float, sys.argv[2:6])
    out, i0, i1 = sys.argv[6], int(sys.argv[7]), int(sys.argv[8])
    A, C = 4 * ep * sg ** 12, 4 * ep * sg ** 6
    f = lambda x: egrad(x, q, d, A, C)
    water.MODELS["probe"] = (q, d, A, C)
    rows = []
    for lab, x in list(frames(path, 200))[i0:i1]:
        e0 = f(x)[0]
        core0 = len(water.ice(x.tolist())[1])
        xr, e, gmax, it = lbfgs(x, f)
        rep = water.report(xr.tolist(), "probe")
        rows.append({"label": lab, "fixed": e0, "core0": core0, "relaxed": e, "water_py": rep["energy"], "maxgrad": gmax, "iters": it,
                     "core": rep["core"], "errors": rep["errors"], "xyz": np.round(xr, 10).tolist()})
        print(f"{lab}: fixed {e0:.5f} (core {core0}) -> relaxed {e:.6f} water.py {rep['energy']:.6f} maxgrad {gmax:.1e} iters {it} core {rep['core']}", flush=True)
    json.dump({"q": q, "d": d, "sigma": sg, "eps": ep, "rows": rows}, open(out, "w"))


if __name__ == "__main__":
    main()
