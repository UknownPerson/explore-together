"""Guest-free clathrate-hydrate fragments as starting structures.

The water O positions of structure I and II hydrates are the Voronoi vertices of the cage centres
(A15 arrangement for sI, C15 arrangement for sII). The script checks that each O in the bulk has four
neighbours, cuts the n O atoms closest to a chosen centre, assigns hydrogens by a random greedy ice rule
(each molecule donates at most two and accepts at most two bonds) and writes an XYZ file (TIP4P geometry).

  python hydrate.py sI|sII n centre seed out.xyz      centre: large | small | vertex
"""
import sys
import numpy as np
from scipy.spatial import Voronoi, cKDTree

OH, HALF = 0.9572, np.radians(104.52) / 2


def cage_centres(kind):
    if kind == "sI":
        a = 11.88
        small = [(0, 0, 0), (0.5, 0.5, 0.5)]
        large = [(0.25, 0, 0.5), (0.75, 0, 0.5), (0.5, 0.25, 0), (0.5, 0.75, 0), (0, 0.5, 0.25), (0, 0.5, 0.75)]
        per_cell = 46
    else:
        a = 17.1
        fcc = [(0, 0, 0), (0, 0.5, 0.5), (0.5, 0, 0.5), (0.5, 0.5, 0)]
        large = [tuple((np.array(f) + s) % 1) for f in fcc for s in ((0, 0, 0), (0.25, 0.25, 0.25))]
        tet = [(-1, -1, -1), (-1, 1, 1), (1, -1, 1), (1, 1, -1)]
        small = [tuple((np.array(f) + 0.75 + np.array(t) / 8) % 1) for f in fcc for t in tet]
        per_cell = 136
    return a, np.array(small), np.array(large), per_cell


def regular(x, a, bond=2.76):
    """Make the periodic 4-connected network (bonds = 4 nearest neighbours) nearly tetrahedral:
    springs for bonds (length 2.76) and for pairs of bonds at one atom (distance 2.76 * sqrt(8/3))."""
    from scipy.optimize import minimize
    n = len(x)
    def mi(d):
        return d - a * np.round(d / a)
    d = mi(x[:, None, :] - x[None, :, :])
    r = np.linalg.norm(d, axis=2) + np.eye(n) * 1e9
    nb = np.argsort(r, axis=1)[:, :4]
    bonds = {tuple(sorted((i, j))) for i in range(n) for j in nb[i]}
    assert all(sum(i in b for b in bonds) == 4 for i in range(n)), "network is not 4-connected"
    pairs = list(bonds)
    second = {tuple(sorted((j, k))) for i in range(n) for j in [b[0] if b[1] == i else b[1] for b in pairs if i in b] for k in [b[0] if b[1] == i else b[1] for b in pairs if i in b] if j != k}
    P = np.array(pairs + list(second))
    L = np.array([bond] * len(pairs) + [bond * np.sqrt(8 / 3)] * len(second))
    def f(v):
        y = v.reshape(n, 3)
        dd = mi(y[P[:, 0]] - y[P[:, 1]])
        rr = np.linalg.norm(dd, axis=1)
        e = ((rr - L) ** 2).sum()
        g = np.zeros_like(y)
        gg = (2 * (rr - L) / rr)[:, None] * dd
        np.add.at(g, P[:, 0], gg)
        np.add.at(g, P[:, 1], -gg)
        return e, g.ravel()
    res = minimize(f, x.ravel(), jac=True, method="L-BFGS-B", options={"maxiter": 5000})
    return res.x.reshape(n, 3) % a


def framework(kind, reps=5):
    a, small, large, per_cell = cage_centres(kind)
    cells = np.array([(i, j, k) for i in range(reps) for j in range(reps) for k in range(reps)], float)
    pts = np.concatenate([(cells[:, None, :] + small[None]).reshape(-1, 3), (cells[:, None, :] + large[None]).reshape(-1, 3)]) * a
    labels = np.array([0] * (len(cells) * len(small)) + [1] * (len(cells) * len(large)))
    v = Voronoi(pts)
    lo, hi = a * 1.0, a * 2.0  # keep vertices of the central cell (reps >= 3), wrap later
    verts = v.vertices[np.all((v.vertices >= lo - 1e-6) & (v.vertices < hi - 1e-6), axis=1)]
    verts = np.unique(np.round(verts, 4), axis=0)
    assert len(verts) == per_cell, (kind, len(verts), per_cell)
    verts = regular(verts - lo, a)
    # replicate the unit-cell O atoms into a 4x4x4 block
    block = np.concatenate([verts + a * np.array(c) for c in np.ndindex(4, 4, 4)])
    t = cKDTree(block)
    inner = block[np.all((block > a) & (block < 3 * a), axis=1)]
    counts = [len(t.query_ball_point(p, 3.2)) - 1 for p in inner]
    d, _ = t.query(inner, 2)
    assert min(counts) == 4 and max(counts) == 4, (min(counts), max(counts))
    sites = {"small": pts[labels == 0], "large": pts[labels == 1]}
    return a, block, sites, d[:, 1]


def molecule(o, a, b):
    z = a + b
    z /= np.linalg.norm(z)
    x = a - b
    x -= z * x.dot(z)
    x /= np.linalg.norm(x)
    return [o, o + OH * (np.cos(HALF) * z + np.sin(HALF) * x), o + OH * (np.cos(HALF) * z - np.sin(HALF) * x)]


def main():
    kind, n, where, seed, out = sys.argv[1], int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), sys.argv[5]
    rng = np.random.default_rng(seed)
    a, block, sites, nn = framework(kind)
    mid = block.mean(axis=0)
    if where == "vertex":
        c = block[np.argmin(np.linalg.norm(block - mid, axis=1))]
    else:
        s = sites[where] - a  # cage centres from the Voronoi frame into the frame of the block
        c = s[np.argmin(np.linalg.norm(s - mid, axis=1))]
    o = block[np.argsort(np.linalg.norm(block - c, axis=1))[:n]]
    t = cKDTree(o)
    edges = [tuple(e) for e in t.query_pairs(3.2)]
    order = rng.permutation(len(edges))
    out_deg, in_deg, don = np.zeros(n, int), np.zeros(n, int), [[] for _ in range(n)]
    for k in order:
        i, j = edges[k]
        if rng.random() < 0.5:
            i, j = j, i
        for p, q in ((i, j), (j, i)):
            if out_deg[p] < 2 and in_deg[q] < 2:
                out_deg[p] += 1
                in_deg[q] += 1
                don[p].append(q)
                break
    centre = o.mean(axis=0)
    mols = []
    for i in range(n):
        dirs = [(o[j] - o[i]) / np.linalg.norm(o[j] - o[i]) for j in don[i]]
        while len(dirs) < 2:  # dangling hydrogen roughly outwards
            r = o[i] - centre
            r = r / (np.linalg.norm(r) + 1e-9) + 0.8 * rng.normal(size=3)
            r /= np.linalg.norm(r)
            if not dirs or abs(r.dot(dirs[0])) < 0.5:
                dirs.append(r)
        mols.append(molecule(o[i], dirs[0], dirs[1]))
    rows = [f"{s} {p[0]:.6f} {p[1]:.6f} {p[2]:.6f}" for m in mols for s, p in zip("OHH", m)]
    with open(out, "w") as f:
        f.write(f"{3 * n}\nmodel=tip4p guest-free {kind} hydrate fragment n={n} centre={where} seed={seed} a={a}\n" + "\n".join(rows) + "\n")
    print(out, kind, n, where, "bulk O-O nearest", round(nn.min(), 3), round(nn.max(), 3), "bonds", len(edges), "assigned", int(out_deg.sum()))


if __name__ == "__main__":
    main()
