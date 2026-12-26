"""Numerical check (Monte Carlo, not a proof) of the Crofton identities used in record kelvin-n-cap:
   mean number of vertices of a random plane section  m_bar = pi*Lambda/M,
   D = 2M - (pi/3)Lambda = (M/3)(6 - m_bar),  and  Lambda >= 3M/pi (every section has >= 3 vertices).
Planes: u uniform on S^2, t uniform on [-R, R]; only planes meeting P are kept (this is the
invariant measure dH restricted to planes meeting P)."""
import json, sys, itertools
import numpy as np
from scipy.spatial import ConvexHull, HalfspaceIntersection

rng = np.random.default_rng(12345)


def edges_of(V):
    hull = ConvexHull(V)
    # merge coplanar triangles into faces by their (rounded) plane equations
    eq = np.round(hull.equations, 9)
    keys = {}
    for i, e in enumerate(map(tuple, eq)):
        keys.setdefault(e, []).append(i)
    faces = list(keys.values())
    face_of = {}
    for fi, tris in enumerate(faces):
        for t in tris:
            face_of[t] = fi
    normals = [hull.equations[f[0], :3] for f in faces]
    E = {}
    for t, simplex in enumerate(hull.simplices):
        for a, b in itertools.combinations(sorted(simplex), 2):
            E.setdefault((a, b), set()).add(face_of[t])
    out = []
    for (a, b), fs in E.items():
        if len(fs) == 2:
            f1, f2 = fs
            alpha = np.pi - np.arccos(np.clip(np.dot(normals[f1], normals[f2]), -1, 1))
            out.append((a, b, alpha))
    return hull, out


def analyse(name, V, nplanes=400000):
    V = np.asarray(V, float)
    hull, E = edges_of(V)
    V = V * (1 / hull.volume) ** (1 / 3)
    hull, E = edges_of(V)
    A = hull.area
    lam = sum(np.linalg.norm(V[a] - V[b]) for a, b, _ in E)
    M = 0.5 * sum(np.linalg.norm(V[a] - V[b]) * (np.pi - al) for a, b, al in E)
    D = 2 * M - np.pi / 3 * lam
    c = V.mean(0)
    R = np.max(np.linalg.norm(V - c, axis=1))
    u = rng.normal(size=(nplanes, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
    t = rng.uniform(-R, R, nplanes)
    sd = (V - c) @ u.T - t                    # signed distances, vertices x planes
    pos = sd > 0
    hit = pos.any(0) & (~pos).any(0)
    P = np.array([[a, b] for a, b, _ in E])
    m = (pos[P[:, 0]] != pos[P[:, 1]]).sum(0)[hit]
    frac = hit.mean()
    Mmc = frac * 2 * R * 2 * np.pi            # measure of planes meeting P: (1/2)*4pi*2R*frac
    se = m.std() / np.sqrt(m.size)
    print("%-28s S=%.6f Lambda=%.4f M=%.4f D=%+.4f | pi*Lam/M=%.4f  MC mean m=%.4f+-%.4f  min m=%d  MC M=%.3f"
          % (name, A, lam, M, D, np.pi * lam / M, m.mean(), se, m.min(), Mmc))


cube = list(itertools.product([-1, 1], repeat=3))
tet = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
to = set()
for p in itertools.permutations([0, 1, 2]):
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            to.add(tuple(p_ for p_ in np.array([0, s1 * 1, s2 * 2])[list(p)]))
needle = [(x, y, z) for z in (0, 50) for x, y in [(0, 0), (1, 0), (0.5, np.sqrt(3) / 2)]]
dodec = []
phi = (1 + 5 ** 0.5) / 2
dodec += list(itertools.product([-1, 1], repeat=3))
for a, b in itertools.product([-1, 1], repeat=2):
    dodec += [(0, a / phi, b * phi), (a / phi, b * phi, 0), (a * phi, 0, b / phi)]
for name, V in [("cube", cube), ("regular tetrahedron", tet), ("truncated octahedron", list(to)),
                ("regular dodecahedron", dodec), ("triangular prism 1x1x50", needle)]:
    analyse(name, V)
if len(sys.argv) > 1:
    d = json.load(open(sys.argv[1]))
    hs = np.hstack([np.array(d["normals"]), -np.array(d["h"])[:, None]])
    Vx = HalfspaceIntersection(hs, np.zeros(3)).intersections
    analyse("13-face D>=0 (parent rec.)", Vx)
