"""Describe water clusters: hydrogen bonds, primitive rings and interior molecules.

  python analyze.py FILE.xyz ...

Hydrogen bonds as in water.py (O-O < 3.5 A, O-H...O angle > 150 degrees). Rings are the primitive rings
(no shortcut through the graph) of size 3 to 8 in the undirected hydrogen-bond graph. A molecule is
interior if its O lies more than 2.5 A inside every face plane of the convex hull of all O atoms.
"""
import sys
import numpy as np
from scipy.spatial import ConvexHull


def read(path):
    lines = open(path).read().split("\n")
    n = int(lines[0])
    xyz = np.array([[float(v) for v in l.split()[1:4]] for l in lines[2:2 + n]])
    return xyz.reshape(-1, 3, 3)


def hbonds(m):
    o = m[:, 0]
    out = set()
    for i in range(len(m)):
        for h in m[i, 1:]:
            for j in range(len(m)):
                if i == j:
                    continue
                d = np.linalg.norm(o[i] - o[j])
                a, b = o[i] - h, o[j] - h
                if d < 3.5 and a.dot(b) / np.linalg.norm(a) / np.linalg.norm(b) < -np.cos(np.radians(30)):
                    out.add((i, j))
    return out


def rings(n, edges, maxsize=8):
    adj = [set() for _ in range(n)]
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)
    # all-pairs shortest paths by BFS (small graphs)
    dist = np.full((n, n), 99, int)
    for s in range(n):
        dist[s, s] = 0
        front = [s]
        while front:
            nxt = []
            for a in front:
                for b in adj[a]:
                    if dist[s, b] == 99:
                        dist[s, b] = dist[s, a] + 1
                        nxt.append(b)
            front = nxt
    found = set()
    def walk(path):
        a = path[-1]
        for b in adj[a]:
            if b == path[0] and len(path) >= 3:
                if path[1] < path[-1]:
                    found.add(tuple(path))
            elif b > path[0] and b not in path and len(path) < maxsize:
                walk(path + [b])
    for s in range(n):
        walk([s])
    count = {}
    for r in found:
        k = len(r)
        if all(dist[r[i], r[j]] == min(abs(i - j), k - abs(i - j)) for i in range(k) for j in range(i + 1, k)):
            count[k] = count.get(k, 0) + 1
    return count


def main():
    print("| File | n | H-bonds | molecules with 2 donated + 2 accepted | interior | rings 3/4/5/6/7/8 | Rg (A) |")
    print("|---|---|---|---|---|---|---|")
    for path in sys.argv[1:]:
        m = read(path)
        n = len(m)
        hb = hbonds(m)
        don, acc = np.zeros(n, int), np.zeros(n, int)
        for i, j in hb:
            don[i] += 1
            acc[j] += 1
        full = int(((don == 2) & (acc == 2)).sum())
        o = m[:, 0]
        hull = ConvexHull(o)
        depth = (-(hull.equations[:, :3] @ o.T + hull.equations[:, 3:4])).min(axis=0)
        inner = int((depth > 2.5).sum())
        r = rings(n, {tuple(sorted(e)) for e in hb})
        rg = float(np.sqrt(((o - o.mean(0)) ** 2).sum(1).mean()))
        print(f"| {path.split('/')[-1]} | {n} | {len(hb)} | {full} | {inner} | {'/'.join(str(r.get(k, 0)) for k in range(3, 9))} | {rg:.2f} |")


if __name__ == "__main__":
    main()
