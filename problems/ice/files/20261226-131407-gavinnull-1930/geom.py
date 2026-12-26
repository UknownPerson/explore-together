"""Geometric comparison of all relaxed n=200 endpoints from relax.py, and endpoints.xyz with every one of them.
usage: geom.py r0.52.json r0.518.json ...   For each charge and class (ice core >= water.CORE or not) every member is
compared with the class's first member by sorted interatomic distances (O-O, and all O/H atoms), which do not depend
on molecule order, rotation or translation. Control: the same measure between the two class representatives.
"""
import sys, json
import numpy as np
import water


def dists(xyz):
    x = np.array(xyz)
    O, A = x[:, 0], x.reshape(-1, 3)
    i, j = np.triu_indices(len(O), 1)
    k, l = np.triu_indices(len(A), 1)
    return np.sort(np.linalg.norm(O[i] - O[j], axis=1)), np.sort(np.linalg.norm(A[k] - A[l], axis=1))


lines = []
for js in sys.argv[1:]:
    data = json.load(open(js))
    rows, q = data["rows"], data["q"]
    reps = []
    for c in (False, True):
        cl = [r for r in rows if (r["core"] >= water.CORE) == c]
        ref = dists(cl[0]["xyz"])
        doo = dall = 0.0
        for r in cl[1:]:
            d = dists(r["xyz"])
            doo, dall = max(doo, np.abs(d[0] - ref[0]).max()), max(dall, np.abs(d[1] - ref[1]).max())
        es = [r["relaxed"] for r in cl]
        reps.append(ref)
        print(f"q={q} {'ice' if c else 'no ice'}: {len(cl)} endpoints, cores {sorted(set(r['core'] for r in cl))}, "
              f"E spread {max(es) - min(es):.1e} kJ/mol, max sorted-distance difference O-O {doo:.1e} A, all atoms {dall:.1e} A")
    print(f"q={q} control, ice vs no-ice representatives: O-O {np.abs(reps[0][0] - reps[1][0]).max():.2f} A, "
          f"all atoms {np.abs(reps[0][1] - reps[1][1]).max():.2f} A")
    for r in rows:
        lines += [str(600), f"n=200 q={q} d={data['d']} sigma={data['sigma']} eps={data['eps']} E={r['relaxed']:.6f} kJ/mol "
                  f"core={r['core']} relaxed from {r['label']}"]
        lines += [f"{a} {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}" for m in r["xyz"] for a, p in zip("OHH", m)]
open("endpoints.xyz", "w", encoding="utf-8").write("\n".join(lines) + "\n")
