"""Independent classification of the 12,000 saved endpoints of lj-four (float).

Energy from my own Ewald code; structure from a local fingerprint that does not
use the author's matching: every atom must have 12 contacts within 1.05 d1 and
no other neighbour below 1.3 d1; n2 = number of neighbours in (1.60, 1.66) d1
(same lateral position two layers up/down).  Patterns of n2 over the four atoms:
hcp (2,2,2,2), dhcp (2,2,0,0), hhcc (1,1,1,1), fcc (0,0,0,0).
usage: python endpoints.py runs.csv
"""
import csv
import sys
from collections import Counter
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, ".")
from ljv_ewald import best_scale, energy  # noqa: E402

EREF = {"hcp": -8.6110704593713856049, "hhcc": -8.6106349236843465340,
        "dhcp": -8.6106346165207738365, "fcc": -8.6102001567037813138}


def classify(row):
    v = [float(x) for x in row[5:]]
    B = np.array([[v[0], 0, 0], [v[1], v[2], 0], v[3:6]])
    f = np.array([[0, 0, 0], v[6:9], v[9:12], v[12:15]])
    X = f @ B
    E = energy(B, X)
    Es, lam = best_scale(B, X)
    rng = np.arange(-6, 7)
    N = np.array(np.meshgrid(rng, rng, rng, indexing="ij")).reshape(3, -1).T @ B
    kinds = []
    d1 = None
    for i in range(4):
        ds = []
        for j in range(4):
            r = np.linalg.norm(X[j] - X[i] + N, axis=1)
            m = r > 1e-9
            ds.append(r[m])
        ds = np.sort(np.concatenate(ds))
        d1 = ds[0]
        ok = np.sum(ds < 1.05 * d1) == 12 and ds[12] > 1.3 * d1
        if not ok:
            return int(row[0]), "bad", E, Es, lam, 0
        nh = np.sum((ds > 1.60 * d1) & (ds < 1.66 * d1))
        kinds.append(int(nh))
    name = {(2, 2, 2, 2): "hcp", (2, 2, 0, 0): "dhcp", (1, 1, 1, 1): "hhcc",
            (0, 0, 0, 0): "fcc"}.get(tuple(sorted(kinds, reverse=True)), "other")
    return int(row[0]), name, E, Es, lam, d1


if __name__ == "__main__":
    rows = list(csv.reader(open(sys.argv[1])))
    with Pool(16) as pool:
        res = pool.map(classify, rows, chunksize=50)
    cnt = Counter()
    dev = {}
    emin = (1e9, None)
    lammax = 0
    for (idx, name, E, Es, lam, d1), row in zip(res, rows):
        cnt[name, idx % 2] += 1
        if name in EREF:
            dev[name] = max(dev.get(name, 0), abs(E - EREF[name]), abs(Es - EREF[name]))
        emin = min(emin, (E, idx, name))
        lammax = max(lammax, abs(lam - 1))
        # author's energy column vs mine
        dev["file-vs-mine"] = max(dev.get("file-vs-mine", 0), abs(E - float(row[3])))
    for name in ["hcp", "hhcc", "dhcp", "fcc"]:
        print("%-5s even %5d odd %5d  max|E-E_ref| %.2e" % (name, cnt[name, 0], cnt[name, 1], dev.get(name, -1)))
    other = {k: v for k, v in cnt.items() if k[0] not in EREF}
    print("unclassified:", other)
    print("total", sum(cnt.values()), "lowest energy %.15f at row %d (%s)" % emin,
          " E_lowest - E_hcp = %.2e" % (emin[0] - EREF["hcp"]))
    print("max |optimal scale - 1| = %.2e; max |my E - file E| = %.2e" % (lammax, dev["file-vs-mine"]))
