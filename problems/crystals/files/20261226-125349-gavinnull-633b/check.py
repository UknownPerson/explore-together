"""Independent exact (Fraction) recomputation of the three shell-displaced FCC witnesses,
and comparison with the tables D, k_q used in LJWitness.lean.  Python 3.9+, standard library.
usage: python check.py LJWitness.lean
Points: z in Z^3 with even coordinate sum and 1 <= q = |z|^2/2 <= Q, placed at lam_q z / sqrt(2),
lam_q = d0 + h m_q.  Physical squared distance = |lam z - lam' z'|^2 / 2.
"""
import ast
import re
import sys
from fractions import Fraction as F
from itertools import product
from math import isqrt, lcm


def shells(Q):
    L = isqrt(2 * Q)
    sh = {}
    for z in product(range(-L, L + 1), repeat=3):
        n = z[0] ** 2 + z[1] ** 2 + z[2] ** 2
        if sum(z) % 2 == 0 and 2 <= n <= 2 * Q:
            sh.setdefault(n // 2, []).append(z)
    return sh


def mults(occ):
    m = {}
    for q in occ:
        c = [m[p] * F(q - p - 1, q - p + 1) for p in occ if p < q and (q - p - 1) ** 2 <= 4 * p]
        m[q] = F(1) if q == 1 else max([F(0)] + c)
    return m


def V(s):
    return F(1) / s ** 6 - 2 / s ** 3


def run(Q, a, b, lean_tables, n, allpairs):
    d0, h = F(a, 1000), F(b, 1000)
    sh = shells(Q)
    occ = sorted(sh)
    m = mults(occ)
    lam = {q: d0 + h * m[q] for q in occ}
    half = sum(len(sh[q]) * V(q * lam[q] ** 2) for q in occ) / 2
    D = lcm(1000, *(x.denominator for x in lam.values()))
    print(f"witness {n}: Q={Q} d0={d0} h={h} shells={len(occ)} points={sum(map(len, sh.values()))}")
    print(f"  S/2 = {float(half):.12f}   S/2 < -8.617: {half < F(-8617, 1000)}")
    print(f"  min centre r^2 = {min(q * lam[q] ** 2 for q in occ)}  (d0^2 = {d0 ** 2})")
    # shell-pair bound (same reduction as the Lean lemma pair_bound)
    worst = min(lam[p] ** 2 * p + lam[q] ** 2 * q - lam[p] * lam[q] * min(p + q - 1, isqrt(4 * p * q))
                for p in occ for q in occ if p <= q)
    print(f"  shell-pair lower bound on r^2 = {worst}  >= d0^2: {worst >= d0 ** 2}")
    if allpairs:
        P = [(F(0), (0, 0, 0))] + [(lam[q], z) for q in occ for z in sh[q]]
        best = min(sum((x[0] * x[1][i] - y[0] * y[1][i]) ** 2 for i in range(3)) / 2
                   for k, x in enumerate(P) for y in P[k + 1:])
        print(f"  direct minimum over all {len(P) * (len(P) - 1) // 2} pairs: r^2 = {best}")
    if lean_tables:
        Dl, kl = lean_tables[n]
        same = Dl == D and [q for q, _ in kl] == occ and all(F(k) == D * lam[q] for q, k in kl)
        print(f"  Lean table (D, k_q) equals D*lam_q from this script: {same}")


if __name__ == "__main__":
    tables = {}
    if len(sys.argv) > 1:
        src = open(sys.argv[1], encoding="utf-8").read()
        for n in "123":
            Dl = int(re.search(rf"^def D{n} : Nat := (\d+)$", src, re.M).group(1))
            kl = ast.literal_eval(re.search(rf"^def kL{n} : List \(Nat × Int\) := (\[.*\])$", src, re.M).group(1))
            tables[n] = (Dl, kl)
    run(15, 972, 21, tables, "1", True)
    run(220, 981, 13, tables, "2", False)
    run(220, 970, 23, tables, "3", False)
