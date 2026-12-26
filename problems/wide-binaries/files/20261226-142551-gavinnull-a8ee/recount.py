"""Recount an optimal partition from raw sep_AU values (independent of atom bookkeeping).
usage: recount.py cutsfile [forced edges: old|10000]"""
import sys, numpy as np
from analysis import load, chain, EDGES

m, s = load("main"), load("shift")
sm, cm = chain(m)
ss, cs = chain(s)
cuts = np.loadtxt(sys.argv[1], ndmin=1)
mode = sys.argv[2] if len(sys.argv) > 2 else "old"
forced = EDGES if mode == "old" else np.array([float(mode)])
edges = np.unique(np.concatenate([forced, cuts]))
nb = len(edges) + 1
Q, F = cm["Q"], cm["F"]
U = Q & ~F
bF = np.bincount(np.searchsorted(edges, sm[F], side="right"), minlength=nb)
bU = np.bincount(np.searchsorted(edges, sm[U], side="right"), minlength=nb)
bS = np.bincount(np.searchsorted(edges, ss[cs["F"]], side="right"), minlength=nb)
print("bins", nb, "min F per bin", bF.min(), "bins with F<9:", int((bF < 9).sum()))
eq = bS.sum() + np.sum(bU * bS / bF)
print("equivalent shift count %.6f  ratio %.6f%%  (Q: %d -> %.6f%%)" % (eq, 100 * eq / Q.sum(), cs["Q"].sum(), 100 * cs["Q"].sum() / Q.sum()))
