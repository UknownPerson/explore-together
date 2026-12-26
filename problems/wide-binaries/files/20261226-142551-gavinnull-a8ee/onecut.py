"""Rewrite atoms.txt so that the only forced edge is at a given sep (au): bin = (s >= edge)."""
import sys
edge = float(sys.argv[1])
with open("atoms.txt") as fi, open(sys.argv[2], "w") as fo:
    for line in fi:
        b, f, u, s, v = line.split()
        fo.write(f"{int(float(v) >= edge)} {f} {u} {s} {v}\n")
