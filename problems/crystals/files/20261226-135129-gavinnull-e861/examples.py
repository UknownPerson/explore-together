"""Independent check, part 3: exact tests of the finite configurations.
Python 3.9+, mpmath (angles are printed with mpmath interval arithmetic).
Usage: python examples.py [graphs-out-prefix]
"""
import sys
from fractions import Fraction as F
from itertools import combinations, product
import mpmath
from mpmath import iv

iv.dps = 40
A, B, C = F(469, 1000), F(530, 1000), F(-104, 1000)


def need(ok, msg):
    if not ok:
        raise SystemExit("FAILED: " + msg)


def dot(p, q):
    return sum(a * b for a, b in zip(p, q))


def sgnsq(p, q):
    # (cos angle) * |cos angle| as an exact rational
    d = dot(p, q)
    return F(d * abs(d), dot(p, p) * dot(q, q))


def ss(t):
    return t * abs(t)


def classify(pts, A, B, C):
    near, far, bad = [], [], []
    for (i, p), (j, q) in combinations(enumerate(pts), 2):
        z = sgnsq(p, q)
        if ss(A) <= z <= ss(B):
            near.append((i, j))
        elif -1 <= z <= ss(C):
            far.append((i, j))
        else:
            bad.append((i, j))
    return near, far, bad


def angle_range(pts):
    """interval enclosures (degrees) of min/max near angle and min far angle,
    near meaning cos>0, far meaning cos<0 (as in the record's tables)"""
    ang = []
    for p, q in combinations(pts, 2):
        c = iv.mpf(dot(p, q)) / iv.sqrt(iv.mpf(dot(p, p)) * iv.mpf(dot(q, q)))
        a = iv.atan2(iv.sqrt(1 - c * c), c) * 180 / iv.pi     # arccos enclosure
        ang.append((dot(p, q), a))
    pos = [a for d, a in ang if d > 0]
    neg = [a for d, a in ang if d < 0]
    lo = min(pos, key=lambda a: a.a)
    hi = max(pos, key=lambda a: a.b)
    fl = min(neg, key=lambda a: a.a)
    return lo, hi, fl, len(pos), len(neg)


def deg_cos(d):
    # interval for cos(d degrees), d given as decimal string
    return iv.cos(iv.mpf(d) * iv.pi / 180)


def in_deg_window(pts, a, b, c):
    """True iff every pair angle certainly lies in [a,b] U [c,180] (degrees);
    False iff some pair certainly lies outside; None if undecided."""
    ca, cb, cc = deg_cos(a), deg_cos(b), deg_cos(c)
    verdict = True
    for p, q in combinations(pts, 2):
        x = iv.mpf(dot(p, q)) / iv.sqrt(iv.mpf(dot(p, p)) * iv.mpf(dot(q, q)))
        inside = (x.a >= cb.b and x.b <= ca.a) or x.b <= cc.a
        # outside the union: cos strictly above cos a, or strictly between cos c and cos b
        outside = x.a > ca.b or (cc.b < x.a and x.b < cb.a)
        if inside:
            continue
        if outside:
            return False
        verdict = None
    return verdict


def fam(a, b, c, d, e, f, g, h, i):
    s = (-1, 1)
    return ([(a, x * b, 0) for x in s] + [(c, 0, x * d) for x in s]
            + [(e, x * f, y * g) for x, y in product(s, s)] + [(-h, x * i, 0) for x in s])


NINE = [(20, -56, 80), (-33, -94, 8), (10, 40, 91), (6, 86, -51), (4, 2, -100),
        (83, 26, -49), (-52, 81, 27), (-76, 34, -55), (89, 5, 46)]
A10 = fam(17, 27, 5, 3, 1, 17, 28, 7, 15)
B10 = fam(361, 500, 1633, 1000, 622, 6135, 10000, 9, 20)
C10 = [(3361744, -159447, 2161771), (1125213, 3295587, 1967994), (-2784515, 2056743, 2004068),
       (-2619746, -2054755, 2216961), (1053637, -3265352, 2056047), (3275440, 2063854, -1005981),
       (3213101, -2050795, -1212526), (-3882627, -204267, -939936), (1333878, 168898, -3767259),
       (-28323, 205705, 3994607)]
D10 = [(3419327, -153, 2075620), (1185556, 3297505, 1928968), (-2559995, 2297159, 2041931),
       (-2868034, -1843443, 2091912), (1032896, -3250392, 2089994), (3172084, -2114477, -1211143),
       (-3794271, 497602, -1164432), (-990959, 3529769, -1599603), (1645959, 958617, -3517367),
       (0, 0, 4000000)]
E10 = [(3358938, -108820, 2169261), (1110493, 3334203, 1910470), (-2801684, 2083183, 1952156),
       (-2630022, -2023945, 2233076), (1054817, -3228196, 2113317), (3267687, 2055163, -1048107),
       (3218227, -2062791, -1178097), (-3873374, -228376, -972016), (1318940, 103319, -3774881),
       (-44170, 271101, 3990558)]


def fmt(I):
    return "[%.7f, %.7f]" % (float(I.a) - 1e-7, float(I.b) + 1e-7)   # display only


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else None
    near, far, bad = classify(NINE, A, B, C)
    need(len(bad) == 0 and len(near) + len(far) == 36, "nine-point example")
    print("nine-point example: %d near, %d far, 0 outside the rational window" % (len(near), len(far)))
    lo, hi, fl, npos, nneg = angle_range(NINE)
    print("  near angles in", fmt(lo), "..", fmt(hi), " min far", fmt(fl))
    need(in_deg_window(NINE, "58", "62", "96") is True, "nine in [58,62]U[96,180]")
    # perturbations of the rational window by 1e-10 must lose the example
    e = F(1, 10 ** 10)
    for (a, b, c, lab) in [(A + 0, B - 0, C, "exact"), (A, B, C - e, "C-1e-10"), (A + e, B, C, "A+1e-10"),
                           (A, B - e, C, "B-1e-10")]:
        nr, fr, bd = classify(NINE, a, b, c)
        print("  window %-8s outside pairs: %d" % (lab, len(bd)))
    if out:
        with open(out + "_nine.txt", "w") as f:
            f.write(" ".join("%d-%d" % x for x in near) + "\n")
    for name, pts, win, claim in [("A10", A10, ("57", "63", "96"), None), ("B10", B10, ("60", "63", "108"), None),
                                  ("C10", C10, ("57.8787", "62", "96"), None),
                                  ("D10", D10, ("58", "62.536198", "96"), None),
                                  ("E10", E10, ("58", "62", "95.246665"), None)]:
        need(len(set(pts)) == 10, name + " distinct")
        lo, hi, fl, npos, nneg = angle_range(pts)
        w = in_deg_window(pts, *win)
        nr, fr, bd = classify(pts, A, B, C)
        w0 = in_deg_window(pts, "58", "62", "96")
        print("%s: %d cos>0 / %d cos<0 pairs; near %s..%s, min far %s; in [%s,%s]U[%s,180]: %s; "
              "pairs outside rational window: %d; in [58,62]U[96,180]: %s"
              % (name, npos, nneg, fmt(lo), fmt(hi), fmt(fl), win[0], win[1], win[2], w, len(bd), w0))
        if out and name == "A10":
            nearA = [(i, j) for (i, p), (j, q) in combinations(enumerate(pts), 2) if dot(p, q) > 0]
            with open(out + "_A10.txt", "w") as f:
                f.write(" ".join("%d-%d" % x for x in nearA) + "\n")
