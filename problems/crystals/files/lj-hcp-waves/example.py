"""Oblique 14-atom test for lj-hcp-waves. dainuofei, CC BY 4.0.
Run with the same Python as waves.py. With --json, write the data to stdout.
"""

import json
import sys
from fractions import Fraction as F
from itertools import product
from pathlib import Path

from flint import acb
from waves import CASES, A, Mat, a, assemble, bonds, h, prepare, require

H = ((-2, 1, 0), (-1, -1, 1), (1, 0, 2))
p = ((F(".979"), 0, 0), (F(".4895"), F(".837"), 0), (0, 0, F("1.59")))
shift = (F(1, 3), F(1, 3), F(1, 2))


def ball(t):
    return A(t.numerator) / t.denominator


units = (ball(p[0][0] / 2), ball(p[1][1] / 3), ball(p[2][2] / 2))


def displacement(r, s):
    return tuple(F(i % 7 - 3, 250) for i in (r + 2 * s, 2 * r + s, 3 * r + 4 * s))


def row(x, B):
    return tuple(sum(a * b for a, b in zip(x, col)) for col in zip(*B))


def det(B):
    a, b, c = B
    return sum(a[i] * (b[i - 2] * c[i - 1] - b[i - 1] * c[i - 2]) for i in range(3))


def data():
    require(
        det(H) == 7 and all(sum(row[i] * (i + 1) for i in range(3)) % 7 == 0 for row in H),
        "supercell",
    )
    B = [row(t, p) for t in H]
    atoms = []
    for r in range(7):
        for s in (0, 1):
            x = row((r + s * shift[0], s * shift[1], s * shift[2]), p)
            y = tuple(t + u for t, u in zip(x, displacement(r, s)))
            frac = [det(B[:k] + [y] + B[k + 1 :]) / det(B) for k in range(3)]
            require(row(frac, B) == y, "coordinates")
            atoms.append([str(t % 1) for t in frac])
    return {"cell": [list(map(str, v)) for v in B], "atoms": atoms}


def quotient(key):
    i, j, k = key
    e = k % 2
    n, l = (j - e) // 3, (k - e) // 2
    m = (i - n - e) // 2
    return (m + 2 * n + 3 * l) % 7, e


def vector_pairs(key, flip):
    """Transformed vectors, with sign reversed back for B starts."""
    dr, e = quotient(key)
    base = [t * u for t, u in zip(key, units)]
    for r in range(7):
        for s, sign in ((0, 1), (1, -1)):
            delta = offsets[dr, e, r, s, flip]
            yield [z + sign * t for z, t in zip(base, delta)]


def difference(dr, e, r, s, flip):
    # Changing the sign of the basis phase shifts the B-site field by 5 residues.
    u = displacement(r + flip * 5 * s, s)
    v = displacement(r + (1 - 2 * s) * dr + flip * 5 * (s ^ e), s ^ e)
    return tuple(y - x for x, y in zip(u, v))


offsets = {
    t: list(map(ball, difference(*t)))
    for t in product(range(7), range(2), range(7), range(2), range(2))
}


def fluctuation(key, flip):
    dr, e = quotient(key)
    return (
        sum(t * t for r, s in product(range(7), range(2)) for t in difference(dr, e, r, s, flip))
        / 28
    )


def complex_mode(l, s, phases, reverse=False):
    # The basis offset contributes 5/2 in quotient coordinates (1,2,3).
    v = [acb(0)] * 3
    for r in range(7):
        z = phases[(-l * (2 * r + (-5 if reverse else 5) * s)) % 14]
        for i, t in enumerate(displacement(r, s)):
            v[i] += z * t.numerator / t.denominator / 7
    return v


def from_modes():
    # Independent of the 14-origin sum below. Reuse the matrix routines in waves.py.
    table, K = prepare("harmonic")
    F0 = Mat(12, 1)
    for i, v in enumerate((2 * units[0] / a, 6 * units[1] / (A(3).sqrt() * a), units[2] / h)):
        F0[4 * i, 0] = v - 1
    # u has zero average on each sublattice.
    affine = (F0.transpose() * K * F0)[0, 0]
    phases = []
    for t in range(14):
        sn, cs = (A(t) / 7).sin_cos_pi()
        phases.append(acb(cs, sn))
    # p_l dot X = pi*l*(i+j+3*k)/7 for this quotient.
    groups = [[A(0)] * 6 for _ in range(14)]
    for (i, j, k), entries in table.items():
        r = (i + j + 3 * k) % 14
        require(r % 2 == k % 2, "bond parity")
        groups[r] = [x + y for x, y in zip(groups[r], entries)]
    total = [sum(v) for v in zip(*groups)]
    result = [affine, affine]
    for l in range(1, 7):
        blocks = [
            [sum(phases[l * r % 14] * groups[r][j] for r in range(e, 14, 2)) for j in range(6)]
            for e in (0, 1)
        ]
        matrix = assemble(total, *blocks, 0, 1)
        for flip in (0, 1):
            v = complex_mode(l, 0, phases)
            w = complex_mode(l, 1, phases, flip)
            amp = [(x + y) / 2 for x, y in zip(v, w)] + [(y - x) / acb(0, 2) for x, y in zip(v, w)]
            for attr in ("real", "imag"):
                q = Mat([[getattr(t, attr)] for t in amp])
                result[flip] += (q.transpose() * matrix * q)[0, 0]
    return result


def verify():
    comparison = json.loads(Path(__file__).with_name("example.json").read_text(encoding="ascii"))
    require(data() == comparison, "data file")
    aa = ab = bb = A(0)
    count = 0
    worst = A(0)
    direct = [A(0), A(0)]
    delta_g = F(0)
    for key, _, length, X in bonds():
        q = sum(t * t for t in X)
        # Radial and transverse eigenvalues of half the vector Hessian.
        radial = 78 / q**7 - 42 / q**4
        transverse = 6 / q**4 - 6 / q**7
        if length == 1:
            delta_g += fluctuation(key, 1) - fluctuation(key, 0)
        for flip in (0, 1):
            for Y in vector_pairs(key, flip):
                v = [y - x for x, y in zip(X, Y)]
                sq = sum(t * t for t in v)
                par = sum(x * t for x, t in zip(X, v)) ** 2 / q
                direct[flip] += radial * par + transverse * (sq - par)
                if length == 1 and not flip:
                    dev = sq / q
                    require(dev < A(1) / 256, "outside the 1/16 neighborhood")
                    worst = max(worst, dev.sqrt().upper())
                    aa += sum(t * t for t in Y)
                    ab += sum(x * y for x, y in zip(X, Y))
                    bb += q
                    count += 1
    require(count == 14 * 12 and ab > 0 and aa > 0, "count or scale")
    gap = (bb - ab**2 / aa) / (28 * 10)
    require(gap > A(".00026429") and worst < A(".041382"), "sample bounds")
    print("directed edges", count, "max relative change <=", worst.str(12))
    print("one tenth of minimum gradient sum per atom", gap.str(12))
    require(delta_g == F(3, 62500), "phase shift gradient change")
    cost = CASES["harmonic"][0]
    g = (aa - 2 * ab + bb) / 28
    modes = from_modes()
    for flip in (0, 1):
        direct[flip] /= 28
        err = modes[flip] + cost * (g + flip * ball(delta_g)) - direct[flip]
        require(err.contains(0) and abs(err) < A("1e-11"), "Fourier reconstruction")
        print(
            "flipped" if flip else "original",
            "finite harmonic coefficient",
            direct[flip].str(13),
            "seven modes minus direct",
            err.str(8),
        )
    raw = direct[1] - direct[0]
    penalized = modes[1] - modes[0]
    require(not raw.contains(0) and not penalized.contains(0), "wrong basis phase")
    print(
        "phase flip: delta G =",
        delta_g,
        "delta Q =",
        raw.str(12),
        "delta (Q-5.46 G) =",
        penalized.str(12),
    )


if __name__ == "__main__":
    if sys.argv[1:] == ["--json"]:
        print(json.dumps(data(), indent=2))
    else:
        verify()
