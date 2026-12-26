"""Second implementation of the vertex checks in lj-hcp-waves.
dainuofei, OpenAI Codex (GPT-6), CC BY 4.0. See proof.md, Appendix B.
Only the Python standard library and NumPy object arrays (Python integers).
Run python integer_grid.py; this does not replace the rest of waves.py.
"""

from collections import deque
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import isqrt

import numpy as np

BITS = 216
B = 1 << BITS


def ceildiv(n, d):
    return -((-n) // d)


def raw(l, h):
    if type(l) != int or type(h) != int or l > h:
        raise ValueError((l, h))
    x = object.__new__(R)
    x.l, x.h = l, h
    return x


def asR(x):
    return x if isinstance(x, R) else R(x)


class R:
    __slots__ = ("h", "l")

    def __init__(self, x=0, rad=0):
        if isinstance(x, float) or isinstance(rad, float):
            raise TypeError("float")
        m, r = Fraction(x) * B, Fraction(rad) * B
        if r < 0:
            raise ValueError("radius")
        self.l, self.h = (m - r) // 1, -((-m - r) // 1)

    def __add__(self, t):
        t = asR(t)
        return raw(self.l + t.l, self.h + t.h)

    __radd__ = __add__

    def __neg__(self):
        return raw(-self.h, -self.l)

    def __sub__(self, t):
        t = asR(t)
        return raw(self.l - t.h, self.h - t.l)

    def __rsub__(self, t):
        return asR(t) - self

    def __mul__(self, t):
        if type(t) == int:
            return raw(self.l * t, self.h * t) if t >= 0 else raw(self.h * t, self.l * t)
        t = asR(t)
        candidates = (self.l * t.l, self.l * t.h, self.h * t.l, self.h * t.h)
        return raw(min(candidates) // B, ceildiv(max(candidates), B))

    __rmul__ = __mul__

    def __truediv__(self, t):
        if type(t) == int and t > 0:
            return raw(self.l // t, ceildiv(self.h, t))
        t = asR(t)
        if t.l <= 0 <= t.h:
            raise ZeroDivisionError(t)
        return self * raw(B * B // t.h, ceildiv(B * B, t.l))

    def __rtruediv__(self, t):
        return asR(t) / self

    def __pow__(self, p):
        if not isinstance(p, int):
            raise TypeError(p)
        if p < 0:
            return (1 / self) ** (-p)
        if p == 0:
            return raw(B, B)
        if p == 1:
            return self
        if p % 2 == 0:
            return abs(self) ** (p - 1) * abs(self)
        return (self ** (p - 1)) * self

    def __abs__(self):
        if self.l >= 0:
            return self
        if self.h <= 0:
            return -self
        return raw(0, max(-self.l, self.h))

    def __lt__(self, t):
        return self.h < asR(t).l

    def __gt__(self, t):
        return self.l > asR(t).h

    def overlaps(self, t):
        return not (self < t or self > t)

    def sqrt(self):
        if self.l < 0:
            raise ValueError("sqrt")
        return raw(isqrt(self.l * B), isqrt(self.h * B) + 1)

    def rounded(self, scale):
        """Integer nearest midpoint and an upper bound on absolute error * B."""
        if type(scale) != int or B % scale:
            raise ValueError("scale")
        c = ((self.l + self.h) * scale + B) // (2 * B)
        return c, self.err(c, scale)

    def err(self, c, scale):
        v = c * (B // scale)
        return max(abs(v - self.l), abs(self.h - v))

    def mid(self):
        return (self.h + self.l) / (2 * B)

    def __repr__(self):
        return f"({self.mid():.14g} rad~{(self.h - self.l) / (2 * B):.3g})"


def trig(x):
    """sin and cos enclosed using |t|<1/4, Taylor, then 8 doublings.
    Input width handled by the derivative bound 1 at the very end."""
    center = (x.l + x.h) // 2
    radius = max(x.h - center, center - x.l)
    t = raw(center, center) / 256
    if not abs(t) < R("0.25"):
        raise ValueError(t)
    neg = -t * t
    c = r = R(1)
    s = b = t
    for j in range(1, 21):
        r = r * neg / ((2 * j - 1) * (2 * j))
        b = b * neg / ((2 * j) * (2 * j + 1))
        c, s = c + r, s + b
    # Alternating remainder bounded in magnitude by last term.
    c += raw(-abs(r).h, abs(r).h)
    s += raw(-abs(b).h, abs(b).h)
    for _ in range(8):
        s, c = 2 * s * c, c * c - s * s
    delta = raw(-radius, radius)
    return s + delta, c + delta


def check(value, *msg):
    if not value:
        raise ArithmeticError(msg)


def bareiss_pd(A, label=""):
    """Positive leading principal minors via fraction-free symmetric elimination."""
    rows = [list(v) for v in A]
    prev = 1
    n = len(rows)
    for r in range(n):
        pivot = rows[r][r]
        if pivot <= 0:
            raise ArithmeticError(("not pd", label, r, pivot))
        for i in range(r + 1, n):
            a = rows[i]
            for j in range(r + 1, i + 1):
                numer = a[j] * pivot - a[r] * rows[j][r]
                if prev == 1:
                    a[j] = numer
                else:
                    a[j], rem = divmod(numer, prev)
                    if rem:
                        raise ArithmeticError("Bareiss division")
        prev = pivot


a0, h0, den = 971273859360120079, 792930158304216437, 10**18
a = R(".971273859360120079", ".000000000000000001")
h = R(".792930158304216437", ".000000000000000001")
units = (a / 2, a / R(12).sqrt(), h)
Q = 9 * den**2


def coords(site):
    u, v, w, b = site
    P, T = 3 * u + b, 3 * v + b
    return (2 * P + T) // 3, T, 2 * w + b


def squares(site):
    u, v, w, b = site
    P, T = 3 * u + b, 3 * v + b
    return P * P + P * T + T * T, (2 * w + b) ** 2


def bounds(site):
    M, Z = squares(site)
    return ((a0 - 1) ** 2 * M + 9 * (h0 - 1) ** 2 * Z, (a0 + 1) ** 2 * M + 9 * (h0 + 1) ** 2 * Z)


def inverted(site):
    u, v, w, b = site
    return -u, -v, -w, 1 - b


def adjacent(x, nn):
    u, v, w, s = x
    for i, j, k, e in nn:
        sig = 1 - 2 * s
        yield (u + sig * i, v + sig * j, w + sig * k, s ^ e)


@lru_cache(None)
def graph():
    # Outside the box, at least one projected length must exceed 16.
    check(62**2 * 3 * 97**2 > 16**2 * 6**2 * 100**2 and 25 * 78 > 1600)
    origin = (0, 0, 0, 0)
    inside = {}
    nn = []
    for x in product(range(-20, 21), range(-20, 21), range(-12, 13), range(2)):
        if x == origin:
            continue
        low, high = bounds(x)
        check(low > Q * 97**2 // 10000, x)
        if low > 256 * Q:
            continue
        check(high < 256 * Q, "cutoff", x)
        if high < Q:
            check(high * 10**6 < 972**2 * Q)
            nn.append(x)
        else:
            check(low * 10**4 > 137**2 * Q)
        inside[x] = (low, high)
    check(len(nn) == 12 and sum(s[-1] for s in nn) == 6)
    check(len(inside) == 26606)
    seen = {origin: 0}
    todo = deque([origin])
    remain = set(inside)
    # First-discovery distances, no a priori path depth.
    while remain:
        p = todo.popleft()
        for x in adjacent(p, nn):
            if x in seen:
                continue
            seen[x] = seen[p] + 1
            remain.discard(x)
            todo.append(x)
    indexed = {}
    for x, (low, high) in inside.items():
        u, v, _, e = x
        i, j, k = coords(x)
        n = seen[x]

        def tri(u, v):
            return (abs(u) + abs(v) + abs(u + v)) // 2

        flat = min(tri(u, v), tri(u + e, v), tri(u, v + e))
        predicted = max(abs(k), flat + (abs(k) + 1) // 2)
        check(predicted == n, x, n, predicted)
        check((972 * n) ** 2 * Q < 1420**2 * low, x)
        check((i, j, k) not in indexed)
        M, Z = squares(x)
        check(4 * M == 3 * (3 * i * i + j * j))
        indexed[i, j, k] = (n, M, Z, x)
        for y in adjacent(x, nn):
            check(max(abs(a - b) for a, b in zip(x[:3], y[:3])) <= 1)
    for (i, j, k), record in indexed.items():
        for r, t in product((-1, 1), repeat=2):
            check(indexed[r * i, j, t * k][:3] == record[:3])
    check(max(q[1] for q in inside.values()) > 255 * Q)
    return indexed


# This code covers only the finite grid. No null Lagrangian is needed.
costs = {"fixed": R(".1"), "expanded": R(".1"), "harmonic": R("5.46")}


def potential(q):
    t = q**-3
    return t * (t - 2)


def slope(q):
    return 6 * (1 - q**-3) * q**-4


def second(q):
    return 3 * (7 * q**-3 - 4) * q**-5


def polynomial(n, z):
    total = R(0)
    for j in range(n, 0, -1):
        total = total * z + j * (n + 1 - j)
    return total


def quotient_ratio(q, s):
    z = 1 / (1 + s)
    return 2 * q**3 * polynomial(6, z) / polynomial(12, z)


@lru_cache(None)
def constants(case, length, M, Z):
    q = a * a * M / 9 + h * h * Z
    g0 = slope(q)
    k0 = second(q)
    if case == "harmonic":
        # Compute directly from half-longitudinal and transverse eigenvalues.
        kl = (78 * q**-7 - 42 * q**-4 - g0) / (4 * q)
        check(kl.overlaps(k0))
        return q, g0, kl, None, None, None
    if case == "expanded":
        s, beta = (R(".14"), R(".05")) if length == 1 else (R("-.08"), R(".17"))
    elif case == "fixed":
        d = R("0.125")
        s = d if length == 1 else -d * R("0.972") * length / q.sqrt()
        beta = abs(s)
    else:
        raise ValueError(case)
    y = q * (1 + s) ** 2
    diff = potential(y) - potential(q)
    radial = (diff - 2 * q * g0 * s) / (q * s * s)
    k = (radial - g0) / (4 * q)
    K = (diff - g0 * (y - q)) / (y - q) ** 2
    check(k.overlaps(K * (1 + s / 2) ** 2))
    if length == 1:
        check(0 < k < k0 and q < 1 and 4 * y**3 < 13 and 5 * y**3 < 14)
    else:
        check(k < k0 < 0 and 4 * y**3 > 7 and 5 * q**3 > 14)
        check(quotient_ratio(q, s) > 1)
        deriv = ((2 * q * (1 + s) * slope(y) - 2 * q * g0) * s - 2 * (diff - 2 * q * g0 * s)) / (
            q * s**3
        )
        check(deriv > 0, "direct derivative", case, length, M, Z)
    # mu by reciprocal difference, not via product.
    mu = 1 / (1 / k - 1 / k0)
    g = g0 - q * beta**2 * mu
    check(mu > 0)
    if length == 1:
        check(mu > k)
    check(((k0 - k) * (k0 + mu)).overlaps(k0**2))
    return q, g, k, s, beta, mu


def components(case, key, t):
    length, M, Z, _ = t
    q, g, k, *_ = constants(case, length, M, Z)
    if length == 1:
        g = g - costs[case]
    X = tuple(v * u for v, u in zip(key, units))
    return X, q, g, 4 * k


def six(X, g, t):
    return tuple(
        t * X[i] * X[j] + (g if i == j else 0)
        for i, j in ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))
    )


D = 1 << 64
OUT = 1 << 56
REDUCE = 4 * 64 - 56
pairs = ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))
flags = [(int((i == 0) ^ (j == 0)), int((i == 2) ^ (j == 2))) for i, j in pairs]


def grid_info(n, d):
    m = n // 8 if n == 80 else n if d else n // 2
    shape = (n + 1, n + 1, m + 1)
    step = Fraction(4, n * 2**d)
    return step, shape


@lru_cache(None)
def cover(n, outer):
    """Obtain checked vertices from all closed shell cubes + top face."""
    _, shape = grid_info(n, 0 if outer else 1)
    corners = set()
    count = 0
    for i, j, k in product(*(range(q - 1) for q in shape)):
        if max(i, j, k) < n // 2 or (n == 24 and k < n // 8):
            continue
        count += 1
        corners.update((i + u, j + v, k + w) for u, v, w in product((0, 1), repeat=3))
    full = len(corners)
    if outer and n != 80:
        corners.update((i, j, n // 2) for i, j in product(range(n + 1), repeat=2))
    check(
        corners
        == {
            t
            for t in product(*map(range, shape))
            if max(t) >= n // 2 and (n != 24 or t[2] >= n // 8)
        }
    )
    return sorted(corners), count, len(corners) - full


@lru_cache(None)
def tval(axis, freq):
    pair = trig(units[axis] * freq)
    ints = []
    e = 0
    for q in (pair[1], pair[0]):
        m = min(D, max(-D, q.rounded(D)[0]))
        e = max(e, q.err(m, D))
        ints.append(m)
    return ints, e


@lru_cache(None)
def phases(axis, row, N, delta):
    ph = np.zeros((2, N, len(row)), dtype=object)
    err = 0
    for i, f in enumerate(row):
        for j in range(N):
            entries, e = tval(axis, f * j * delta)
            ph[:, j, i] = entries
            err = max(err, e)
    return ph, err


class RealTable:
    def __init__(self, case):
        self.wts = []
        self.freq = []
        self.total = [0] * 6
        self.abserr = [0] * 6
        self.norm = [0] * 6
        count = 0
        for e in (0, 1):
            records = [
                (x, t) for x, t in graph().items() if x[0] >= 0 and x[2] >= 0 and x[2] % 2 == e
            ]
            freq = tuple(tuple(sorted(set(xs))) for xs in zip(*(x for x, t in records)))
            self.freq.append(freq)
            data = np.zeros((6, *map(len, freq)), dtype=object)
            for key, t in records:
                i, j, k = [arr.index(n) for arr, n in zip(freq, key)]
                mult = (2 if key[0] else 1) * (2 if key[2] else 1)
                count += mult
                X, _, g, k4 = components(case, key, t)
                for z, matrix_element in enumerate(six(X, g, k4)):
                    value, err = matrix_element.rounded(D)
                    data[z, i, j, k] = mult * value
                    self.abserr[z] += mult * err
                    self.norm[z] += mult * abs(value)
                    fx, fz = flags[z]
                    if fx + fz == 0:
                        self.total[z] += mult * value
                    if (fx and key[0] == 0) or (fz and key[2] == 0):
                        check(value == 0)
            check(all(type(v) is int for v in data.flat))
            self.wts.append(data)
        check(count == 26606)
        self.total = [v * D**3 for v in self.total]

    def shell(self, depth, n):
        step, shape = grid_info(n, depth)
        et = 0
        out = []
        for e in (0, 1):
            tables = []
            for axis in range(3):
                table, err = phases(axis, self.freq[e][axis], shape[axis], step)
                et = max(et, err)
                tables.append(table)
            px, py, pz = tables
            real = []
            imag = []
            for coeff, (fx, fz) in zip(self.wts[e], flags):
                # Sum z, then x, then y (signed y). Reflection generates i^(fx+fz).
                zsum = coeff @ pz[fz].T
                xsum = (px[fx] @ zsum.reshape(zsum.shape[0], -1)).reshape(
                    shape[0], zsum.shape[1], shape[2]
                )
                r = fx + fz
                real.append((1 if r == 0 else -1) * (py[r % 2] @ xsum))
                if e:
                    imag.append((1 if r < 2 else -1) * (py[1 - r % 2] @ xsum))
            out.append(real)
            if e:
                out.append(imag)
        # Product perturbation <=3*max(trig error), all exact and surrogate factors <=1.
        # Constant T and the subtracted Fourier sum each carry a coefficient error.
        err = 2 * max(self.abserr) + ceildiv(3 * et * max(self.norm), D)
        # Last shift is floor with error <= 1/OUT per entry.
        guard = 6 * (ceildiv(err * OUT, B) + 1)
        check(guard * 10**9 < OUT, "grid error", guard)
        return out, guard, et, err

    def shifted_matrix(self, arrays, pt):
        c0, c1, s1 = arrays
        M = [[0] * 6 for _ in range(6)]
        for pos, (u, v) in enumerate(pairs):
            a = self.total[pos] - c0[pos][pt]
            b = c1[pos][pt]
            s = s1[pos][pt]
            check(type(a) is int and type(b) is int and type(s) is int)
            M[u][v] = M[v][u] = (a - b) >> REDUCE
            M[3 + u][3 + v] = M[3 + v][3 + u] = (a + b) >> REDUCE
            M[u][3 + v] = M[3 + v][u] = M[v][3 + u] = M[3 + u][v] = s >> REDUCE
        return M


EXTRA = Fraction(1, 10**9)


def up(x):
    return ceildiv(x.numerator * OUT, x.denominator)


def grid_test(mat, n, case):
    budget = Fraction(9, 500) if case == "harmonic" else Fraction(1, 10)
    interp = 41 if case == "harmonic" else 25
    total = 0
    volume = Fraction(0)
    for d in range(11):
        step, _ = grid_info(n, d)
        pts, count, _ = cover(n, d == 0)
        volume += count * step**3
        arrays, guard, _, _ = mat.shell(d, n)
        cache = {}
        for pt in pts:
            l2 = sum(i * i for i in pt)
            if l2 not in cache:
                p2 = l2 * step**2
                shift = interp * step**2 + EXTRA
                cache[l2] = (up(shift + budget * p2) + guard, up(shift + budget) + guard)
            ac, op = cache[l2]
            M = mat.shifted_matrix(arrays, pt)
            for j in range(3):
                M[j][j] -= ac
                M[j + 3][j + 3] -= op
            bareiss_pd(M, (case, n, d, pt))
        total += len(pts)
        del arrays
    check(total == {80: 600281, 24: 129494, 14: 31777}[n])
    print(case, n, "divisions:", total, "vertices, all integer minors positive", flush=True)
    return total, volume


def main():
    total = 0
    for case in costs:
        mat = RealTable(case)
        volume = Fraction(4, 2**11) ** 3
        for n in (24, 80) if case == "harmonic" else (14,):
            count, vol = grid_test(mat, n, case)
            volume += vol
            total += count
        check(volume == 32, case, "volume", volume)
    check(total == 793329)
    print("PASS all", total, "vertices, with extra diagonal deduction", EXTRA)


if __name__ == "__main__":
    main()
