"""Uniform HCP stability, dainuofei, OpenAI Codex (GPT-6), CC BY 4.0.
Run: python waves.py (Python 3.12, python-flint 0.9.0). See proof.md.
See reference.py for the stationary point. The bond and scaling estimates
adapt dainuofei, lj-four. No code or data files are imported from it.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from flint import acb, acb_mat, ctx
from flint import arb as A
from flint import arb_mat as Mat

ctx.prec = 160
ctx.threads = 1

# Physical lengths, checked by reference.py.
a = A("0.971273859360120079", "1e-18")
h = A("0.792930158304216437", "1e-18")
dx, dy, dz = a / 2, a * A(3).sqrt() / 6, h
R = 16
# (cost, tail allowance, rank-one correction, grid divisions, interpolation cost)
CASES = {
    "fixed": (A(".1"), A(".1"), A("1.8"), 14, 25),
    "expanded": (A(".1"), A(".1"), A("1.8"), 14, 25),
    "harmonic": (A("5.46"), A(".018"), A("10.34"), 24, 41),
}
DEPTHS = 11
TRI = [(i, j) for i in range(3) for j in range(i + 1)]


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def identity(n):
    b = Mat(n, n)
    for i in range(n):
        b[i, i] = 1
    return b


def positive(matrix, label):
    """Symmetric LDL^T using just the lower triangle. No interval may touch 0."""
    v = matrix.tolist()
    n = len(v)
    for i in range(n):
        d = v[i][i]
        require(d > 0, (label, "nonpositive or unresolved", i, d))
        for j in range(i + 1, n):
            f = v[j][i] / d
            for k in range(i + 1, j + 1):
                v[j][k] -= f * v[k][i]


def distance(m, n, k):
    pairs, odd = divmod(abs(k), 2)

    def steps(i, j):
        return max(abs(i), abs(j), abs(i + j))

    count = steps(m, n)
    if odd:
        count = min(count, steps(m + 1, n), steps(m, n + 1))
    return abs(k) + max(count - pairs, 0)


def bonds():
    """From one A site, x=dx*i, y=dy*j, z=dz*k. k odd leads to B."""
    for m, n, k in product(range(-2 * R, 2 * R + 1), repeat=3):
        odd = k % 2
        i, j = 2 * m + n + odd, 3 * n + odd
        H = 3 * i * i + j * j
        if not (H or k):
            continue
        # Discard by a > .97 and h > .78 before using balls.
        if 97**2 * H + 12 * 78**2 * k**2 > 120000 * R**2:
            continue
        length = distance(m, n, k)
        q = a**2 * H / 12 + h**2 * k**2
        if q > R**2:
            continue
        require(q < R**2 and q > A(".97") ** 2, "radius boundary or separation")
        if length == 1:
            require(q < A(".972") ** 2, "edge length")
        else:
            require(q > A("1.37") ** 2, "non-edge")
        yield (i, j, k), H, length, (dx * i, dy * j, dz * k)


def divided(n, q, y):
    return sum((n + 1 - j) / (q ** (n + 2 - j) * y**j) for j in range(1, n + 1))


@lru_cache(None)
def factors(H, height, length, case):
    q = a**2 * H / 12 + h**2 * height**2
    k0 = 21 / q**8 - 12 / q**5
    wp = 6 / q**4 - 6 / q**7
    if case == "harmonic":
        return q, wp, 4 * k0
    edge = length == 1
    if case == "expanded":
        rho = A(".14") if edge else A(".08")
        cap = A(".05") if edge else A(".17")
    else:
        require(case in ("fixed", "old"), "case")
        d = A(".12") if case == "old" else A(1) / 8
        rho = d if edge else d * A(".972") * length / q.sqrt()
        require(rho < d * A("1.42"), "finite stretch")
        cap = rho
    if edge:
        y = q * (1 + rho) ** 2
        require(q < 1 and 5 * y**3 < 14 and 4 * y**3 < 13, "near curvature")
    else:
        y = q * (1 - rho) ** 2
        require(4 * y**3 > 7 and 5 * q**3 > 14, "far curvature")
        z = 1 / (1 - rho)

        def p(n):
            return sum(j * (n + 1 - j) * z ** (j - 1) for j in range(1, n + 1))

        require(2 * q**3 * p(6) > p(12), "far radial derivative")
    k = divided(6, q, y) - 2 * divided(3, q, y)
    if edge:
        if case != "old":
            k *= (1 + rho / 2) ** 2
    else:
        k *= (1 - rho / 2) ** 2
    require(0 < k < k0 if edge else k < k0 < 0, "divided differences")
    mu = k * k0 / (k0 - k)
    g = wp - mu * cap**2 * q
    return q, g, 4 * k


def inputs():
    """Contain the displayed enclosures in the parameter table of lj-hcp-profile."""
    aa = A(".97127385936012007940938181").union(A(".97127385936012007940938182"))
    ca = A("1.63276330493770863796145041").union(A("1.63276330493770863796145042"))
    require(a.contains(aa) and h.contains(aa * ca / 2), "reference parameters")
    b = A(".48")
    C12 = sum(sum(t * t for t in x) ** -6 for _, _, _, x in bonds())
    C12 += 1 / (3 * b**3 * (R - b) ** 9)
    require(C12 < A("17.224"), "mass including tail")
    print("upper bound for the reference inverse twelfth moment", C12.str(13))
    print("reference intervals included")


def limit_test():
    # Two-step bond (m1,m2,k)=(-1,-1,1). At 13%, the sufficient
    # monotonicity inequality for its compressed radial quotient fails.
    q = 4 * a * a / 3 + h * h
    z = 1 / (1 - A(".13") * A(".972") * 2 / q.sqrt())

    def p(n):
        return sum(j * (n + 1 - j) * z ** (j - 1) for j in range(1, n + 1))

    ratio = 2 * q**3 * p(6) / p(12)
    require(ratio < 1, "13% monotonicity control")
    print("13% far monotonicity ratio", ratio.str(10))


def tail():
    require(A(".97") < a < A(".98") and A(".78") < h < A(".80"), "box")
    require(
        A.pi() / a < 4 and 2 * A.pi() / (a * A(3).sqrt()) < 4 and A.pi() / (2 * h) < 2, "wave box"
    )
    stairs = A(".972") / A(".78")
    slope = ((stairs / 2) ** 2 + A(4) / 3 * (A(".972") / A(".97")) ** 2).sqrt()
    ratio = slope + A(".972") * 7 / (6 * R)
    theta = A(".18")
    require(stairs < A("1.42") and ratio < A("1.42") and A("1.42") / 8 < theta, "tail path")
    b = A(".48")
    L6 = 1 / (b**3 * (R - b) ** 3)
    L8 = 3 * L6 / (5 * (R - b) ** 2)
    C = 2 * ((1 - theta) ** (-6) - 1 - 6 * theta) / theta**2
    for case, (_, budget, _, _, _) in CASES.items():
        c = A(42) if case == "harmonic" else C
        loss_a = 21 * c * L6 / 120
        loss_o = 42 * c * L8
        require(loss_a < budget and loss_o < budget, "tail coefficients")
        bounds = (".01778", ".01063") if case == "harmonic" else (".03161", ".01890")
        require(loss_a < A(bounds[0]) and loss_o < A(bounds[1]), "printed tail bounds")
        print(case, "tail coefficients", loss_a.str(11), loss_o.str(11))


def prepare(case):
    cost, _, _, _, interp = CASES[case]
    table = {}
    count = Counter()
    mom = [A(0) for j in range(5)]
    K = Mat(12, 12)
    W = Mat(3, 3)
    old = A(0)
    I = identity(3)
    for key, H, length, x in bonds():
        _, _, k = key
        e = k % 2
        q, g, t = factors(H, abs(k), length, case)
        if length == 1:
            g -= cost
        X = Mat([[u] for u in x])
        XX = X * X.transpose()
        M = g * I + t * XX
        table[key] = [M[u, v] for u, v in TRI]
        count[e, length == 1] += 1
        # |M| via the transverse and longitudinal eigenvalues.
        s, w = abs(g), abs(g + t * q)
        W += (q * s) * I + (w - s) * XX
        mag = max(s.upper(), w.upper())
        r = q.sqrt()
        for power in (2, 3, 4):
            mom[power] += mag * r**power
        B = Mat(3, 12)
        for u in range(3):
            for v in range(3):
                B[u, 3 * u + v] = x[v]
            B[u, 9 + u] = 2 * e
        K += B.transpose() * M * B / 2
        if case == "fixed":
            # F=e_y e_x^T, o=-e_x/2, old 12% support, no cost or tail.
            _, g0, t0 = factors(H, abs(k), length, "old")
            old += (g0 * (x[0] ** 2 + e) + t0 * (x[0] * (x[1] - e)) ** 2) / 2

    require(count[0, True] == count[1, True] == 6, "edge count")
    require(len(table) == 26606, "bond count")
    print(case, "bonds", len(table), "edge counts", count[0, True], count[1, True])
    if case == "fixed":
        require(abs(old + A(".087549428777")) < A("1e-10"), "old long-wave direction")
        print("old 12% shear", old.str(11))
    print("moments", *(m.str(10) for m in mom[2:]))
    require(mom[2] < 800 and mom[3] < 900 and mom[4] < 1200, "Taylor moments")
    positive(8 * interp * I - W, "interpolation")
    print("interpolation diagonal", *(W[i, i].str(10) for i in range(3)))
    return table, K


def origin(case, K):
    cost, budget, correction, _, _ = CASES[case]
    T = Mat(12, 9)
    for l, (i, j) in enumerate(TRI):
        T[3 * i + j, l] = 1
        T[3 * j + i, l] = 1
    for i in range(3):
        T[9 + i, 6 + i] = 1
    J = Mat(12, 12)
    for i, j in product(range(3), repeat=2):
        J[4 * i, 4 * j] += 1
        J[3 * i + j, 3 * j + i] -= 1
    G = K - budget * identity(12)
    positive(T.transpose() * G * T, "homogeneous strain plus optical")
    eta2 = A(3) * (A(4) / 2**DEPTHS) ** 2
    require(eta2 * (800 // 2 + 900 // 6) < A(".01"), "near cost")
    positive(G + correction * J - A(".01") * identity(12), "long waves")
    print("affine and long-wave matrices pass")
    if case == "harmonic":
        # The tail matrix is bounded above by 6*r^(-8)*I instead of 42*r^(-8)*I.
        t = A(".56")
        b = Mat([[0], [0], [0], [1], [0], [0], [0], [0], [0], [-t], [0], [0]])
        norm = a**2 * 2 + 12 * t**2
        upper = cost + ((b.transpose() * K * b)[0, 0] + budget * (1 + t * t) / 7) / norm
        require(upper < A("5.47"), "trial upper bound")
        print("shear trial upper expression", upper.str(12))


class Transform:
    """Separable sums over A->A or A->B, keeping all +/- frequencies."""

    def __init__(self, table, parity):
        keys = [key for key in table if key[2] % 2 == parity]
        self.freq = [sorted(set(row)) for row in zip(*keys)]
        index = [{v: i for i, v in enumerate(row)} for row in self.freq]
        mx, my, mz = map(len, self.freq)
        self.arr = acb_mat(mx, my * mz * 6)
        for key in keys:
            i, j, k = [b[v] for b, v in zip(index, key)]
            for l, m in enumerate(table[key]):
                self.arr[i, 6 * (j * mz + k) + l] = m

    def evaluate(self, step, shape):
        data = self.arr
        for j, (n, row, unit) in enumerate(zip(shape, self.freq, (dx, dy, dz))):
            if j:
                # Move next integer frequency axis to the rows.
                data = acb_mat(len(row), data.nrows() * data.ncols() // len(row), data.entries())
            P = acb_mat(n, len(row))
            for i, t in product(range(n), range(len(row))):
                s, c = (step * i * unit * row[t]).sin_cos()
                P[i, t] = acb(c, s)
            data = (P * data).transpose()
        # Now ordered by (one of six lower entries, p_x, p_y, p_z).
        return data.entries()


def assemble(total, aa, ab, pos, size):
    H = Mat(6, 6)
    for l, (i, j) in enumerate(TRI):
        u = aa[l * size + pos]
        v = ab[l * size + pos]
        require(u.imag.contains(0), "A-A parity")
        m = total[l] - u.real
        H[i, j] = H[j, i] = m - v.real
        H[i + 3, j + 3] = H[j + 3, i + 3] = m + v.real
        H[i, j + 3] = H[j + 3, i] = H[i + 3, j] = H[j, i + 3] = v.imag
    return H


def direct_test(table, p, H):
    """Independent of the tensor ordering and acoustic/optical block formula."""
    a0, o0 = [1, 3, -2], [2, -1, 4]
    a1 = [acb(t, -s) for t, s in zip(a0, o0)]
    b1 = [acb(t, s) for t, s in zip(a0, o0)]
    value = A(0)
    for (i, j, k), entries in table.items():
        phase = acb(0, p[0] * dx * i + p[1] * dy * j + p[2] * dz * k).exp()
        target = b1 if k % 2 else a1
        v = [phase * t - z for t, z in zip(target, a1)]
        for w, (r, s) in zip(entries, TRI):
            value += w * (v[r].conjugate() * v[s]).real * (1 if r == s else 2)
    col = Mat([[x] for x in a0 + o0])
    err = value / 2 - (col.transpose() * H * col)[0, 0]
    require(err.contains(0) and abs(err) < A("1e-9"), "direct comparison")
    flipped = Mat([[x] for x in a0 + [-t for t in o0]])
    wrong = value / 2 - (flipped.transpose() * H * flipped)[0, 0]
    require(not wrong.contains(0), "reversed relative phase should fail")


def shells(case, table, fine=False):
    _, budget, _, n, interp = CASES[case]
    even, odd = Transform(table, 0), Transform(table, 1)
    total = [sum(v) for v in zip(*table.values())]
    if fine:
        require(case == "harmonic", "fine strip")
        n = 80
    require(n % 2 == 0 and DEPTHS == 11, "half grid")
    # The two harmonic grids meet at z=s/8; nonlinears cover the entire shell.
    split = case == "harmonic"
    require(not split or n % 8 == 0, "strip boundary")
    lo_z = n // 8 if split and not fine else 0
    test = (51, 7, 1) if fine else (13, 8, 5)
    total_count = 0
    checks = 0
    for depth in range(DEPTHS):
        step = A(4) / (n * 2**depth)
        hi_z = n // 8 if fine else n if depth else n // 2
        shape = (n + 1, n + 1, hi_z + 1)
        aa = even.evaluate(step, shape)
        ab = odd.evaluate(step, shape)
        size = shape[0] * shape[1] * shape[2]
        count = 0
        for index, pt in enumerate(product(*map(range, shape))):
            if max(pt) < n // 2 or pt[2] < lo_z:
                continue
            H = assemble(total, aa, ab, index, size)
            if case == "fixed" and depth == 7 and pt == (0, 7, 0):
                coarse_control(H, 7 * step)
            if depth in (0, 5, 10) and pt == test:
                direct_test(table, [step * t for t in pt], H)
                checks += 1
            p2 = step**2 * sum(t * t for t in pt)
            for i in range(6):
                H[i, i] -= budget * (p2 if i < 3 else 1) + interp * step**2
            positive(H, (depth, pt))
            count += 1
        outer = (n + 1) ** 2 * (hi_z + 1 - lo_z)
        removed = (n // 2) ** 2 * (min(hi_z + 1, n // 2) - lo_z)
        require(count == outer - removed, "vertex count")
        total_count += count
        del aa, ab
        print("depth", depth, "vertices", count, "pass", flush=True)
    require(checks == 3, "direct check count")
    expect = (600281 if fine else 129494) if split else 31777
    require(total_count == expect, "total vertices")
    print(case, "divisions", n, "vertices checked", total_count)


def scaling():
    """Exact secant/Jensen comparison in the free-scale argument."""
    d = F(1, 16)
    D = F("1.42") * d
    far = {6: F(".18"), 12: F(".025")}
    for n, mass in far.items():
        require(1 - 12 / (F(".972") ** n * F("17.224")) < mass, "non-edge mass")
    T = d + far[12] * (D - d)

    def bound(n):
        def secant(r, x):
            return ((r + x) / (1 + r) ** n + (r - x) / (1 - r) ** n) / (2 * r)

        delta = max(0, *(secant(D, x) - secant(d, x) for x in (-D, D)))
        a0 = secant(d, 0) + far[n] * delta
        b0 = secant(d, 1) - secant(d, 0)
        k = (18 - n) // 2
        c = 1 + d * d + far[18 - n] * (D * D - d * d)
        require(c > 2 * T and b0 < 0, "domain")
        critical = -(b0 * c + 2 * k * a0) / (2 * b0 * (k + 1))
        return max((a0 + b0 * m) * (c + 2 * m) ** k for m in (-T, critical, T) if abs(m) <= T)

    lo, split, hi = map(F, (".935", "1.05", "1.07"))
    require(bound(6) * lo**6 < 1 and bound(12) < hi**6, "optimal scale")
    require(lo * (1 - d) > 1 - F(1, 8) and split * (1 + d) < 1 + F(1, 8), "fixed")
    require(hi * (1 + d) - 1 < F(".14"), "expanded near")
    require((hi * d) ** 2 - (split - 1) ** 2 < F(".05") ** 2, "negative projection")
    require(hi * (1 + D) - 1 < F(".17") and split * (1 - D) > 1 - F(".08"), "expanded far")
    print("scale at 1/16: 0.935 < multiplier < 1.07, both branches pass")


def lift_control():
    """Extending the small-p test to arbitrary F at high p is too strong."""
    U = Mat([[3, -2, -1], [-1, -2, 2], [-2, 3, 0]])
    o = Mat([[1], [-2], [0]])
    J = sum(U[i, i] * U[j, j] - U[i, j] * U[j, i] for i in range(3) for j in range(3))
    total = A("1.8") * J
    for key, H, length, x in bonds():
        e = key[2] % 2
        _, g, k4 = factors(H, abs(key[2]), length, "fixed")
        X = Mat([[z] for z in x])
        M = g * identity(3) + k4 * (X * X.transpose())
        phi2 = 2 * x[0] + x[1] + x[2]
        v = phi2.sinc() * (U * X) + (2 * e * phi2.cos()) * o
        total += (v.transpose() * M * v)[0, 0] / 2
        if not e:
            total += 2 * phi2.sin() ** 2 * (o.transpose() * M * o)[0, 0]
    require(total < -48, "unrestricted gradient control")
    print("unrestricted gradient at (4,2,2)", total.str(11))


def graph_test(table):
    """Alternate enumeration in doubled x and sixths of the y coordinate."""
    flat = ((2, 0), (1, 3), (-1, 3))
    steps = [(s * i, s * j, 0) for s in (-1, 1) for i, j in flat]
    stairs = [(i, j, s) for s in (-1, 1) for i, j in [(1, 1), (-1, 1), (0, -2)]]
    start = (0, 0, 0)
    front = [start]
    seen = {start: 0}
    for depth in range(1, 25):
        after = []
        for i, j, k in front:
            sign = 1 if k % 2 == 0 else -1
            for u, v, w in steps + stairs:
                point = (i + sign * u, j + sign * v, k + w)
                if point not in seen:
                    seen[point] = depth
                    after.append(point)
        front = after
    inside = set()
    for key, d in seen.items():
        if not d:
            continue
        i, j, k = key
        r2 = (dx * i) ** 2 + (dy * j) ** 2 + (dz * k) ** 2
        if r2 > R**2:
            continue
        inside.add(key)
        n = (j - k % 2) // 3
        m = (i - n - k % 2) // 2
        require(2 * m + n + k % 2 == i and 3 * n + k % 2 == j, "graph coordinates")
        require(distance(m, n, k) == d, "shortest path")
    require(inside == set(table), "graph coverage")
    print("BFS matches all retained bonds and lengths")


def coarse_control(H, p):
    # The same vertex is shared by 12 and 14 subdivisions at depth 7.
    B = H - 25 * (p / 6) ** 2 * identity(6)
    for i in range(6):
        B[i, i] -= A(".1") * (p**2 if i < 3 else 1)
    bad = B[0, 0] - p * B[0, 3] + (p / 2) ** 2 * B[3, 3]
    require(bad < A("-9e-6"), "coarser interpolation control")
    try:
        positive(B, "must reject")
    except ArithmeticError:
        print("coarse grid rejected, value", bad.str(10))
    else:
        raise ArithmeticError("accepted negative direction")


def patch_constants():
    # Maximum Frobenius norm squared of the interpolated displacement gradient
    # is at most (2 + (1.25)^2) d^2. A rotation subtracted after averaging
    # has operator distance from I at most 1.5*d when d=1/20.
    d = F(1, 20)
    s = 2 + F("1.25") ** 2
    require(F(".972") / F(".78") < F("1.25"), "vertical slope")
    require(s * d**2 < 1 and 1 - 2 * s * d**2 > F(".98"), "rotation angle")
    require(s / F("1.98") < F("1.5") ** 2 and F("2.5") * d == F(1, 8), "rotation bound")
    reach = (4 + A("1.25") ** 2).sqrt() + 2 * A(".98") / (A(3).sqrt() * A(".97"))
    require(reach < 4, "box path")
    print("free-boundary constants pass")


def main():
    inputs()
    limit_test()
    patch_constants()
    scaling()
    tail()
    for case in CASES:
        table, K = prepare(case)
        if case == "fixed":
            graph_test(table)
            lift_control()
            spin = K[1, 1] + K[3, 3] - 2 * K[1, 3]
            require(spin < A("-2.32"), "non-rank-one control")
            print("skew direction before rank-one correction", spin.str(12))
        origin(case, K)
        shells(case, table)
        if case == "harmonic":
            shells(case, table, fine=True)
    print("direct complex sums agree at 12 vertices, all phase flips detected")
    print("PASS")


if __name__ == "__main__":
    main()
