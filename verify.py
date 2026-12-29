"""Finite checks for the symmetric eight-vertex argument. Python 3.8+, stdlib.
No test extrapolates to infinite size or verifies an analytic estimate.
Use --csv to regenerate the diagnostic table in the script directory.
"""

import cmath as cm
import csv
import math as ma
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache, reduce
from itertools import product
from math import cos, cosh, exp, log, pi, sinh
from operator import mul
from pathlib import Path


def signs(n):
    return list(product((1, -1), repeat=n))


def weight(l, d, r, u, w):
    a, b, c, z = w
    if l * d * r * u != 1:
        return 0
    return (c if l == d else z) if l == r else (b if l == d else a)


def passage(d, u, l, w):
    v = 1
    for x, y in zip(d, u):
        r = l * x * y
        v *= weight(l, x, r, y, w)
        l = r
    return l, v


def row(n, w, X=0, Z=0, mark=""):
    words = signs(n)
    T = []
    for u in words:
        r = []
        for d in words:
            t = 0
            for l in (1, -1):
                b, z = passage(d, u, l, w)
                if b == (-1) ** X * l:
                    t += z * b**Z * ({"h": l, "v": d[0], "": 1}[mark])
            r.append(t)
        T.append(r)
    return T


def mm(a, b):
    c = list(zip(*b))
    return [[sum(x * y for x, y in zip(r, s)) for s in c] for r in a]


def scaled(a, b):
    return [[b * x for x in r] for r in a]


def trblock(a, w, p, f, j):
    # Trace projected to flux p, reversal f, with the inverse of j steps of the plain right shift.
    idx = {x: i for i, x in enumerate(w)}
    m = 0
    for i, x in enumerate(w):
        if reduce(mul, x) != p:
            continue
        y = x[-j:] + x[:-j]
        m += a[idx[y]][i] + f * a[idx[tuple(-t for t in y)]][i]
    return Q(m, 2)


def table(export=False):
    out = []
    for c in (5, Q(9, 2), 4):
        for n in (2, 4, 6):
            w = (1, 2, c, 1)
            words = signs(n)
            for X, Z in product((0, 1), repeat=2):
                t, h, v = [row(n, w, X, Z, m) for m in ("", "h", "v")]
                s = row(n, (1, 0, 1, 0), X, Z)
                check(mm(t, s) == mm(s, t), "seam shift")
                check(mm(t, list(zip(*t))) == mm(list(zip(*t)), t), "normality")
                check(
                    list(zip(*t)) == [tuple(r) for r in row(n, (2, 1, c, 1), X, Z)], "transpose"
                )
                t2 = mm(t, t)
                mats = [mm(u, t2) for u in (t2, mm(h, h), mm(v, v))]
                for p, f in product((1, -1), repeat=2):
                    for j in (0, 1):
                        d, x, y = [trblock(m, words, p, f, j) for m in mats]
                        out.append(
                            [
                                c,
                                n,
                                p,
                                X,
                                (-1) ** Z,
                                f,
                                j,
                                d,
                                x,
                                y,
                                x / d if d else "undefined",
                                y / d if d else "undefined",
                            ]
                        )
    if export:
        with open(Path(__file__).with_name("sectors.csv"), "w", newline="") as file:
            a = csv.writer(file)
            a.writerow(
                "c width flux flip_seam closure_sign reversal plain_shift denominator horizontal_numerator vertical_numerator horizontal_pair vertical_pair".split()
            )
            a.writerows(out)
    return out


def pinned(n, w):
    # Split at the outgoing marked edges. At n=2 these are stubs.
    W = signs(n)
    m = n // 2
    plus = (1,) * n

    def step(a, k, split):
        b = defaultdict(int)
        for d, wt in a.items():
            for u in W:
                e, z = passage(d[: m + 1], u[: m + 1], 1, w)
                e2, z2 = passage(d[m + 1 :], u[m + 1 :], e, w)
                if e2 == 1:
                    b[u] += (
                        wt
                        * z
                        * z2
                        * (
                            e
                            if k == m and split == "h"
                            else u[m]
                            if k == m and split == "v"
                            else 1
                        )
                    )
        return b

    def calc(split):
        a = {plus: 1}
        for k in range(n):
            a = step(a, k, split)
        return a[plus]

    # Compute the middle insertion by two independent endpoint messages.
    back = {plus: 1}
    front = {plus: 1}
    forward = defaultdict(list)
    for d in W:
        if reduce(mul, d) != 1:
            continue
        for u in W:
            e, z = passage(d[: m + 1], u[: m + 1], 1, w)
            e2, z2 = passage(d[m + 1 :], u[m + 1 :], e, w)
            if e2 == 1:
                forward[d].append((u, e, z * z2))
    for _ in range(m):
        h = defaultdict(int)
        for d, t0 in front.items():
            for u, e, z in forward[d]:
                h[u] += t0 * z
        front = h
    for _ in range(n - m - 1):
        back = {d: sum(z * back.get(u, 0) for u, _, z in arr) for d, arr in forward.items()}
    r = [0, 0, 0]
    for d, wt in front.items():
        for u, e, z in forward[d]:
            a = wt * z * back.get(u, 0)
            r[0] += a
            r[1] += a * e
            r[2] += a * u[m]
    if n <= 5:
        check(r == [calc(z) for z in ("", "h", "v")], "separated ends")
    return r


def faces(n, w):
    m = n // 2
    ns = [0] * 3
    for arr in signs((n - 1) ** 2):

        def s(x, y):
            return arr[y * (n - 1) + x] if 0 <= x < n - 1 and 0 <= y < n - 1 else 1

        def h(x, y):
            return s(x, y) * s(x, y - 1)

        def v(x, y):
            return s(x, y) * s(x - 1, y)

        z = 1
        for x, y in product(range(n), repeat=2):
            z *= weight(h(x - 1, y), v(x, y - 1), h(x, y), v(x, y), w)
        for i, e in enumerate((1, h(m, m), v(m, m))):
            ns[i] += z * e
    return ns


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


def close(a, b, tag, tol=3e-10):
    check(abs(a - b) <= tol * max(1.0, abs(a), abs(b)), (tag, a, b))


def dual(w):
    a, b, c, d = w
    return tuple(Q(t, 2) for t in (c + a - b - d, c - a + b - d, c + a + b + d, c - a - b + d))


def tensor_checks():
    vl = signs(4)
    allowed = [v for v in vl if reduce(mul, v) == 1]
    w = (1, 2, 5, 1)
    dw = dual(w)
    reps = [(1, 1, 1, 1), (1, -1, 1, -1), (1, -1, -1, 1), (1, 1, -1, -1)]
    for mask in reps:
        idx = []
        for v in reps:
            a = tuple(x * y for x, y in zip(v, mask))
            if a[0] < 0:
                a = tuple(-x for x in a)
            idx.append(reps.index(a))
        check(sorted(idx) == list(range(4)) and all(idx[idx[k]] == k for k in idx), "gauge")
    for v in vl:
        f = sum(
            weight(*u, w) * reduce(mul, (x if y == -1 else 1 for x, y in zip(u, v))) for u in vl
        )
        check(f == 4 * weight(*v, dw), "port Hadamard")
    for w in product(range(1, 6), repeat=4):
        v = dual(w)
        check(dual(v) == w, "involution")
        check((2 * max(w) < sum(w)) == (2 * v[2] > sum(map(abs, v))), "polygon")
    # Fix all exterior ports, mark by Z on one internal edge. Direct sum
    # over compatible port signs of the dual, including every free stub.
    for w in [(1, 2, 5, 1), (2, 4, 9, 2), (1, 2, 4, 1)]:
        marks = faces(2, w)
        # faces(2) marks two stubs. For an internal edge the negative
        # configuration is the entire 4-cycle.
        a, b, c, d = w
        for j in range(3):
            zw = 0
            u = dual(w)
            for p0, p1, p2, p3 in product(allowed, repeat=4):
                if p0[2] != p1[0] * (-1 if j == 1 else 1):
                    continue
                if p0[3] != p2[1] * (-1 if j == 2 else 1):
                    continue
                if p1[3] != p3[1] or p2[2] != p3[0]:
                    continue
                zw += reduce(mul, [weight(*p, u) for p in (p0, p1, p2, p3)])
            target = c**4 + (-1 if j else 1) * a * a * b * b
            check(zw == 16 * target and marks[0] == c**4 + a * a * b * b, "fixed stubs Fourier")
    # All four torus twists. A plaquette boundary and the two noncontractible
    # cycles generate each legal configuration with a twofold lift.
    nx, ny = 2, 4
    dist = Counter()
    for s in signs(nx * ny):

        def face(i, j):
            return s[(j % ny) * nx + (i % nx)]

        for r, t in signs(2):
            a = tuple(
                face(i, j) * face(i, j - 1) * (r if j == 0 else 1)
                for j in range(ny)
                for i in range(nx)
            )
            b = tuple(
                face(i, j) * face(i - 1, j) * (t if i == 0 else 1)
                for j in range(ny)
                for i in range(nx)
            )
            for i, j in product(range(nx), range(ny)):
                k = nx * j + i
                check(
                    a[k] * b[k] * a[nx * j + (i - 1) % nx] * b[(k - nx) % (nx * ny)] == 1,
                    "torus parity",
                )
            dist[a, b] += 1
    check(len(dist) == 2 ** (nx * ny + 1) and set(dist.values()) == {2}, "torus multiplicity")
    print("Exact gauges, duality, fixed port sums and four twists passed")


def critical_checks():
    for D in (Q(1, 100), Q(1, 9), Q(1, 6)):
        A = (1 - D) / 2
        a = A - D
        check(2 * D * D < a * a, "competitive")
        for x, y in product((0, 1), repeat=2):
            check(D + a * x + a * y + 2 * D * x * y == [D, A, 1][x + y], "crossed expansion")
            check(
                a + 2 * D * x + 2 * D * y + 2 * a * x * y == [a, a + 2 * D, 3 * a + 4 * D][x + y],
                "double expansion",
            )
        j = log((3 * a + 4 * D) / a) / 4
        u = log(a * (3 * a + 4 * D) / (a + 2 * D) ** 2) / 4
        close(sinh(2 * j), exp(-2 * u), "self dual")
        check(j > u > 0 and 2**0.5 < 1 / ma.tanh(2 * j) < 2, "couplings")
        # Exact duality with free and wired choices on a square with one diagonal.
        e = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)]
        ed = [(0, 2), (0, 2), (1, 2), (1, 2), (0, 1)]

        def cc(edge, n, mask):
            lab = list(range(n))
            for (x, y), open_ in zip(edge, mask):
                if open_:
                    lab = [lab[x] if t == lab[y] else t for t in lab]
            return len(set(lab))

        for mask in product((0, 1), repeat=len(e)):
            check(cc(ed, 3, [1 - t for t in mask]) == sum(mask) - 4 + cc(e, 4, mask) + 1, "Euler")
    for l, u in [(1.2, 0.12), (0.9, 0.54), (0.6, 0.3), (1.54, 0.65)]:
        h = 1e-7

        def p(v, e):
            return ma.tan(v) * (1 - e * cos(2 * v) / 16)

        def weights(e):
            a, b, c = [p(v, e) for v in (l - u, u, l)]
            return [
                z * (1 + e * ma.sin(u) * ma.sin(l - u) * cos(l) / 8)
                for z in (1, a / c, b / c, a * b)
            ]

        for r, s, z in zip(weights(h), weights(-h), (1, -1, -1, -1)):
            close(
                (r - s) / (2 * h),
                z * ma.sin(u) * ma.sin(l - u) * cos(l) / 8,
                "normal perturbation",
                3e-9,
            )
    for b1, b2, w1, w2 in signs(4):
        curl = (b1 - b2) * (w1 - w2)
        check((curl == 0) == (b1 == b2 or w1 == w2), "height compatibility")
    print("Exact crossed-bond and Euler identities, critical coupling and tangent checks passed")


def finite_checks():
    tensor_checks()
    critical_checks()
    check(row(2, (1, 2, 5, 1), 1, 1)[0] == [0, -3, 9, 0], "signed flip seam")
    for c in (5, Q(9, 2), 4):
        for n in (2, 3, 4, 5, 7, 9):
            k = Q(c).denominator
            w = (k, 2 * k, int(c * k), k)
            a = pinned(n, w)
            if n <= 4:
                check(faces(n, w) == a, "pinned face reconstruction")
            check(0 < a[1] == a[2] <= a[0], "mark symmetry")
            if n > 2:
                print("c=%s n=%d pinned h=v %.12f" % (c, n, float(Q(a[1], a[0]))))
    out = table("--csv" in sys.argv)
    check(len(out) == 288, "table size")
    file = Path(__file__).with_name("sectors.csv")
    if file.exists():
        with file.open() as fh:
            data = list(csv.reader(fh))[1:]
        check(data == [list(map(str, r)) for r in out], "cached traces")
    print("Sector traces:", len(out), "vanishing denominators:", sum(not r[7] for r in out))


class Elliptic:
    """Products in the imaginary-argument convention of the proof."""

    def __init__(self, P, gamma):
        self.P = P
        self.G = gamma
        self.q = exp(-2 * P)
        self.x = exp(-gamma)
        self.C = ma.prod(1 - self.q ** (2 * j) for j in range(1, 60))

    @lru_cache(None)
    def theta(self, v):
        q = self.q
        e = cm.exp(v)
        z = e * e
        h = q**0.25 * self.C * (e - 1 / e)
        b = self.C
        for j in range(1, 60):
            t = q ** (2 * j)
            h *= (1 - t * z) * (1 - t / z)
            b *= (1 - t * z / q) * (1 - t / z / q)
        return h, b

    def B(self, v):
        return self.theta(v)[1]

    def H(self, v):
        return self.theta(v)[0]

    def E(self, v):
        return self.H(v) / self.B(v)

    def h(self, v):
        return self.H(v) * self.B(v)

    def f(self, t):
        G = self.G
        P = self.P
        return sum(
            (1 - exp(-2 * j * (P - G))) ** 2
            * (
                exp(-2 * j * G) * (1 + exp(-2 * j * G))
                - cm.exp(-2 * j * (G + t))
                - cm.exp(-2 * j * (2 * G - t))
            )
            / (j * (1 - exp(-4 * j * P)) * (1 + exp(-2 * j * G)))
            for j in range(1, 110)
        )

    def J(self, z):
        P = self.P
        G = self.G
        q = self.q
        a = abs(z.real)
        v = z.imag
        if a > P:
            return self.J(a - P + 1j * v) + a - P / 2
        return 0.5 * (
            log(q**0.25 * self.C**2)
            + a
            - sum(
                cos(2 * j * v)
                / (j * cosh(j * G))
                * (exp(-2 * j * a) + exp(-2 * j * (P - a)))
                / (1 - q**j)
                for j in range(1, 125)
            )
        )

    def Hstar(self, t):
        def L(p, w):
            return ma.prod((1 + p**j * w) / (1 - p**j * w) for j in range(90))

        x = self.x
        q = self.q
        e = cm.exp(t)
        return L(q, q * x * e) * L(q, q / (x * e)) / (L(x * x, x**3 * e) * L(x * x, x / e))

    def u(self, t):
        a, b, c = self.E(self.G - t), self.E(t), self.E(self.G)
        f = cm.exp(-self.f(t))
        return [
            [weight(l, d, r, s, (a / c, b / c, 1, a * b)) * f for l, d in signs(2)]
            for r, s in signs(2)
        ]


def strip(P, G):
    e = Elliptic(P, G)
    B, H, E, h, J = e.B, e.H, e.E, e.h, e.J
    v = 0.23
    g = G / 2
    for t in [0.21j, 0.28 + 0.13j, G / 2 + 0.08j]:
        z = 0.224 - 0.09j
        close(H(z + P), cm.exp(P / 2 + z) * B(z), "theta1 shift")
        close(B(z + P), -cm.exp(P / 2 + z) * H(z), "theta4 shift")
        a, b, c = E(G - t), E(t), E(G)
        d = a * b * c
        close(
            1 - b * c * E(z) * E(z + G - t),
            B(z - t) * B(z + G) * B(0) * B(G - t) / (B(z) * B(z + G - t) * B(t) * B(G)),
            "diagonal I",
        )
        close(
            1 - a * c * E(z + G) * E(z + G - t),
            B(z) * B(z + 2 * G - t) * B(0) * B(t) / (B(z + G) * B(z + G - t) * B(G - t) * B(G)),
            "diagonal II",
        )
        u, w, k = E(z), E(z + G), E(z + G - t)
        close(b * u + a * w, k * (c + d * u * w), "zero block I")
        close(d + c * u * w, k * (a * u + b * w), "zero block II")
        close(c * u - b * k, E(z - t) * (a - d * u * k), "ratio I")
        close(c * w - a * k, E(z + 2 * G - t) * (b - d * w * k), "ratio II")
        y = t - g
        L = log(abs(B(t) * B(G - t) * H(G) / B(0))) + e.f(t).real
        close(L + J(y), log(abs(h(g - y))) + J(y + G), "potential equality")
        close(J(y + P) - J(y), P / 2 + y.real, "potential shift")
        close(e.Hstar(t), e.Hstar(2 * G - t), "center reflection")
        close(e.Hstar(t) * e.Hstar(t + 1j * pi), 1, "reciprocity")
    for t in [0.23j, -1.21j, 1j * pi]:
        close(e.Hstar(-t) / e.Hstar(t), (E(G) - E(t)) / (E(G) + E(t)), "one-point reflection")
        U = e.u(t)
        V = e.u(G - t)
        for i, j in product(range(4), repeat=2):
            close(sum(U[i][k] * U[j][k].conjugate() for k in range(4)), int(i == j), "unitarity")
            close(V[i][j], U[2 * (i // 2) + j % 2][2 * (j // 2) + i % 2], "crossing")
    x, q = e.x, e.q
    pol = ma.prod(
        (((1 + q**j) / (1 - q**j)) * ((1 - x ** (2 * j)) / (1 + x ** (2 * j)))) ** 2
        for j in range(1, 90)
    )
    check(0 < pol < 1, "product range")
    close(e.Hstar(G), pol, "one-point product")

    # Remove the Fourier logarithm exactly when u=0.
    def green(u):
        if u >= g:
            return 0.0
        return (
            g
            - u
            + (-log(2 * ma.sin(v)) if u == 0 else 0)
            + sum(
                (
                    (exp(-2 * j * u) - exp(-2 * j * (2 * g - u))) / (1 + exp(-4 * j * g))
                    - int(u == 0)
                )
                * cos(2 * j * v)
                / j
                for j in range(1, 1100)
            )
        )

    gap = log(abs(h(G - 1j * v) / h(1j * v))) + J(g + 1j * v) - J(3 * g + 1j * v)
    close(gap, green(0) - green(P - G), "folded deficit")
    check(gap > 0, "positive defect")

    def embed(R, i, j):
        basis = list(product([0, 1], repeat=3))
        k = 3 - i - j
        return [
            [R[2 * a[i] + a[j]][2 * b[i] + b[j]] * int(a[k] == b[k]) for b in basis]
            for a in basis
        ]

    s = 0.14 - 0.18j
    t = 0.36 + 0.19j
    a, b, c = embed(e.u(t - s), 0, 1), embed(e.u(t), 0, 2), embed(e.u(s), 1, 2)
    for l, r in zip(mm(mm(a, b), c), mm(mm(c, b), a)):
        for i, j in zip(l, r):
            close(i, j, "Yang-Baxter")
    print("P=%.3f gamma=%.3f deficit=%.10g polarization=%.10g" % (P, G, gap, pol))


def tq():
    e = Elliptic(1.45, 0.82)
    B, H, E, h = e.B, e.H, e.E, e.h
    P, G = e.P, e.G
    g = G / 2
    t = 0.34 + 0.3j
    y = t - g
    a, b, c = E(G - t), E(t), E(G)
    d = a * b * c
    scale = B(G) * B(t) * B(G - t) / B(0)
    R = scaled([[a, 0, 0, d], [0, b, c, 0], [0, c, b, 0], [d, 0, 0, a]], scale)
    count = 0
    for n in (2, 4):
        words = signs(n)
        Z = [reduce(mul, word) for word in words]
        for p, r in product((0, 1), repeat=2):
            # W_{l,b} contracts the final index b into initial l.
            def transfer(below, above):
                out = 0j
                for initial in [0, 1]:
                    u = [int(j == initial) for j in [0, 1]]
                    for down, up in zip(below, above):
                        u = [
                            sum(
                                R[2 * i + int(up < 0)][2 * j + int(down < 0)] * u[j]
                                for j in [0, 1]
                            )
                            for i in [0, 1]
                        ]
                    out += u[initial ^ p] * (-1) ** (r * (initial ^ p))
                return out

            T = [[transfer(v, u) for v in words] for u in words]
            for steps in words:
                m = sum(steps)
                if p == r == 0 and m:
                    continue
                v0 = [0.123, -G * m / 2, (P - G * m) / 2, (P + 1j * pi - G * m) / 2][2 * p + r]
                power = p * m / 2
                a0 = (-1) ** (r * p) * [B(v0 + G * m), H(v0 + G * m)][p] * exp(-power * G) / B(v0)
                b0 = (-1) ** (p + r) / a0
                close(abs(a0), 1, "seam norm")

                def column(Y):
                    v = v0
                    out = [cm.exp(power * Y)]
                    for j, o in enumerate(steps):
                        z = v + o * (g - Y)
                        out = [k * f for k in out for f in (B(z), (-1) ** (j + 1) * H(z))]
                        v += o * G
                    return out

                def orbit(vec):
                    return [
                        vec,
                        [x * z for x, z in zip(vec, Z)],
                        vec[::-1],
                        [x * z for x, z in zip(vec[::-1], Z)],
                    ]

                v = column(y)
                left = [sum(x * z for x, z in zip(k, v)) for k in T]
                right = [
                    z * (a0 * h(g - y) ** n * u + b0 * h(g + y) ** n * w)
                    for z, u, w in zip(Z, column(y + G), column(y - G))
                ]
                norm = max(1, max(map(abs, v)), max(map(abs, right)))
                check(
                    max(abs(i - j) for i, j in zip(left, right)) < 2e-10 * norm,
                    "twisted triangularization",
                )

                # A generic functional suffices to test the norm automorphy.
                def qnorm(Y):
                    return ma.sqrt(
                        sum(
                            abs(sum((k + 0.23j) * x for k, x in enumerate(col))) ** 2
                            for col in orbit(column(Y))
                        )
                    )

                close(
                    qnorm(y + P),
                    qnorm(y) * exp(n * (P / 2 + y.real)),
                    "four component real period",
                )
                close(qnorm(y + 1j * pi), qnorm(y), "four component imaginary period")
                count += 1
    print("Twisted height columns checked:", count)


def physical_examples():
    """Recover actual input ratios independently, using real integrals."""

    def K(k):
        a, b = 1.0, ma.sqrt(1 - k * k)
        for _ in range(12):
            a, b = (a + b) / 2, ma.sqrt(a * b)
        return pi / (2 * a)

    for c in (5.0, 4.5):
        J = c / 2
        C = (c * c - 4) / 4
        T = (C * C - 1 - J * J) / J
        k = 2 / (T + ma.sqrt(T * T - 4))
        I = K(k)
        P = pi * K(ma.sqrt(1 - k * k)) / (2 * I)

        def angle(y):
            v = ma.atan(ma.sqrt(J / k) * y)
            n = 3072
            return (
                (pi / (2 * I))
                * v
                / (3 * n)
                * sum(
                    (1 if i in (0, n) else 4 if i % 2 else 2)
                    / ma.sqrt(1 - (1 - k * k) * ma.sin(v * i / n) ** 2)
                    for i in range(n + 1)
                )
            )

        G = angle(1)
        t = angle(2 / c)
        e = Elliptic(P, G)
        close(e.E(G - t) / e.E(G), 1 / c, "recovered a/c")
        close(e.E(t) / e.E(G), 2 / c, "recovered b/c")
        close(e.E(G - t) * e.E(t), 1 / c, "recovered d/c")
        p = e.Hstar(G).real
        u = e.E(G / 2).real
        w = (u / e.E(G).real, u / e.E(G).real, 1.0, u * u)
        print("Input (1,2,%g,1) k=%.12g product=%.12g" % (c, k, p))
        for n in [4, 6, 8]:
            M = row(n, w)
            base = [j for j, x in enumerate(signs(n)) if x[0] == 1 and reduce(mul, x) == 1]

            def line(sign):
                # Restrict to even relative flux and the specified reversal.
                A = [[M[i][j] + sign * M[i][-1 - j] for j in base] for i in base]

                def action(v):
                    return [sum(map(mul, u, v)) for u in A]

                v = [1.0] + [0.0] * (len(base) - 1)
                for _ in range(300):
                    u = action(v)
                    scale = ma.sqrt(sum(x * x for x in u))
                    w = [x / scale for x in u]
                    if max(abs(x - y) for x, y in zip(v, w)) < 1e-13:
                        break
                    v = w
                check(
                    max(abs(x - scale * y) for x, y in zip(action(w), w)) < 1e-10,
                    "finite eigenvector residual",
                )
                return w, scale * exp(-n * e.f(G / 2).real)

            u0, L0 = line(1)
            u1, L1 = line(-1)
            overlap = sum(map(mul, u0, u1))
            check(0 < overlap <= 1.0000000001 and 0 < L1 < L0, "finite sign orientation")
            print(
                " n=%d normalized eigenvalues %.10f %.10f, sign matrix element %.10f"
                % (n, L0, L1, overlap)
            )


def main():
    finite_checks()
    for P, G in [(1.45, 0.82), (1.0, 0.82), (0.83, 0.82), (2.5, 0.76)]:
        strip(P, G)
    tq()
    physical_examples()
    for G in (0.7, 1.0, 2.4):
        e = Elliptic(2 * G, G)
        check(abs(e.E(G) - 1) < 1e-12, "XY ray")
        a = e.E(G / 2).real
        c = (1 + a**4 - 2 * a * a) / (2 * a * a)
        close(e.Hstar(G), (1 - 4 / (c * c)) ** 0.25, "XY cross-check")
    print("Three independent XY-ray closed-form checks passed")
    print("PASS. Finite identities and numerical spot checks only.")


if __name__ == "__main__":
    main()
