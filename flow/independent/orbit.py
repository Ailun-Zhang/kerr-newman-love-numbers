"""Modular collocation check of stationary electrovac orbit equations.
All entries in F_p, with u=ia as formal parameter. Deep tests use only the linear horizon response.
Uses the diagonal background and scalar Ernst pair, not the supplied source coefficients.
Run with Python 3 and numpy. The independent formulas used as targets enter only at check().
"""

import numpy as np
from itertools import product
from functools import lru_cache
import time
import os

p = int(os.getenv("ORBIT_TEST_PRIME", "1000003"))
if not __debug__:
    raise SystemExit("Enable assertions.")
assert p in (1000003, 1000033)
R = range(3)
dirs = tuple(product(R, repeat=2))
dy = 1


def inv(v):
    return pow(int(v) % p, -1, p)


def frac(n, d):
    return (n % p * inv(d)) % p


# Coordinates x,y,w=i phi. At order n strip off exp(nw)*S^(n/2), S=1-y^2.
N = 26
y = np.arange(2, 2 + N, dtype=np.int64)
s = (1 - y * y) % p
si = np.array(list(map(inv, s)))
mi = inv(2)
unit = np.ones(N, dtype=np.int64)
zero = np.zeros(N, dtype=np.int64)


def prod(*f):
    ret = 1
    for x in f:
        ret = ret * x % p
    return ret


def leftinv(a):
    a = a % p
    r, c = a.shape
    b = np.hstack((a, np.eye(r, dtype=np.int64)))
    for k in range(c):
        ii = k + np.flatnonzero(b[k:, k])[0]
        b[[k, ii]] = b[[ii, k]]
        b[k] = b[k] * inv(b[k, k]) % p
        v = b[:, k].copy()
        v[k] = 0
        b = (b - v[:, None] * b[k]) % p
    ret = b[:c, c:]
    assert np.array_equal(ret @ a % p, np.eye(c, dtype=np.int64))
    return ret


# node graph for equations and coefficient-by-coefficient evaluation
ops = []
cache = {}


def op(t, a=0, b=0):
    arg = (t, a, b)
    if t == 0 or arg not in cache:
        cache[arg] = len(ops)
        ops.append(arg)
    return cache[arg]


class F:
    def __init__(self, n):
        self.n = n

    def __add__(self, v):
        return self if v == 0 else F(op(1, self.n, v.n))

    def __radd__(self, v):
        return self.__add__(v)

    def __sub__(self, v):
        return F(op(2, self.n, v.n))

    def __mul__(self, v):
        return F(op(3, self.n, v.n))

    def inv(self):
        return F(op(4, self.n))


coef = {}


def fld(i, j, k=-1, l=-1):
    if i > j:
        i, j = j, i
    if k > l:
        k, l = l, k
    key = i, j, k, l
    if key not in coef:
        coef[key] = F(op(0))
    return coef[key]


def eqs():
    # g_(ab) and z_I derivatives
    h = F(op(0))
    half = F(op(0))
    one = F(op(0))
    g = fld

    def z(i, k=-1, l=-1):
        return fld(3 + i, 3 + i, k, l)

    cof = {}
    for i, j in dirs:
        a, b = [x for x in R if x != i]
        c, d = [x for x in R if x != j]
        cof[i, j] = (
            (g(a, c) * g(b, d) - g(a, d) * g(b, c))
            if (i + j) % 2 == 0
            else (g(a, d) * g(b, c) - g(a, c) * g(b, d))
        )
    di = sum(g(0, c) * cof[0, c] for c in R).inv()
    gi = {(i, j): di * cof[i, j] for i, j in dirs}

    @lru_cache(None)
    def low(i, j, k):
        return half * (g(i, j, k) + g(i, k, j) - g(j, k, i))

    @lru_cache(None)
    def gam(i, j, k):
        return sum(gi[i, d] * low(d, j, k) for d in R)

    def ric(a, b):
        return sum(
            gi[c, d]
            * (
                half * (g(c, b, a, d) + g(a, d, b, c) - g(c, d, a, b) - g(a, b, c, d))
                + sum(gam(j, a, d) * low(j, c, b) - gam(j, c, d) * low(j, a, b) for j in R)
            )
            for c, d in dirs
        )

    # order of variables is xi,zeta,bar xi,bar zeta
    hi = (one - z(2) * z(0) + z(3) * z(1)).inv()
    js = {(k, d): hi * (z(2 - k) * z(k, d) - z(3 - k) * z(k + 1, d)) for k in [0, 2] for d in R}

    def source(a, b):
        return hi * (z(2, a) * z(0, b) - z(3, a) * z(1, b)) + js[2, a] * js[0, b]

    lines = [ric(i, j) - source(i, j) - source(j, i) for i, j in dirs if i <= j]
    for k in range(4):
        lines.append(
            sum(
                gi[i, j]
                * (
                    z(k, i, j)
                    - sum(gam(d, i, j) * z(k, d) for d in R)
                    + (js[2 * (k // 2), i] + js[2 * (k // 2), i]) * z(k, j)
                )
                for i, j in dirs
            )
        )
    return half.n, one.n, [x.n for x in lines]


halfn, onen, lines = eqs()


def lattice(cross, deep):
    legs = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (2, 1)] if cross else [(i, 0) for i in range(4)]
    steps = 14 if deep else (10 if cross else 7)
    order = [
        (n, k, l)
        for n in range(len(legs))
        for k in range(steps)
        for l in ([1, 0] if sum(legs[n]) == 3 else [0])
    ]
    edges = {}
    for n, k, l in order:
        pairs = []
        for i, (a, b) in enumerate(legs):
            rem = legs[n][0] - a, legs[n][1] - b
            if rem not in legs:
                continue
            for j in range(k + 1):
                for f in range(l + 1):
                    src = (i, j, f)
                    dst = (legs.index(rem), k - j, l - f)
                    if src in order and dst in order:
                        pairs.append((order.index(src), order.index(dst)))
        edges[n, k, l] = tuple(np.array(pairs).T)
    return legs, steps, order, edges


opsA = np.array(ops, dtype=np.int64)


def eval0(data, opsA, t0, t1, i):
    # Reuse graph nodes already evaluated at all needed lower grades.
    for ix, (t, a, b) in enumerate(ops):
        if t == 1:
            data[ix, i] = (data[a, i] + data[b, i]) % p
        if t == 2:
            data[ix, i] = (data[a, i] - data[b, i]) % p
        if t == 3:
            data[ix, i] = np.einsum("ij,ij->j", data[a, t0], data[b, t1]) % p
        if t == 4:
            if i == 0:
                assert np.all((data[a, 0] == 1) | (data[a, 0] == p - 1))
                data[ix, 0] = data[a, 0]
            else:
                tmp = np.einsum("ij,ij->j", data[a, t0[1:]], data[ix, t1[1:]])
                data[ix, i] = (-tmp % p) * data[ix, 0] % p


# Build scalar, vector, tensor harmonics stripped of sqrt(S)^m. Derivatives are exact in F_p.
def jet(v, d0=zero, d1=zero, d2=zero):
    return np.array([v, d0, d1, d2]) % p


def jm(a, b):
    # args are Taylor jets (coefficients, not unscaled derivatives)
    return np.array([sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(4)]) % p


S = jet(s, -2 * y, -unit)
Si = jet(si)
for t in range(1, 4):
    Si[t] = (-si * (jm(S, Si)[t])) % p
Y = jet(y, unit)


@lru_cache(None)
def basis(m):
    ls = np.arange(abs(m), 23)
    H = [jet(unit)]
    for l in ls[:-1]:
        v = jm(Y, H[-1])
        if l > abs(m):
            v = v - frac(int(l * l - m * m), int(4 * l * l - 1)) * H[-2]
        H.append(v % p)
    U = jm(Y, Si)

    def d(h):
        out = -abs(m) * jm(U, h)
        for k in range(3):
            out[k] += h[k + 1] * (k + 1)
        return out % p

    # recompute derivative jets on the full weight
    dan = [d(h) for h in H]
    ddan = [d(x) for x in dan]
    Y0 = np.stack([np.array([h[0], dh[0], ddh[0]]) for h, dh, ddh in zip(H, dan, ddan)], axis=-1)

    def asjet(h):
        return np.array([h[0], d(h)[0], d(d(h))[0]])

    by = np.stack([asjet(m * jm(h, Si)) for h in H], axis=-1)
    bw = np.stack([asjet(jm(h, S)) for h in dan], axis=-1)
    yy = np.stack([asjet(jm(h, Si)) for h in H], axis=-1)
    ww = np.stack([-asjet(jm(h, S)) for h in H], axis=-1) % p
    V = np.vstack([np.hstack([Y0[1], by[0]]), np.hstack([m * Y0[0], bw[0]])]) % p
    t1 = (s[:, None] * Y0[2] - y[:, None] * Y0[1] + Y0[0] * (ls * (ls + 1) * mi % p)) % p
    t2 = (m * (Y0[1] + (y * si % p)[:, None] * Y0[0])) % p
    f = 1 if abs(m) == 1 else 0
    T = np.vstack([np.hstack([t1[:, f:], t2[:, f:]]), np.hstack([t2[:, f:], t1[:, f:]])]) % p
    return ls, Y0, by, bw, yy, ww, leftinv(Y0[0]), leftinv(V), leftinv(T)


from math import factorial as fact


def linearK(u, b2, m, l, j):
    h = frac((-1) ** j * 4**l * fact(l + j) * fact(l - j) * fact(l) ** 2, fact(2 * l + 1) * fact(2 * l))
    out = -u * m * h
    for k in range(1, l + 1):
        out = out * (b2 + u * u - frac(u * u * m * m, k * k)) % p
    return out % p


def future(u, M, Q, g, e, m, l):
    # Use only independent *linear* horizon data at the free decaying powers.
    # Multiply these by the highest allowed spin terms in the flat oblate Hertz reconstruction.
    b2 = (M * M - Q * Q) % p
    A = (M * g - Q * e) % p
    B = (M * e - Q * g) % p
    if m == 1:
        G2 = frac(16 * u * A, 15) * linearK(u, b2, m, 2, 2) % p
        G3 = A * linearK(u, b2, m, 3, 2) % p
        E1 = (frac(4 * Q * u * u * A, 5 * M) + frac(8 * u * u * B, 25)) * linearK(u, b2, m, 1, 1) % p
        E2 = frac(8 * u * B, 15) * linearK(u, b2, m, 2, 1) % p
        E3 = B * linearK(u, b2, m, 3, 1) % p
    else:
        assert m == -3 and l >= 3
        G2 = E1 = E2 = 0
        G3 = A * linearK(u, b2, m, 3, 2) % p
        E3 = B * linearK(u, b2, m, 3, 1) % p

    def fac(k, z):
        return pow(u, l - k, p) * z % p if l >= k else 0

    gl = [
        0,
        0,
        1,
        frac(-10, 3),
        frac(20, 3),
        frac(-65, 6),
        frac(95, 6),
        frac(-65, 3),
        frac(85, 3),
        frac(-215, 6),
    ]
    g3 = [0, 0, 0, 1, frac(-7, 2), 7, frac(-56, 5), frac(161, 10), frac(-217, 10), 28]
    dgr = (fac(2, G2) * gl[l] + fac(3, G3) * g3[l]) % p
    dem = (
        sum(
            fac(k, v) * (1 if l == k else frac((-1) ** (l - k) * (2 * k + 1), k + 1))
            for k, v in enumerate([0, E1, E2, E3])
            if k > 0
        )
        % p
    )
    r = frac(M * dgr + Q * dem, b2)
    t = frac(Q * dgr + M * dem, b2)
    return [r, t, (-1) ** (l + 1) * r % p, (-1) ** (l + 1) * t % p]


def run(u, mass, charge, gg, ee, debug=False, add=0, test=None, acc=0, deep=False):
    u, mass, charge, gg, ee = [int(x) % p for x in (u, mass, charge, gg, ee)]
    # Delta=x^2-v, A=x^2-b^2-u^2 y^2
    b2 = (mass * mass - charge * charge) % p
    v = (b2 + u * u) % p
    legs, steps, order, edges = lattice(test is not None, deep)
    deg = [x + y0 for x, y0 in legs]
    freq = [x - 3 * y0 for x, y0 in legs]
    weights = [np.array([pow(int(v), max(0, -m), p) for v in s]) for m in freq]
    unweights = [np.array([pow(int(v), max(0, -m), p) for v in si]) for m in freq]
    data = np.zeros((len(ops), len(order), N), dtype=np.int64)
    data[halfn, 0] = mi
    data[onen, 0] = 1
    record = {}
    obs = {}

    def ev(n, k, j):
        ind = order.index((n, k, j))
        h = 3 * deg[n] - k
        for (a, b, c, d), w in coef.items():
            delta = h + int(1 <= a <= 2) + int(1 <= b <= 2)
            rr = int(c == 0) + int(d == 0)
            yy = int(c == 1) + int(d == 1)
            ww = int(c == 2) + int(d == 2)
            scale = freq[n] ** ww
            rad = [1, delta, delta * (delta - 1)][rr]
            der = [0, 1, 2 * delta - 1][rr]
            val = record[n, k, j].get((a, b), None)
            if val is not None:
                val = rad * val[yy]
                if deg[n] == 3 and j == 0 and der:
                    val += der * record[n, k, 1][a, b][yy]
                data[w.n, ind] = prod(weights[n], scale * val % p)
        eval0(data, opsA, *edges[n, k, j], ind)
        return prod(data[lines, ind], unweights[n])

    for k in range(steps):
        fld = {}
        if k == 0:
            fld[0, 0] = jet(unit)
        if k in [2, 4, 6, 8, 10, 12]:
            fld[0, 0] = prod(u, u, pow(v, (k - 2) // 2, p), S)
        if k == 0:
            fld[1, 1] = Si
            fld[2, 2] = -S % p
        if k == 2:
            fld[1, 1] = (jet(unit) * pow(u, 2, p) - v * Si) % p
            fld[2, 2] = v * S % p
        if k > 0:
            for i, sg, amp in [(3, -1, mass), (4, -1, charge), (5, 1, mass), (6, 1, charge)]:
                val = jet(unit)
                for j in range(k - 1):
                    val = jm(val, Y)
                val = prod(amp, pow(sg * u, k - 1, p), val)
                val[2] = val[2] * 2 % p
                fld[i, i] = val
        if (0, 0) in fld:
            fld[0, 0][2] = fld[0, 0][2] * 2 % p
        if (1, 1) in fld:
            fld[1, 1] = fld[1, 1].copy()
            fld[2, 2] = fld[2, 2].copy()
            fld[1, 1][2] = fld[1, 1][2] * 2 % p
            fld[2, 2][2] = fld[2, 2][2] * 2 % p
        record[0, k, 0] = fld
        res = ev(0, k, 0)
        assert not np.any(res), ("background", k, res[:, 0])
    for n in range(1, len(legs)):
        m = freq[n]
        level = deg[n]
        ls, Y0, by, bw, tau, sig, Sback, Vback, Tback = basis(m)
        lng = len(ls)
        lm = ls * (ls + 1)
        rlam = np.array([inv(int(x) - 2) if x > 2 else 0 for x in lm])
        for k in range(steps):
            h = 3 * level - k
            for j in [1, 0] if level == 3 else [0]:
                record[n, k, j] = {}
                # For the ordinary coefficient use the solved log fields in radial derivatives.
                if level == 3 and j == 0:
                    record[n, k, j] = {key: np.zeros_like(vv) for key, vv in record[n, k, 1].items()}
                res = (-ev(n, k, j)) % p
                if level == 3 and m == -1 and h == 0:
                    # An ordinary growing gravitational dipole supplies the last polar constraint.
                    bc0 = Vback @ np.hstack([res[1], res[2]]) % p
                    d0 = Sback @ prod(mi, (s * res[3] - si * res[5]) % p) % p
                    residual0 = int((d0[0] - 3 * bc0[0]) % p)
                    if debug:
                        print(
                            "crossed polar constraint before adjusting acceleration, log order",
                            j,
                            residual0,
                        )
                    if j == 1:
                        assert residual0 == 0
                    elif residual0:
                        delta = frac(-residual0, 6 * mass)
                        for w in (3, 5):
                            record[n, k - 1, 0][w, w] = (
                                record[n, k - 1, 0][w, w] + delta * Y0[:, :, 0]
                            ) % p
                        assert not np.any(ev(n, k - 1, 0))
                        res = (-ev(n, k, 0)) % p
                xx, xy, xw, yy, yw, ww = res[:6]
                B, C = np.split(Vback @ np.hstack([xy, xw]) % p, 2)
                D = Sback @ prod(mi, (s * yy - si * ww) % p) % p
                E, T = np.split(Tback @ np.hstack([prod(mi, (s * yy + si * ww) % p), yw]) % p, 2)
                if abs(m) == 1:
                    E = np.r_[0, E]
                    if k == 3 and debug and n == 1:
                        print("compatibility", int((D[0] - 3 * B[0]) % p), flush=True)
                H = -2 * E % p
                P = prod(2, C, rlam)
                K = (E + prod(2, rlam, D - (h + 3) * B)) % p
                if abs(m) == 1:
                    H[0] = 2 * B[0] % p
                cf = np.array([Sback @ v % p for v in res[6:]])
                vals = np.zeros_like(cf)
                applylog = False
                for ix, l in enumerate(ls):
                    den = h * (h + 1) - int(l * (l + 1))
                    if den != 0:
                        vals[:, ix] = cf[:, ix] * inv(den) % p
                    elif j or level != 3:
                        assert not np.any(cf[:, ix]), ("unexpected log", n, k, j, l, cf[:, ix])
                    elif level == 3:
                        cal = cf[:, ix] * inv(2 * h + 1) % p
                        obs[h] = cal
                        for w in range(4):
                            record[n, k, 1][3 + w, 3 + w] = (
                                record[n, k, 1][3 + w, 3 + w] + Y0[:, :, ix] * cal[w]
                            ) % p
                        applylog = True
                    if level == 1 and l == 3 and h == 3:
                        vals[:, ix] = [gg, ee, gg, ee] if m == 1 else [test[0], test[1], test[0], test[1]]
                    if n == 1 and l == 1 and h == 1:
                        # raw oblate octupole at x^1 Y_11 plus the carried-frame mass acceleration
                        du = prod(frac(4, 25), u, u)
                        corr = prod(frac(-4, 5), u, u, (gg - prod(charge, inv(mass), ee)) % p)
                        vals[:, ix] = [du * gg + corr + acc, du * ee, du * gg + corr + acc, du * ee]
                    if deep and level == 1 and h == -l - 1:
                        gv, evv = (gg, ee) if m == 1 else (int(test[0]), int(test[1]))
                        vals[:, ix] = future(u, mass, charge, gv, evv, m, int(l))
                    elif n == 1 and l == 1 and h == -2:
                        vals[:, ix] = [0, add, 0, add]
                fld = {
                    (0, 0): Y0 @ H % p,
                    (0, 1): by @ P % p,
                    (0, 2): bw @ P % p,
                    (1, 1): tau @ K % p,
                    (2, 2): sig @ K % p,
                }
                for w in range(4):
                    fld[w + 3, w + 3] = Y0 @ vals[w] % p
                record[n, k, j] = fld
                if applylog:
                    res = ev(n, k, 1)
                    assert not np.any(res), ("final log", n, k, j, res[:, 0])
                check = ev(n, k, j)
                if np.any(check):
                    raise ValueError(
                        ("residual", n, k, j, check[:, 0], cf[:, 0], H[0], P[0], K[0], B[0], D[0])
                    )
    # raw in the unbarred helicity. Recompute using the barred helicity as a second consistency test.
    if debug:
        print("raw", obs)
    obs = {
        h: np.array(
            [
                mass * v[0] - charge * v[1],
                mass * v[1] - charge * v[0],
                mass * v[2] - charge * v[3],
                mass * v[3] - charge * v[2],
            ]
        )
        % p
        for h, v in obs.items()
    }
    if test is not None:
        return obs
    out = []
    for idx, rat in enumerate(
        [[1, frac(1, 2), frac(16, 81), frac(128, 1815)], [1, frac(1, 4), frac(4, 81), frac(4, 363)]]
    ):
        out.append(sum(prod(r, pow(u, j, p), int(obs[j + 3][idx])) for j, r in enumerate(rat)) % p)
        bar = sum(prod(r, pow(-u, j, p), int(obs[j + 3][idx + 2])) for j, r in enumerate(rat)) % p
        assert bar == out[idx]
    if deep:
        for i in range(2):
            want = -linearK(u, b2, 3, 3, 2 - i) * int(out[i]) % p
            got = int(obs[-4][i])
            print(
                "direct decay b times total log",
                i,
                "actual",
                got,
                "past prediction",
                want,
                "residual",
                (got - want) % p,
                flush=True,
            )
            assert got == want
    return [frac(mass * out[0] + charge * out[1], b2), frac(mass * out[1] + charge * out[0], b2)]


def check(u, M, Q, g, e, debug=False, add=0):
    ts = time.time()
    ac = run(u, M, Q, g, e, debug, add)
    b2 = (M * M - Q * Q) % p
    q = frac(Q, M)
    z = frac(-u * u, b2)
    A = (M * g - Q * e) % p
    B = (M * e - Q * g) % p
    # Homogeneous octupole source. Use (M,Q) times the polynomial to boost back to charged variables.
    f = (
        (5880 + 203910 * z + (160875 * q * q - 156240) * z * z) * A * A
        + q * z * (2600 - 66170 * z) * A * B
        + (1920 + 13892 * z - 62927 * z * z) * B * B
    ) * A
    l = 5 * (
        q * z * (5265 * z - 1300) * A**3
        + (960 + 33856 * z + (32175 * q * q - 24216) * z * z) * A * A * B
        + 2080 * q * z * z * A * B * B
        + (288 + 100 * z - 4553 * z * z) * B**3
    )
    pred = [frac(32 * b2 * (M * f + Q * l), 16891875), frac(32 * b2 * (Q * f + M * l), 16891875)]
    # run() applies the inverse boost and the angular projectors only after solving all raw fields.
    print(
        "sample u M Q g e add",
        u,
        M,
        Q,
        g,
        e,
        add,
        "actual",
        ac,
        "pred",
        pred,
        "time",
        round(time.time() - ts, 2),
        flush=True,
    )
    assert ac == pred


if __name__ == "__main__":
    for point in [
        (5, 1, 0, 0, 1),
        (7, 1, 0, 1, 0),
        (2, 5, 3, 1, 1),
        (3, 5, 3, 0, 1),
        (7, 13, -5, 2, -3),
        (0, 13, 5, 3, 1),
        (2, 5, 3, 3, 5),
    ]:
        check(*point)
    check(2, 5, 3, 1, 1, add=197)
