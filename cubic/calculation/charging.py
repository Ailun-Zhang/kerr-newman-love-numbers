"""First variation of the stationary charging map.
The physical input and retarded reference are the only data transformed.
Use the same field equations to check the resulting linear solutions.
"""

import math
from fields import (
    D,
    Di,
    Electrometric,
    F,
    O,
    Q,
    U,
    Z,
    addm,
    addmat,
    base,
    baseinv,
    basekn,
    full_field,
    ii,
    mat,
    mulg,
    nil,
    pairs,
    r,
    scaleg,
    splits,
    zero,
)
from neutral import Family

G0 = addmat(base, mat())
G0[0][0] = F(-1)
I0 = addmat(baseinv, mat())
I0[1][1] = F(1)


def key(a):
    return a, 0, 0


def lk(a):
    return a, 1, 0


def empty(h):
    return not any(any(row) for row in h)


def partial(h, m):
    return [[(h[j].diff(i, m) - h[i].diff(j, m)).simple() for j in ii] for i in ii]


def dual(Fup):  # i*F, with vol(v,r,z,y)=i sqrt(|g|). Fup already densitized.
    h = mat()
    for i, j in pairs:
        if i == j:
            continue
        a, b = (p for p in ii if p not in (i, j))
        h[i][j] = Fup[a][b] * (-1) ** (i + j)
        h[j][i] = -h[i][j]
    return h


def metric(n, mm, qq, b):
    e = mm - b

    # r_target=r+e. Inverse of ((r+e)^2−u²z²).
    def iv(k):
        if k < 0:
            return nil
        t = sum(
            (
                U ** (2 * i) * Z ** (2 * i) * Q(math.comb(k + 1, k - 2 * i)) * (-e) ** (k - 2 * i)
                for i in range(k // 2 + 1)
            ),
            zero,
        )
        return F(t, -k - 2)

    ss = {0: r * r, 1: 2 * r * e, 2: F(e**2 - U**2 * Z**2)}
    y = 2 * mm * r * iv(n - 1) + iv(n - 2) * (2 * mm * e - qq**2)
    g = mat()
    g[0][0] = y - int(n == 0)
    g[0][1] = g[1][0] = F(int(n == 0))
    gm = 2 * mm * r * iv(n - 2) + iv(n - 3) * (2 * mm * e - qq**2)
    g[0][3] = g[3][0] = D * gm * U
    g[1][3] = g[3][1] = D * U * int(n == 1)
    g[2][2] = Di * ss.get(n, nil)
    g[3][3] = -D * {0: r * r, 1: 2 * r * e, 2: F(e**2 - U**2)}.get(n, nil) + D * D * (
        2 * mm * r * iv(n - 3) + iv(n - 4) * (2 * mm * e - qq**2)
    ) * (U**2)
    p = [
        -qq * (r * iv(n - 1) + iv(n - 2) * e),
        nil,
        nil,
        -qq * D * U * (r * iv(n - 2) + iv(n - 3) * e),
    ]
    return g, partial(p, 0)


class Physical(Electrometric):
    def __init__(self, M, Qc, b, legs, N):
        assert M * M == b * b + Qc * Qc
        self.M, self.Q, self.b = M, Qc, b
        self.N = N
        self.legs = legs
        self.o = O
        self.g, self.u, self.c1, self.c2, self.ct = {}, {}, {}, {}, {}
        self.vol = {self.o: r * r}
        self.em = {}
        self.em1 = {}
        self.em2 = {}
        self.max = {}
        self.T0 = {}
        self.trace = {}
        self.stress = {}
        self.pot = {}
        self.modes = {}
        for a in range(N + 1):
            g, F0 = metric(a, M, Qc, b)
            err, j = full_field(self, key(a), g, F0)
            assert empty(err) and not any(j), ("background", a)

    background_inverse = I0


def order_embed(gg, j, n, a, b):
    # Weighted radial power n of a term at spin order j. a is the PN deficit.
    if not gg:
        return nil
    val = zero
    for (k, z, *other), x in gg.p.terms():
        assert not any(other)
        if k + gg.a == n - a:
            val += x * Z**z
    if not val:
        return nil
    return F(val * U**j * b ** (a - j), n - a, gg.b)


def linear_seed(l, m, g, e, b, N):
    # Independent Schwarzschild-spin family in the seed. Regrade exactly in b and u.
    old = Family((g, e, 0, 0))
    old.legs = [(l, m), (0, 0)]
    new = Physical(b, 0, b, old.legs, N)
    for a in range(N + 1):
        if a >= 3:
            assert not old.residual(key(a), basekn(a))
        if a:
            old.volume(key(a))
            old.setem(key(a), mat())
        old.lower(lk(a))
        G = mat()
        A = mat()
        for i in ii:
            for j in ii:
                n = l + (i >= 2) + (j >= 2)
                G[i][j] = sum(
                    (order_embed(old.g[lk(s)][i][j], s, n, a, b) for s in range(a + 1)), nil
                ).simple()
                A[i][j] = sum(
                    (order_embed(old.em[lk(s)][i][j], s, n - 1, a, b) for s in range(a + 1)), nil
                ).simple()
        err, J = full_field(new, lk(a), G, A)
        assert empty(err) and not any(J), ("seed", a)
    return new


class SeriesJet:
    """Convolution of one linear tidal degree and one PN grade."""

    __slots__ = "d", "N", "m"

    def __init__(self, N, m, d):
        self.N, self.m = N, m
        self.d = d if isinstance(d, dict) else {(0, 0): d if isinstance(d, F) else F(d)}

    def __getitem__(self, k):
        return self.d.get(k, nil)

    def __neg__(self):
        return SeriesJet(self.N, self.m, {k: -x for k, x in self.d.items()})

    def __add__(self, y):
        if not isinstance(y, SeriesJet):
            y = SeriesJet(self.N, self.m, y)
        return SeriesJet(
            self.N, self.m, {k: (self[k] + y[k]).simple() for k in set(self.d) | set(y.d)}
        )

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return (-self) + y

    __radd__ = __add__

    def __mul__(self, y):
        if not isinstance(y, SeriesJet):
            return SeriesJet(self.N, self.m, {k: (v * y).simple() for k, v in self.d.items()})
        d = {}
        for (i, j), p in self.d.items():
            if not p:
                continue
            for (u, v), q0 in y.d.items():
                if not q0 or j + v > 1 or i + u > self.N:
                    continue
                t = i + u, j + v
                d[t] = d.get(t, nil) + p * q0
        return SeriesJet(self.N, self.m, {k: p.simple() for k, p in d.items()})

    __rmul__ = __mul__

    def diff(self, i):
        return SeriesJet(
            self.N, self.m, {(a, w): p.diff(i, self.m * w).simple() for (a, w), p in self.d.items()}
        )

    def first(self):
        return SeriesJet(self.N, self.m, {(a, w): v for (a, w), v in self.d.items() if w})

    def recip(self):
        assert not (self[0, 0] - 1)
        d = {(0, 0): F(1)}
        for v in (0, 1):
            for a in range(self.N + 1):
                if a == v == 0:
                    continue
                d[a, v] = (
                    -sum(
                        (
                            d[a - n, v - j] * s
                            for (n, j), s in self.d.items()
                            if n <= a and j <= v and n + j > 0
                        ),
                        nil,
                    )
                ).simple()
        return SeriesJet(self.N, self.m, d)


def linear_map(seed, M, Qc):
    # Use the stationary 4D Harrison dictionary restricted to first order.
    b, N, m = seed.b, seed.N, seed.m(lk(0))
    c, s = M / b, Qc / b
    h = (1 - c) / 2
    keys = [(a, j, 0) for a in range(N + 1) for j in (0, 1)]
    zz = lambda dic: SeriesJet(N, m, dic)

    def ztensor(d):
        return [[zz({(a, t): d[a, t, 0][i][j] for a, t, _ in keys}) for j in ii] for i in ii]

    K = {k: partial(seed.g[k][0], seed.m(k)) for k in keys}
    K1 = {k: addm(mulg(seed.u[b0], K[b1]) for b0, b1 in splits(k)) for k in keys}
    K2 = {k: addm(mulg(K1[b0], seed.u[b1]) for b0, b1 in splits(k)) for k in keys}
    KH = {k: dual(addm(scaleg(K2[b0], seed.vol[b1]) for b0, b1 in splits(k))) for k in keys}
    FH = {k: dual(seed.max[k]) for k in keys}
    W = ztensor(seed.g)
    N0 = -W[0][0]
    cov = W[0]
    k0 = ztensor(K)
    dk = ztensor(KH)
    f0 = ztensor(seed.em)
    df = ztensor(FH)
    DK = {}
    DF = {}
    Er = {}
    Phi = {}
    D0 = {}
    ZZ = {}
    NN = {}
    cp = Q(1, m)

    def build(tensor):
        return [[tensor(i, j) for j in ii] for i in ii]

    for sign in (1, -1):
        DK[sign] = build(lambda i, j: k0[i][j] + dk[i][j] * sign)
        DF[sign] = build(lambda i, j: f0[i][j] + df[i][j] * sign)
        hold = {(a, 0): F((-2 * b) * (-sign * U * Z) ** (a - 1), -a) for a in range(1, N + 1)}
        hold[0, 0] = F(1)
        Er[sign] = zz(hold) + DK[sign][0][3].first() * cp
        Phi[sign] = DF[sign][0][3].first() * cp
        for j in ii:
            assert not any((Er[sign].diff(j) - DK[sign][0][j]).d.values()), ("Ernst", sign, j)
            assert not any((Phi[sign].diff(j) - DF[sign][0][j]).d.values()), ("Maxwell", sign, j)
        D0[sign] = Er[sign] * h + Phi[sign] * s + 1 - h
        ZZ[sign] = build(lambda i, j: DK[sign][i][j] * h + DF[sign][i][j] * s)
        NN[sign] = ((1 - Er[sign]) * (s / 2) + Phi[sign] * c) * D0[sign].recip()
    C = D0[1] * D0[-1]
    beta = [1 - C, zz(0), zz(0), zz(0)]
    for i in (1, 2):
        beta[i] = sum((D0[-sign] * ZZ[sign][3][i] for sign in (1, -1)), zz(0)).first() * cp
    beta[3] = zz({(a, 0): (int(a == 1) - C[a - 1, 0]) * U * D for a in range(1, N + 1)})
    for i, j in pairs:
        test = (
            beta[j].diff(i)
            - beta[i].diff(j)
            - sum((D0[-sg] * ZZ[sg][i][j] for sg in (1, -1)), zz(0))
        )
        assert not any(test.d.values()), ("shift", i, j)
    A = N0 * C.recip()
    mp = build(
        lambda i, j: C * W[i][j] + cov[i] * beta[j] + cov[j] * beta[i] - A * beta[i] * beta[j]
    )

    def fx(i, j):
        res = zz(0)
        for sg in (1, -1):
            res += D0[-sg] * (DK[sg][i][j] * (-s / 2) + DF[sg][i][j] * c - NN[sg] * ZZ[sg][i][j])
            res += beta[i] * NN[sg].diff(j) - beta[j] * NN[sg].diff(i)
        return res * Q(1, 2)

    fp = build(fx)
    charged = Physical(M, Qc, b, seed.legs, N)
    for a in range(N + 1):
        hmat = mat()
        fmat = mat()
        for i in ii:
            for j in ii:
                assert not (mp[i][j][a, 0] - charged.g[key(a)][i][j]), ("metric", i, j, a)
                assert not (fp[i][j][a, 0] - charged.em[key(a)][i][j]), ("field", i, j, a)
                hmat[i][j] = mp[i][j][a, 1]
                fmat[i][j] = fp[i][j][a, 1]
        gerr, jerr = full_field(charged, lk(a), hmat, fmat)
        assert empty(gerr) and not any(jerr), ("linear map", a)
    return charged


def make(M, Qc, b, l, m, G, E, N):
    return linear_map(linear_seed(l, m, (M * G - Qc * E) / b, (M * E - Qc * G) / b, b, N), M, Qc)
