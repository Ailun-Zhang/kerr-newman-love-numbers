"""Einstein and Maxwell equations in ingoing (v,r,z=cos(theta),y=i phi) coordinates.
A fixed Fourier field has exp(m y) (1-z²)^(m/2) omitted. W=log r, U=i a.
The neutral calculation instead uses the first series index for spin order.
"""

import math, itertools
import flint as f
from functools import lru_cache

f.ctx.threads = 1
Q = f.fmpq
ctx = f.fmpq_mpoly_ctx.get(("r", "z", "w", "u"))
R, Z, W, U = ctx.gens()
DD = 1 - Z**2
one = R**0
zero = 0 * one


@lru_cache(None)
def scale(a, b):
    return R**a * DD**b


class F:
    """Factor r^a (1-z²)^b out of a rational-polynomial numerator."""

    __slots__ = ("p", "a", "b")

    def __init__(self, p=0, a=0, b=0):
        self.p = p if isinstance(p, f.fmpq_mpoly) else one * p
        self.a, self.b = a, b

    def __bool__(self):
        return bool(self.p)

    def __neg__(self):
        return F(-self.p, self.a, self.b)

    def __add__(self, y):
        if not isinstance(y, F):
            y = F(y)
        if not self:
            return y
        if not y:
            return self
        a, b = min(self.a, y.a), min(self.b, y.b)
        return F(self.p * scale(self.a - a, self.b - b) + y.p * scale(y.a - a, y.b - b), a, b)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return (-self) + y

    def __mul__(self, y):
        if not self:
            return nil
        if not isinstance(y, F):
            return F(self.p * y, self.a, self.b)
        if not y:
            return nil
        return F(self.p * y.p, self.a + y.a, self.b + y.b)

    __rmul__ = __mul__

    def __truediv__(self, y):
        return F(self.p / y, self.a, self.b)

    def __repr__(self):
        return f"({self.p}) r^{self.a}D^{self.b}"

    def diff(self, j, m):
        if j == 0 or not self:
            return nil
        if j == 1:
            return F(
                R * self.p.derivative(0) + self.a * self.p + self.p.derivative(2),
                self.a - 1,
                self.b,
            )
        if j == 2:
            return F(DD * self.p.derivative(1) - (2 * self.b + m) * Z * self.p, self.a, self.b - 1)
        if j == 3:
            return self * m
        raise ValueError(j)

    def expand(self, full=False):
        if not self:
            return {}
        if self.b >= 0:
            p = self.p * scale(0, self.b)
        else:
            p, rem = divmod(self.p, scale(0, -self.b))
            assert not rem
        if full:
            return {(i + self.a, j, k, n): v for (i, j, k, n), v in p.terms()}
        assert p.degrees()[3] == 0
        return {(i + self.a, j, k): v for (i, j, k, n), v in p.terms()}

    def simple(self):
        if not self:
            return nil
        p, a, b = self.p, self.a, self.b
        while a < 0:
            q, rem = divmod(p, R)
            if rem:
                break
            a += 1
            p = q
        while b < 0:
            q, rem = divmod(p, DD)
            if rem:
                break
            b += 1
            p = q
        return F(p, a, b)


nil = F()
r = F(1, 1)
ri = F(1, -1)
D = F(1, 0, 1)
Di = F(1, 0, -1)
lapse = 1 - 2 * ri
ii = range(4)
pairs = [(i, j) for i in ii for j in ii if i <= j]


def mat():
    return [[nil] * 4 for _ in ii]


def addmat(a, b):
    return [[(a[i][j] + b[i][j]).simple() for j in ii] for i in ii]


base = mat()
base[0][0] = -lapse
base[0][1] = base[1][0] = F(1)
base[2][2] = r * r * Di
base[3][3] = -r * r * D
baseinv = mat()
baseinv[0][1] = baseinv[1][0] = F(1)
baseinv[1][1] = lapse
baseinv[2][2] = ri * ri * D
baseinv[3][3] = -ri * ri * Di


def kerr1():
    h = mat()
    # g_{v phi}=-2aD/r, g_{r phi}=-a D, y=i phi, derivative w.r.t i a
    h[0][3] = h[3][0] = 2 * ri * D
    h[1][3] = h[3][1] = D
    return h


@lru_cache(None)
def H(l, m):
    assert 0 <= m <= l
    # monic multiple of d^m P_l/dz^m
    p = Z ** (l - m)
    for k in range(l - m - 2, -1, -2):
        p -= Z**k * p[(0, k + 2, 0, 0)] * Q((k + 1) * (k + 2), (l - m - k) * (l + m + k + 1))
    return p


def perturb(l, m, c):
    # c=(A,B,C,K,U,V), Y=h_l(z)D^(m/2)e^{my}, X_A=(mY/D,D dY/dz)
    t = F(H(l, abs(m)), 0, max(-m, 0))
    tz = t.diff(2, m)
    A, B, C, K, U, V = c
    g = mat()
    g[0][0] = A * t
    g[0][1] = g[1][0] = B * t
    g[1][1] = C * t
    g[2][2] = K * t * r * r * Di
    g[3][3] = -K * t * r * r * D
    for i, odd in enumerate((U, V)):
        g[i][2] = g[2][i] = odd * t * m * Di
        g[i][3] = g[3][i] = odd * D * tz
    return g


@lru_cache(None)
def splits(k):
    return [
        (a, tuple(x - y for x, y in zip(k, a)))
        for a in itertools.product(*(range(i + 1) for i in k))
    ]


O = (0, 0, 0)


class EF:
    """Series inverse, Levi-Civita connection, Ricci tensor evaluated recursively."""

    def __init__(self, mp=1, mq=1):
        self.mp, self.mq = mp, mq
        self.g, self.u, self.c1, self.c2, self.ct = {}, {}, {}, {}, {}
        assert not self.residual(O, base)

    def m(self, k):
        return self.mp * k[1] + self.mq * k[2]

    def put(self, k, h):
        m = self.m(k)
        self.g[k] = h
        inverse0 = getattr(self, "background_inverse", baseinv)
        if not any(k):
            u = inverse0
        else:
            # inverse coefficient g^{-1}_{[k]}= -g0^{-1} sum_{a>0} g_a g^{-1}_{k-a}
            tmp = [
                [
                    sum(
                        (
                            self.g[a][i][s] * self.u[b][s][j]
                            for a, b in splits(k)
                            if any(a)
                            for s in ii
                        ),
                        nil,
                    )
                    for j in ii
                ]
                for i in ii
            ]
            u = [
                [(-sum((inverse0[i][s] * tmp[s][j] for s in ii), nil)).simple() for j in ii]
                for i in ii
            ]
        self.u[k] = u
        dg = [[[h[i][j].diff(s, m) for j in ii] for i in ii] for s in ii]
        c1 = [mat() for _ in ii]
        for s in ii:
            for i, j in pairs:
                c1[s][i][j] = c1[s][j][i] = ((dg[i][j][s] + dg[j][i][s] - dg[s][i][j]) / 2).simple()
        self.c1[k] = c1
        c = [mat() for _ in ii]
        for s in ii:
            for i, j in pairs:
                c[s][i][j] = c[s][j][i] = sum(
                    (self.u[a][s][p] * self.c1[b][p][i][j] for a, b in splits(k) for p in ii), nil
                ).simple()
        self.c2[k] = c
        ct = [sum((c[s][i][s] for s in ii), nil).simple() for i in ii]
        self.ct[k] = ct
        ric = mat()
        for i, j in pairs:
            dd = sum((c[s][i][j].diff(s, m) for s in ii), nil) - ct[i].diff(j, m)
            qq = sum(
                (
                    self.ct[a][s] * self.c2[b][s][i][j]
                    - sum((self.c2[a][p][j][s] * self.c2[b][s][i][p] for p in ii), nil)
                    for a, b in splits(k)
                    for s in ii
                ),
                nil,
            )
            ric[i][j] = ric[j][i] = (dd + qq).simple()
        return ric

    def residual(self, k, h):
        return {
            (i, j): v
            for i, row in enumerate(self.put(k, h))
            for j, v in enumerate(row)
            if j >= i and v
        }


def proj(ric, m, full=False):
    """Scalar components, scalar trace, divergence & curl of mixed components."""
    c = [ric[0][0], ric[0][1], ric[1][1], D * ric[2][2] - Di * ric[3][3]]
    for i in (0, 1):
        c.extend(
            [(D * ric[i][2]).diff(2, m) - m * Di * ric[i][3], ric[i][3].diff(2, m) - m * ric[i][2]]
        )
    out = {}
    for j, p in enumerate(c):
        # triangular angular decomposition
        v = (p * F(1, 0, min(m, 0))).simple().expand(full)
        while v:
            deg = max(key[1] for key in v)
            l = deg + abs(m)
            w = out.setdefault(l, {})
            for (a, n, b, *extra), coef in list(v.items()):
                if n != deg:
                    continue
                w[(j, a, b, *extra)] = coef
                for (_, u, *_), cc in H(l, abs(m)).terms():
                    key = (a, u, b, *extra)
                    new = v.get(key, 0) - cc * coef
                    if new:
                        v[key] = new
                    else:
                        v.pop(key, None)
    return out


def kerr2():
    h = mat()
    h[0][0] = F(2 * Z**2, -3)
    h[2][2] = F(-(Z**2), 0, -1)
    h[3][3] = (1 + 2 * ri * D) * D
    return h


def basekn(a):
    assert a >= 3
    h = mat()
    if a % 2:
        h[0][3] = h[3][0] = F(2 * Z ** (a - 1), -a, 1)
    else:
        h[0][0] = F(2 * Z**a, -a - 1)
        h[3][3] = F(2 * Z ** (a - 2), 1 - a, 2)
    return h


def add(q, k, v):
    if v:
        q[k] = q.get(k, 0) + v
    if k in q and not q[k]:
        del q[k]


@lru_cache(None)
def op(l, j):
    """Ricci projection of r^n. Each power-shift row polynomial is quadratic in n."""
    m = min(1, l)
    e = EF(m, 1)
    d = {}
    for n in range(3):
        c = [nil] * 6
        c[j] = F(1, n)
        a = proj(e.put((0, 1, 0), perturb(l, m, c)), m)
        assert set(a) <= {l}
        for (row, k, w), v in a.get(l, {}).items():
            assert w == 0
            d.setdefault((row, k - n), [0, 0, 0])[n] = v
    return [
        (i, k, a, b - a - Q(1, 2) * (c - 2 * b + a), Q(1, 2) * (c - 2 * b + a))
        for (i, k), (a, b, c) in d.items()
    ]


def col(l, j, n, w):
    v = {}
    for i, k, A, B, C in op(l, j):
        for h, e in enumerate((A + B * n + C * n * n, (B + 2 * C * n) * w, C * w * (w - 1))):
            if e:
                v[i, n + k, w - h] = e
    return v


def solve(l, odd, rhs, lo=-3, hi=7, logs=0, fixed=None, report=False):
    if fixed is None:
        fixed = {}
    assert l >= 2
    unknowns = (4, 5) if odd else (0, 1, 2, 3)
    columns = {}
    for j in unknowns:
        for n in range(lo, hi + 1):
            for w in range(logs + 1):
                columns[j, n, w] = col(l, j, n, w)
    eq = {}

    def addrow(key, num, val):
        eq.setdefault(key, {})[num] = val

    for t, (k, values) in enumerate(columns.items()):
        for a, v in values.items():
            addrow(a, t, v)
        if k in fixed:
            addrow(("fix", k), t, 1)
            addrow(("fix", k), len(columns), fixed[k])
    for a, v in rhs.items():
        addrow(a, len(columns), -v)
    M = f.fmpq_mat(len(eq), len(columns) + 1)
    for i, vals in enumerate(eq.values()):
        for j, v in vals.items():
            M[i, j] = v
    T, rank = M.rref()
    vars = list(columns.keys())
    nz = {}
    piv = set()
    for i in range(rank):
        j = next((jj for jj in range(len(columns) + 1) if T[i, jj]), None)
        if j == len(columns):
            return None
        piv.add(j)
        if T[i, len(columns)]:
            nz[vars[j]] = T[i, len(columns)]
    free = [vars[j] for j in range(len(columns)) if j not in piv]
    if report or free:
        print(
            "solve", l, odd, "shape", M.nrows(), M.ncols(), "rank", rank, "free", free, flush=True
        )
    c = [nil] * 6
    for (j, n, w), v in nz.items():
        c[j] = c[j] + F(v * W**w, n)
    return [x.simple() for x in c], free, nz


class Multi(EF):
    def __init__(self, legs):
        self.legs = legs
        self.o = (0,) * (1 + len(legs))
        self.g, self.u, self.c1, self.c2, self.ct = {}, {}, {}, {}, {}
        self.modes = {}
        assert not self.residual(self.o, base)
        assert not self.residual((1,) + self.o[1:], kerr1())
        assert not self.residual((2,) + self.o[1:], kerr2())

    def m(self, k):
        return sum(m * n for (l, m), n in zip(self.legs, k[1:]))

    def n(self, k):
        return sum(l * n for (l, m), n in zip(self.legs, k[1:]))

    def parity(self, k):
        return self.n(k)


def smodes(x, m):
    # maps l -> radial F, exact extraction of monic H_lm Fourier scalars
    p = (x * F(1, 0, min(m, 0))).simple()
    if not p:
        return {}
    terms = p.expand(full=True)
    out = {}
    while terms:
        d = max(k[1] for k in terms)
        l = abs(m) + d
        v = nil
        for (n, z, w, s), a in list(terms.items()):
            if z != d:
                continue
            v += F(W**w * U**s * a, n)
            for (_, u, *_), cc in H(l, abs(m)).terms():
                add(terms, (n, u, w, s), -cc * a)
        out[l] = v.simple()
    return out


def harmonic(l, m):
    return F(H(l, abs(m)), 0, max(-m, 0))


def lift(x, m):
    return sum((v * harmonic(l, m) for l, v in x.items()), nil).simple()


def vcoeff(z, y, m):
    div = (D * z).diff(2, m) - m * Di * y
    curl = y.diff(2, m) - m * z
    modes = []
    for b in (div, curl):
        modes.append({l: -v / (l * (l + 1)) for l, v in smodes(b, m).items()})
    return modes


def gradient(b, c, m):
    return ((b.diff(2, m) + m * Di * c).simple(), (m * b + D * c.diff(2, m)).simple())


def lie(h, X, m):
    return [
        [
            sum(
                (
                    X[k] * h[i][j].diff(k, 0)
                    + h[k][j] * X[k].diff(i, m)
                    + h[i][k] * X[k].diff(j, m)
                    for k in ii
                ),
                nil,
            ).simple()
            for j in ii
        ]
        for i in ii
    ]


def field(l, m, c):
    Y = harmonic(l, m)
    A, B, C = c
    a = [A * Y, B * Y, C * Y * m * Di, C * D * Y.diff(2, m)]
    return [[(a[j].diff(i, m) - a[i].diff(j, m)).simple() for j in ii] for i in ii]


def maxproj(f, m):
    t = vcoeff(Di * f[2], -D * f[3], m)
    out = {}
    for j, vals in enumerate([smodes(f[0], m), smodes(f[1], m), *t]):
        for l, p in vals.items():
            for (n, z, w), v in p.expand().items():
                assert z == 0
                out.setdefault(l, {})[j, n, w] = v
    return out


def divergence(F, m):
    return [sum((F[i][j].diff(i, m) for i in ii), nil).simple() for j in ii]


def mulg(a, b):
    return [[sum((a[i][k] * b[k][j] for k in ii), nil).simple() for j in ii] for i in ii]


def scaleg(a, x):
    return [[(x * y).simple() for y in row] for row in a]


def addm(terms):
    g = mat()
    for t in terms:
        g = addmat(g, t)
    return g


@lru_cache(None)
def maxop(l, i):
    d = {}
    for n in range(3):
        c = [nil] * 3
        c[i] = F(1, n)
        h = field(l, 1, c)
        U = scaleg(mulg(mulg(baseinv, h), baseinv), r * r)
        f = maxproj(divergence(U, 1), 1)
        assert set(f) <= {l}
        for (row, j, w), a in f.get(l, {}).items():
            assert not w
            d.setdefault((row, j - n), [0] * 3)[n] = a
    return [
        (row, j, a, b - a - Q(1, 2) * (c - 2 * b + a), Q(1, 2) * (c - 2 * b + a))
        for (row, j), (a, b, c) in d.items()
    ]


def maxsolve(l, odd, rhs, lo, hi, logs=0, drive=0):
    assert l >= 1
    cols = {}
    for j in ((2,) if odd else (0, 1)):
        for n in range(lo, hi + 1):
            for w in range(logs + 1):
                z = {}
                for row, b, A, B, C in maxop(l, j):
                    for dw, a in enumerate(
                        (A + B * n + C * n * n, (B + 2 * C * n) * w, C * w * (w - 1))
                    ):
                        if a:
                            z[row, n + b, w - dw] = a
                if j == (2 if odd else 0) and n == l + odd and not w:
                    z["external"] = 1
                cols[j, n, w] = z
    target = {k: -v for k, v in rhs.items()}
    if drive:
        target["external"] = drive
    eq = {k: i for i, k in enumerate(set(target).union(*(set(a) for a in cols.values())))}
    M = f.fmpq_mat(len(eq), len(cols) + 1)
    for j, col in enumerate([*cols.values(), target]):
        for k, v in col.items():
            M[eq[k], j] = v
    T, rank = M.rref()
    if rank != len(cols):
        return None
    c = [nil] * 3
    for i, (j, n, w) in enumerate(cols):
        if T[i, i] != 1:
            return None
        c[j] += F(T[i, len(cols)] * W**w, n)
    return [x.simple() for x in c]


class Electrometric(Multi):
    def volume(self, k):
        """Homogeneous Euler derivative of the volume density via trace(g^-1 dg)/2."""
        if k == self.o:
            return
        u = nil
        for a, b in splits(k):
            if not any(b):
                continue
            for j, h in splits(a):
                t = sum((self.g[b][i][s] * self.u[j][s][i] for i in ii for s in ii), nil)
                u += self.vol[h] * t * Q(sum(b), 2 * sum(k))
        self.vol[k] = u.simple()

    def setem(self, k, F0):
        """Raise both indices, densitize, and form the full Maxwell stress tensor."""
        self.em[k] = F0
        self.em1[k] = addm(
            mulg(self.em[a], self.u[b])
            for a, b in splits(k)
            if a in self.em and any(any(row) for row in self.em[a])
        )
        self.em2[k] = addm(
            mulg(self.u[a], self.em1[b])
            for a, b in splits(k)
            if b in self.em1 and any(any(row) for row in self.em1[b])
        )
        self.max[k] = addm(
            scaleg(self.em2[b], self.vol[a]) for a, b in splits(k) if self.vol[a] and b in self.em2
        )
        self.T0[k] = scaleg(
            addm(
                mulg(self.em1[a], self.em[b])
                for a, b in splits(k)
                if a in self.em1 and b in self.em
            ),
            -1,
        )
        self.trace[k] = sum(
            (
                self.em[a][i][j] * self.em2[b][i][j]
                for a, b in splits(k)
                if a in self.em and b in self.em2
                for i in ii
                for j in ii
            ),
            nil,
        ).simple()
        self.stress[k] = addmat(
            scaleg(self.T0[k], 2),
            addm(
                scaleg(self.g[a], -self.trace[b] / 2)
                for a, b in splits(k)
                if b in self.trace and self.trace[b]
            ),
        )
        return divergence(self.max[k], self.m(k))


def full_field(s, k, h, em):
    rr = s.put(k, h)
    s.volume(k)
    J = s.setem(k, em)
    return addmat(rr, scaleg(s.stress[k], -1)), J
