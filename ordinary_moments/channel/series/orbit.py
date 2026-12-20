"""Large-radius formal jets in the stationary vacuum Ernst equations.
Shifted Boyer-Lindquist radius x=r-1, y=cos(theta), w=i phi, u=i a, z=1/x.
A field of radial degree d is x^d f(z,y,u,log x) S^(b/2), S=1-y^2.
Pair/quartet amplitudes are distinct nilpotents specified as bit masks.
"""

import flint as f, os, time, math, itertools
from functools import lru_cache

f.ctx.threads = 1
D = int(os.getenv("DEPTH", "10"))
ctx = f.fmpq_mpoly_ctx.get(("z", "y", "u", "L"))
Z, Y, U, LOG = ctx.gens()
Q = f.fmpq
S = 1 - Y * Y
M = Z ** (D + 1)
unit = ctx.constant(1)


@lru_cache(None)
def sp(n):
    return S**n


@lru_cache(None)
def power(n):
    return Z**n


def tr(p):
    return p % M if p and p.degrees()[0] > D else p


class F:
    __slots__ = ("p", "b")

    def __init__(self, p, b=0):
        self.p = p if isinstance(p, f.fmpq_mpoly) else ctx.constant(p)
        self.b = b

    def __bool__(self):
        return bool(self.p)

    def __neg__(self):
        return F(-self.p, self.b)

    def __add__(self, k):
        if not k:
            return self
        if not isinstance(k, F):
            k = F(k)
        if not self:
            return k
        if self.b == k.b:
            return F(self.p + k.p, self.b)
        assert not (self.b - k.b) % 2
        m = min(self.b, k.b)
        return F(self.p * sp((self.b - m) // 2) + k.p * sp((k.b - m) // 2), m)

    __radd__ = __add__

    def __sub__(self, k):
        return self + (-k)

    def __rsub__(self, k):
        return -self + k

    def __mul__(self, k):
        if not self or not k:
            return zero
        if isinstance(k, F):
            return F(tr(self.p * k.p), self.b + k.b)
        return F(self.p * k, self.b)

    __rmul__ = __mul__

    def __truediv__(self, k):
        return self * k.inv() if isinstance(k, F) else F(self.p / k, self.b)

    def __rtruediv__(self, k):
        return self.inv() * k

    def __pow__(self, n):
        if n < 0:
            return self.inv() ** (-n)
        return F(tr(self.p**n), self.b * n)

    def inv(self):
        c = self.p % Z
        assert c.is_constant() and c
        h = F(unit / c, -self.b)
        x = 1 - self * h
        n = 1
        while n <= D and x:
            h = h * (1 + x)
            x = x * x
            n *= 2
        return h

    def dx(self, k):
        return F(k * self.p - Z * self.p.derivative(0) + self.p.derivative(3), self.b)

    def dy(self):
        if self.b == 0:
            return F(self.p.derivative(1))
        return F(self.p.derivative(1) * S - self.b * Y * self.p, self.b - 2)

    def dL(self):
        return F(self.p.derivative(3), self.b)

    def norm(self):
        if not self.p:
            return zero
        if self.b >= -1:
            return self
        p = self.p
        b = self.b
        while b < 0:
            v, r = divmod(p, S)
            if r:
                break
            p = v
            b += 2
        return F(p, b)

    def at(self, n):
        if not self:
            return zero
        v = self.p % power(n + 1)
        if not v:
            return zero
        if n:
            v = v // power(n)
        return F(v, self.b).norm()

    def start(self, n):
        if not self:
            return zero
        v = self.p % power(n)
        if v:
            raise ArithmeticError((n, str(v)[:230]))
        return F(self.p // power(n), self.b) if n else self

    def __repr__(self):
        return str(self.p) + (" * t^" + str(self.b) if self.b else "")


zero, one, z, y, u, t, s, L = (F(0), F(1), F(Z), F(Y), F(U), F(1, 1), F(1, 2), F(LOG))

I = range(3)
w = (0, 1, 1)


def mat(fun):
    return [[fun(i, j).norm() for j in I] for i in I]


def sym(fun):
    v = [[zero] * 3 for _ in I]
    for i, j in itertools.combinations_with_replacement(I, 2):
        v[i][j] = v[j][i] = fun(i, j).norm()
    return v


def mm(a, b):
    return mat(lambda i, j: sum((a[i][k] * b[k][j] for k in I), zero))


def add(*args):
    return sum(args, zero).norm()


def addm(*args):
    return mat(lambda i, j: sum((v[i][j] for v in args), zero))


def scale(h, a):
    return mat(lambda i, j: h[i][j] * a)


def der(v, k, i, m):
    if not v:
        return zero
    return v.dx(k) if i == 0 else v.dy() if i == 1 else m * v


def ga(h, d, m):
    return [
        sym(
            lambda i, j: (
                (
                    der(h[a][i], d + w[a] + w[i], j, m)
                    + der(h[a][j], d + w[a] + w[j], i, m)
                    - der(h[i][j], d + w[i] + w[j], a, m)
                )
                / 2
            )
        )
        for a in I
    ]


def cg(up, h):
    return [sym(lambda i, j: sum((up[k][a] * h[a][i][j] for a in I), zero)) for k in I]


def sumg(*gs):
    return [sym(lambda i, j: sum((g[k][i][j] for g in gs), zero)) for k in I]


def rd(G, k, m):
    return sym(
        lambda i, j: sum(
            (
                der(G[a][i][j], k - 1 + w[i] + w[j] - w[a], a, m) - der(G[a][i][a], k - 1 + w[i], j, m)
                for a in I
            ),
            zero,
        )
    )


def rp(A, B):
    return sym(
        lambda i, j: sum(
            (A[a][a][b] * B[b][i][j] - A[a][j][b] * B[b][i][a] for a in I for b in I), zero
        )
    )


def grad(q, d, m):
    return [der(q, d, i, m).norm() for i in I]


def hess(p, d, m):
    return sym(lambda i, j: der(p[i], d - 1 + w[i], j, m))


def trc(h, k):
    return sum((h[i][j] * k[i][j] for i in I for j in I), zero).norm()


def cder(g, q):
    return sym(lambda i, j: sum((g[a][i][j] * q[a] for a in I), zero))


def pv(a, b):
    return mat(lambda i, j: a[i] * b[j])


def part(k):
    j = k
    while True:
        yield j, k ^ j
        if not j:
            break
        j = (j - 1) & k


def blank():
    return mat(lambda i, j: zero), zero, zero


def plus(a, b):
    return addm(a[0], b[0]), a[1] + b[1], a[2] + b[2]


def times(a, v):
    return scale(a[0], v), a[1] * v, a[2] * v


def diag(a, b, c):
    return [[a, zero, zero], [zero, b, zero], [zero, zero, c]]


delta = 1 - z * z * (1 + u * u)
erg = 1 - z * z * (1 + u * u * y * y)
h0 = diag(erg / delta, erg / s, -delta * s)
inv0 = diag(delta / erg, s / erg, -1 / (delta * s))
q0 = z / (1 + z * u * y)
qb0 = z / (1 - z * u * y)
ff0 = 1 / (1 - q0 * qb0)


class Elem:
    pass


def apply(history, i, field, d, m):
    e = Elem()
    e.h, e.x, e.y = field
    e.d = d
    e.m = m
    history[i] = e
    pairs = [(history[a], history[b]) for a, b in part(i)]
    if not i:
        e.inv = inv0
        e.ix = ff0
    else:
        e.inv = scale(mm(inv0, addm(*(mm(a.h, b.inv) for a, b in pairs[:-1]))), -1)
    e.f = (1 if not i else zero) - add(*(a.x * b.y for a, b in pairs))
    if i:
        e.ix = -ff0 * add(*(a.f * b.ix for a, b in pairs[:-1]))
    e.ix2 = add(*(a.ix * b.ix for a, b in pairs))
    e.ga = ga(e.h, d, m)
    e.ch = sumg(*(cg(a.inv, b.ga) for a, b in pairs))
    e.p = grad(e.x, d, m)
    e.q = grad(e.y, d, m)
    e.xx = addm(*(pv(a.p, b.p) for a, b in pairs))
    e.yy = addm(*(pv(a.q, b.q) for a, b in pairs))
    e.xy = addm(*(pv(a.p, b.q) for a, b in pairs))
    e.fx = add(*(a.ix * b.x for a, b in pairs))
    e.fy = add(*(a.ix * b.y for a, b in pairs))
    e.hxx = addm(
        hess(e.p, d, m),
        *(scale(cder(a.ch, b.p), -1) for a, b in pairs),
        *(scale(a.xx, 2 * b.fy) for a, b in pairs),
    )
    e.hyy = addm(
        hess(e.q, d, m),
        *(scale(cder(a.ch, b.q), -1) for a, b in pairs),
        *(scale(a.yy, 2 * b.fx) for a, b in pairs),
    )
    fe = add(*(trc(a.inv, b.hxx) for a, b in pairs))
    ge = add(*(trc(a.inv, b.hyy) for a, b in pairs))
    rc = addm(
        rd(e.ch, d, m),
        *(rp(a.ch, b.ch) for a, b in pairs),
        *(sym(lambda j, k: -(a.xy[j][k] + a.xy[k][j]) * b.ix2) for a, b in pairs),
    )
    return rc, fe, ge


bg = {}


def check(eq, k=""):
    h, x, q = eq
    for j, v in enumerate([x, q] + [v for p in h for v in p]):
        assert not v, (k, j, len(v.p), str(v)[:200])


check(apply(bg, 0, (h0, q0, qb0), 0, 0), "background")


def eq(field, d, m):
    return apply(dict(bg), 1, field, d, m)
