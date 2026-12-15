"""Exact projection of a stationary ORG Hertz mode through the three-dimensional
Ernst quotient. Variables R,B record radial derivative order and H vs S H'.
Use +--- for the coordinate perturbation matrices and -+++ for physical k=g(K).
"""
import flint as ft
import itertools, math, time
from functools import lru_cache
ft.ctx.threads = 1
C = ft.fmpq_mpoly_ctx.get(['r', 'u', 'y', 'ell2', 'm', 'R', 'B'])
r0, u0, y0, l0, m0, T, Q = C.gens()
one = C.constant(1)
bases = (r0 - u0 * y0, r0 + u0 * y0, r0 * r0 - 2 * r0 - u0 * u0, r0 * r0 - 2 * r0 - u0 * u0 * y0 * y0, 1 - y0 * y0)

@lru_cache(None)
def prod0(p):
    return math.prod((b ** int(e) for b, e in zip(bases, p) if e), start=one)
zpow = (0, 0, 0, 0, 0)


class Rat:

    def __init__(self, p, e=zpow):
        p = p if isinstance(p, ft.fmpq_mpoly) else C.constant(p)
        if not p:
            self.num = p
            self.pow = zpow
            return
        d = list(e)
        for i, b in enumerate(bases):
            while d[i]:
                q, r = divmod(p, b)
                if r:
                    break
                d[i] -= 1
                p = q
        self.num = p
        self.pow = tuple(d)

    def __bool__(self):
        return bool(self.num)

    def __neg__(self):
        return Rat(-self.num, self.pow)

    def __add__(self, other):
        q = coerce(other)
        if not q:
            return self
        if not self:
            return q
        e = tuple((max(x, y) for x, y in zip(self.pow, q.pow)))
        return Rat(self.num * prod0(tuple((a - b for a, b in zip(e, self.pow)))) + q.num * prod0(tuple((a - b for a, b in zip(e, q.pow)))), e)
    __radd__ = __add__

    def __sub__(self, o):
        return self + -coerce(o)

    def __rsub__(self, o):
        return -self + o

    def __mul__(self, o):
        q = coerce(o)
        return Rat(self.num * q.num, tuple((x + y for x, y in zip(self.pow, q.pow))))
    __rmul__ = __mul__

    def __truediv__(self, n):
        return Rat(self.num / n, self.pow)

    def d(self, i):
        v = Rat(self.num.derivative(i), self.pow)
        for j, n in enumerate(self.pow):
            if n and bases[j].derivative(i):
                arr = list(self.pow)
                arr[j] += 1
                v -= Rat(n * self.num * bases[j].derivative(i), arr)
        return v

    def __repr__(self):
        return f'({self.num})/({self.pow})'


def coerce(v):
    return v if isinstance(v, Rat) else Rat(v)
r, u, y, L, m, R, B = map(Rat, C.gens())
rz, rw, rd, ra, rs = [Rat(1, tuple((int(i == j) for j in range(5)))) for i in range(5)]
Z, W, D, A, S = map(Rat, bases)
Sig = Z * W
si = rz * rw
H = r * r - u * u
x = r - 1
X = x - u * y
Xc = x + u * y
O = Rat(1)
z = Rat(0)
v4 = range(4)
v3 = range(1, 4)
g = [[1 - 2 * r * si, -O, z, -2 * r * si * u * S], [-O, z, z, -u * S], [z, z, -Sig * rs, z], [-2 * r * si * u * S, -u * S, z, S * (H - 2 * r * si * u * u * S)]]
gi = [[si * u * u * S, -H * si, z, -u * si], [-H * si, -D * si, z, -u * si], [z, z, -S * si, z], [-u * si, -u * si, z, si * rs]]


def mat(fn):
    return [[fn(i, j) for j in v4] for i in v4]


def dot(a, b):
    return mat(lambda i, j: sum((a[i][k] * b[k][j] for k in v4)))


def nabla(p, j, mode=True):
    if not p or j == 0:
        return z
    if j == 1:
        return p.d(0) + (R * p if mode else z)
    if j == 2:
        val = p.d(2)
        if mode:
            q = Rat(p.num.derivative(6), p.pow)
            val += (p - q * B) * B * rs + q * (m * m * rs - L)
        return val
    return m * p if mode else z


def ddir(p, n):
    return sum((n[j] * nabla(p, j) for j in v3))


def curl(v, mode=True):
    return mat(lambda i, j: nabla(v[j], i, mode) - nabla(v[i], j, mode))


def proj(v, h, n):
    return sum((v[i] * h[i][j] * n[j] for i in v3 for j in v3))


def field(e):
    z1, w = (rz, rw) if e == 1 else (rw, rz)
    H1 = (L - 2) * (B + e * m)
    G = 2 * (y + e * m) * (B + e * m) - L * S
    N = [O, z, z, u * S]
    b = [-e * u, z, Sig * rs, e * H]
    nn = -(L * (L - 2) - 2 * e * u * z1 * H1) * w * w
    bb = -(R * R - 2 * z1 * R) * G * w * w
    nb = -((R - z1 - w) * H1 - e * u * (z1 - w) * G * R) * w * w
    return mat(lambda i, j: nn * N[i] * N[j] + bb * b[i] * b[j] + nb * (N[i] * b[j] + N[j] * b[i]))


def quotient(e):
    h = field(e)
    assert not sum((h[i][j] * gi[i][j] for i in v4 for j in v4))
    k = [-v for v in g[0]]
    dk = curl(k, False)
    p = [-v for v in h[0]]
    dp = curl(p)
    inv = dot(dot(gi, h), gi)
    inv = mat(lambda i, j: -inv[i][j])
    a = dot(dot(inv, dk), gi)
    b = dot(dot(gi, dp), gi)
    c = dot(dot(gi, dk), inv)
    f = mat(lambda i, j: a[i][j] + b[i][j] + c[i][j])
    # vol_vryw=+i Σ, so -i δ*dk gives +Σ δ(dk)^kl in the chart.
    alph = [z] + [dp[0][i] + Sig * f[j][k] for i, j, k in [(1, 2, 3), (2, 3, 1), (3, 1, 2)]]
    dX = [Z * Z * h0 / 2 for h0 in alph]
    dh = mat(lambda i, j: -h[0][0] * g[i][j] - g[0][0] * h[i][j] + g[0][i] * h[0][j] + g[0][j] * h[0][i])
    return (dh, dX)


def extract(e, sign):
    h, dX = quotient(e)
    N = [z, u, O, sign * rs + (1 + sign) * u * u * rd]
    V = [z, D * ra, -u * S * ra, u * ra]
    kap = 2 * u * X * ra
    om = X * (D - u * u * S) * ra * ra
    p = sum((N[i] * dX[i] for i in v3)) - proj(V, h, N)
    q = proj(N, h, N)
    return S * ra * ra * (ddir(p, N) - kap * p + (ddir(q, V) - 2 * om * q) / 2)


def reduce_vacuum(v):
    # Δ^3 times U^(0..4) reduced on (U,U') for a gravitational Hertz leg
    p = m * u
    d1 = 2 * x
    aa = [[O, z], [z, O], [L - 2, d1 - 2 * p], [-2 * p * (L - 2), L * D - 2 * p * (d1 - 2 * p)], [(L - 2) * (L * D + (d1 + 2 * p) * 2 * p), L * D * (d1 - 2 * p) - (d1 + 2 * p) * (L * D - 2 * p * (d1 - 2 * p))]]
    terms = [{} for _ in aa]
    for key, val in v.num.terms():
        idx = list(map(int, key))
        k = idx[5]
        idx[5] = 0
        assert idx[6] in (0, 1)
        terms[k][tuple(idx)] = val
    vals = []
    for j in (0, 1):
        vals.append(sum((Rat(C.from_dict(t), v.pow) * aa[k][j] * Rat(bases[2] ** (3 - max(k - 1, 0))) for k, t in enumerate(terms))))
    return vals


def main():
    for e, sg in itertools.product((1, -1), repeat=2):
        out = extract(e, sg)
        A2 = 2 * (y + sg * m) * (B + sg * m) * rs - L
        pred = -(L * (L - 2) * rd * rd if sg == 1 else R * R * R * R) * A2 if e == -1 else z
        rem = reduce_vacuum(out - pred)
        print('Gravity projection', e, sg, 'passed') if not any(rem) else None
        if any(rem):
            for v, w in zip(reduce_vacuum(out), reduce_vacuum(pred)):
                if v and w:
                    print('ratio', v.num.leading_coefficient() / w.num.leading_coefficient(), 'powers', v.pow, w.pow)
            raise RuntimeError('nonzero residual')
    print('PASS general gravity quotient reconstruction, both branches and both chiralities')
if __name__ == '__main__':
    main()
