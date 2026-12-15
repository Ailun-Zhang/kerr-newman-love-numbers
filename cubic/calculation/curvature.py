"""Exact Q[u,r,y,r^-1,(1-y²)^±1/2]/u^(N+1). No expansion in r. python-flint 0.9."""

from flint import fmpq_mpoly_ctx, fmpq_mpoly, fmpq
from functools import lru_cache
import os

N = int(os.environ.get("CUBIC_ORDER", "15"))
C = fmpq_mpoly_ctx.get(["u", "r", "y"])
U, R, Y = C.gens()
S = 1 - Y**2
mod = U ** (N + 1)
one = C.constant(1)


@lru_cache(None)
def shift(j, k):
    assert j >= 0 and k >= 0
    return R**j * S**k


def trim(p):
    return p % mod if p and p.degrees()[0] > N else p


def scalar(n):
    if isinstance(n, F):
        return n
    return F(C.constant(n))


class F:
    __slots__ = ("p", "a", "b")

    def __init__(self, p, a=0, b=0):
        self.p, self.a, self.b = p, a, b

    def __bool__(self):
        return bool(self.p)

    def __neg__(self):
        return F(-self.p, self.a, self.b)

    def __add__(self, x):
        if not x:
            return self
        if not self:
            return scalar(x)
        if not isinstance(x, F):
            x = scalar(x)
        a, b = min(self.a, x.a), min(self.b, x.b)
        if (self.b - x.b) % 2:
            raise ValueError(("sine parity", self, x))
        p = self.p * shift(self.a - a, (self.b - b) // 2) + x.p * shift(x.a - a, (x.b - b) // 2)
        return F(p, a, b)

    __radd__ = __add__

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return (-self) + x

    def __mul__(self, x):
        if not (x and self):
            return Z
        if isinstance(x, F):
            return F(trim(self.p * x.p), self.a + x.a, self.b + x.b)
        return F(self.p * x, self.a, self.b)

    __rmul__ = __mul__

    def __truediv__(self, x):
        if isinstance(x, F):
            return self * x**-1
        return F(self.p / x, self.a, self.b)

    def __rtruediv__(self, x):
        return (self**-1) * x

    def __pow__(self, n):
        if n == 0:
            return O
        if n > 0:
            return F(trim(self.p**n), self.a * n, self.b * n)
        if self.p == one:
            return F(one, self.a * n, self.b * n)
        if n != -1:
            return (self**-1) ** (-n)
        # inverse of a spin polynomial whose constant term is a monomial in r
        q = self.p % U
        [(ij, v)] = q.terms()
        assert ij[2] == 0
        base = F(one / v, -ij[1] - self.a, -self.b)
        e = 1 - self * base
        f = O
        for j in range(N):
            f = 1 + e * f
        return f * base

    def dr(self):
        if not self.a:
            return F(self.p.derivative(1), 0, self.b)
        return F(self.p.derivative(1) * R + self.a * self.p, self.a - 1, self.b)

    def dy(self):
        if not self.b:
            return F(self.p.derivative(2), self.a, 0)
        return F(self.p.derivative(2) * S - self.b * Y * self.p, self.a, self.b - 2)

    def norm(self):
        if not self:
            return Z
        a, b, p = self.a, self.b, self.p
        t = min(i[1] for i in p.monoms())
        if t:
            p = p // R**t
            a += t
        while p.degrees()[2] >= 2:
            pol, rem = divmod(p, S)
            if rem:
                break
            b += 2
            p = pol
        return F(p, a, b)

    def __repr__(self):
        return ("r^%d t^%d (%s)" % (self.a, self.b, str(self.p))) if self.p else "0"


Z = F(C.constant(0))
O = F(one)
u, r, y, t = F(U), F(one, 1), F(Y), F(one, 0, 1)
s = t**2
ix = range(4)
Dlt = r * r - 2 * r - u * u
H = r * r - u * u
Sig = r * r - u * u * y * y
si = Sig**-1
g = [
    [1 - 2 * r * si, -O, Z, -2 * r * si * u * s],
    [-O, Z, Z, -u * s],
    [Z, Z, -Sig / s, Z],
    [-2 * r * si * u * s, -u * s, Z, s * (H - 2 * r * si * u * u * s)],
]
# g^-1 from ingoing Kerr
gi = [
    [si * u * u * s, -H * si, Z, -u * si],
    [-H * si, -Dlt * si, Z, -u * si],
    [Z, Z, -s * si, Z],
    [-u * si, -u * si, Z, si / s],
]
assert not any(sum(g[i][k] * gi[k][j] for k in ix) - int(i == j) for i in ix for j in ix)


def mat(f):
    return [[f(i, j) for j in ix] for i in ix]


def mul(a, b):
    return mat(lambda i, j: sum(a[i][k] * b[k][j] for k in ix))


def deriv(F, i, m):
    return Z if i == 0 else F.dr() if i == 1 else F.dy() if i == 2 else F * m


def compact(h):
    return mat(lambda a, b: h[a][b].norm())


class K:
    def __init__(self, sign, m):
        h = u * sign
        self.db = lambda p: (-t * p.dy() + m * sign * p / t) / (r - h * y)
        self.rho = rho = -1 / (r - h * y)
        self.rb = rb = -1 / (r + h * y)
        self.beta = -rb * y / (2 * t)
        self.bb = -rho * y / (2 * t)
        self.pi = h * t * rho * rho
        self.alpha = self.pi - self.bb
        self.tau = -h * t * si
        self.tb = h * t * si
        self.mu = rho * si / 2
        self.mub = rb * si / 2
        self.n_down = [si / 2, Z, Z, u * s * si / 2]
        self.n_up = [Z, -si / 2, Z, Z]
        self.b_up = [-h * t / (r - h * y), Z, -t / (r - h * y), sign / t / (r - h * y)]
        self.b_down = [-h * t / (r - h * y), Z, (r + h * y) / t, sign * H * t / (r - h * y)]
        for i in ix:
            assert not (sum(g[i][j] * self.b_up[j] for j in ix) - self.b_down[i])


def gamma_lower(h, m):
    return [
        mat(lambda i, j: (deriv(h[k][j], i, m) + deriv(h[i][k], j, m) - deriv(h[i][j], k, m)) / 2)
        for k in ix
    ]


def raise_index(up, l):
    return [compact(mat(lambda i, j: sum(up[k][p] * l[p][i][j] for p in ix))) for k in ix]


def plus(*aa):
    return mat(lambda i, j: sum(a[i][j] for a in aa))


gb = raise_index(gi, gamma_lower(g, 0))


def cn(R, p, q):
    return sum(R[i][j] * p[i] * q[j] for i in ix for j in ix).norm()


def source(R, m, sign=1):
    k = K(sign, m)
    db = k.db
    al, bb, pi, rho, rb = k.alpha, k.bb, k.pi, k.rho, k.rb
    n, b = k.n_up, k.b_up
    nm, mm, nn = cn(R, n, b), cn(R, b, b), cn(R, n, n)
    A = db(nm) + (-2 * k.tb + 2 * al) * nm + si * mm.dr() / 2 - (2 * k.mu - k.mub) * mm
    B = -si * nm.dr() / 2 + (2 * k.mu + 2 * k.mub) * nm - db(nn) - (-k.tb + 2 * bb + 2 * al) * nn
    res = si / 2 * (-A.dr() + 7 * rho * A) + db(B) + (-k.tb + bb + 3 * al + 4 * pi) * B
    return (Sig * (r - sign * u * y) ** 4 * res / 2).norm()


def integral(f):
    f = f.norm()
    assert f.b % 2 == 0 and f.b >= 0, f
    p = f.p * S ** (f.b // 2)
    z = {}
    for (i, j, k), v in p.terms():
        if k % 2 == 0:
            z[i, j, 0] = z.get((i, j, 0), 0) + 2 * v / (k + 1)
    return F(C.from_dict(z), f.a).norm()


def checkdiv(R2, m):
    T = mul(gi, R2)
    trace = sum(T[i][i] for i in ix)
    for j in ix:
        z = (
            sum(
                deriv(T[i][j], i, m)
                + sum(gb[i][i][k] * T[k][j] - gb[k][i][j] * T[i][k] for k in ix)
                for i in ix
            )
            - deriv(trace, j, m) / 2
        )
        assert not z, (j, z)
