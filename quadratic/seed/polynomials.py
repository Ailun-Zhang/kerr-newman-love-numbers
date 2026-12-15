"""Exact Q[u,r,y,r^-1,(1-y²)^±1/2]/u^(N+1). No expansion in r. python-flint 0.9."""
from flint import fmpq_mpoly_ctx, fmpq_mpoly, fmpq
from functools import lru_cache
import flint
flint.ctx.threads = 1
N = 7
C = fmpq_mpoly_ctx.get(['u', 'r', 'y'])
U, R, Y = C.gens()
S = 1 - Y ** 2
mod = U ** (N + 1)
one = C.constant(1)

@lru_cache(None)
def shift(j, k):
    assert j >= 0 and k >= 0
    return R ** j * S ** k


def trim(p):
    return p % mod if p and p.degrees()[0] > N else p


def scalar(n):
    if isinstance(n, F):
        return n
    return F(C.constant(n))


class F:
    __slots__ = ('p', 'a', 'b')

    def __init__(self, p, a=0, b=0):
        self.p, self.a, self.b = (p, a, b)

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
        a, b = (min(self.a, x.a), min(self.b, x.b))
        if (self.b - x.b) % 2:
            raise ValueError(('sine parity', self, x))
        p = self.p * shift(self.a - a, (self.b - b) // 2) + x.p * shift(x.a - a, (x.b - b) // 2)
        return F(p, a, b)
    __radd__ = __add__

    def __sub__(self, x):
        return self + -x

    def __rsub__(self, x):
        return -self + x

    def __mul__(self, x):
        if not (x and self):
            return Z
        if isinstance(x, F):
            return F(trim(self.p * x.p), self.a + x.a, self.b + x.b)
        return F(self.p * x, self.a, self.b)
    __rmul__ = __mul__

    def __truediv__(self, x):
        if isinstance(x, F):
            return self * x ** (-1)
        return F(self.p / x, self.a, self.b)

    def __rtruediv__(self, x):
        return self ** (-1) * x

    def __pow__(self, n):
        if n == 0:
            return O
        if n > 0:
            return F(trim(self.p ** n), self.a * n, self.b * n)
        if self.p == one:
            return F(one, self.a * n, self.b * n)
        if n != -1:
            return (self ** (-1)) ** (-n)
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
        a, b, p = (self.a, self.b, self.p)
        t = min((i[1] for i in p.monoms()))
        if t:
            p = p // R ** t
            a += t
        while p.degrees()[2] >= 2:
            pol, rem = divmod(p, S)
            if rem:
                break
            b += 2
            p = pol
        return F(p, a, b)

    def __repr__(self):
        return 'r^%d t^%d (%s)' % (self.a, self.b, str(self.p)) if self.p else '0'
Z = F(C.constant(0))
O = F(one)
u, r, y, t = (F(U), F(one, 1), F(Y), F(one, 0, 1))
s = t ** 2


def polynomial(l, m, sign=1):
    n = l + 2
    p = [Z] * (n + 2)
    p[n] = O
    for j in range(n - 1, -1, -1):
        p[j] = ((j + 2) * (j + 1) * (1 + u * u) * p[j + 2] - 2 * sign * u * m * (j + 1) * p[j + 1]) / ((j - n) * (j + n - 3))
    return sum((v * (r - 1) ** j for j, v in enumerate(p) if v))
