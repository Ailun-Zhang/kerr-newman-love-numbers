"""Exact rational functions with localized factors Z-, Z+ and powers of sin(theta)."""
from flint import fmpq_mpoly_ctx, fmpq_mpoly, fmpq
from functools import lru_cache
import flint
flint.ctx.threads = 1
N = None
C = fmpq_mpoly_ctx.get(['r', 'u', 'y', 'la', 'lb', 'mm'])
R, U, Y, LA, LB, MW = C.gens()
MM = MW
S = 1 - Y ** 2
A = R - U * Y
B = R + U * Y
one = C.constant(1)

@lru_cache(None)
def shift(j, k, p):
    assert min(j, k, p) >= 0
    return A ** j * B ** k * S ** p


def scalar(n):
    if isinstance(n, F):
        return n
    return F(C.constant(n))


class F:
    __slots__ = ('p', 'a', 'b', 'c')

    def __init__(self, p, a=0, b=0, c=0):
        self.p, self.a, self.b, self.c = (p, a, b, c)

    def __bool__(self):
        return bool(self.p)

    def __neg__(self):
        return F(-self.p, self.a, self.b, self.c)

    def __add__(self, o):
        if not o:
            return self
        if not self:
            return scalar(o)
        if not isinstance(o, F):
            o = scalar(o)
        a, b, c = (min(self.a, o.a), min(self.b, o.b), min(self.c, o.c))
        if (self.c - o.c) % 2:
            raise ValueError(('parity', self, o))
        p = self.p * shift(self.a - a, self.b - b, (self.c - c) // 2) + o.p * shift(o.a - a, o.b - b, (o.c - c) // 2)
        return F(p, a, b, c)
    __radd__ = __add__

    def __sub__(self, o):
        return self + -o

    def __rsub__(self, o):
        return -self + o

    def __mul__(self, o):
        if not self or not o:
            return Z
        if isinstance(o, F):
            return F(self.p * o.p, self.a + o.a, self.b + o.b, self.c + o.c)
        return F(self.p * o, self.a, self.b, self.c)
    __rmul__ = __mul__

    def __truediv__(self, o):
        if isinstance(o, F):
            return self * o ** (-1)
        return F(self.p / o, self.a, self.b, self.c)

    def __rtruediv__(self, o):
        return self ** (-1) * o

    def __pow__(self, n):
        if n == 0:
            return O
        if n > 0:
            return F(self.p ** n, self.a * n, self.b * n, self.c * n)
        v = self.norm()
        if not v.p.is_constant():
            raise ZeroDivisionError(str(v))
        return F((one / v.p) ** (-n), v.a * n, v.b * n, v.c * n)

    def dr(self):
        f = F(self.p.derivative(0), self.a, self.b, self.c)
        if self.a:
            f += F(self.p * self.a, self.a - 1, self.b, self.c)
        if self.b:
            f += F(self.p * self.b, self.a, self.b - 1, self.c)
        return f

    def dy(self):
        f = F(self.p.derivative(2), self.a, self.b, self.c)
        if self.a:
            f += F(-self.p * self.a * U, self.a - 1, self.b, self.c)
        if self.b:
            f += F(self.p * self.b * U, self.a, self.b - 1, self.c)
        if self.c:
            f += F(-self.p * self.c * Y, self.a, self.b, self.c - 2)
        return f

    def norm(self):
        if not self:
            return Z
        a, b, c, p = (self.a, self.b, self.c, self.p)
        while p.degrees()[0] >= 1:
            q, t = divmod(p, A)
            if t:
                break
            p = q
            a += 1
        while p.degrees()[0] >= 1:
            q, t = divmod(p, B)
            if t:
                break
            p = q
            b += 1
        while p.degrees()[2] >= 2:
            q, t = divmod(p, S)
            if t:
                break
            p = q
            c += 2
        return F(p, a, b, c)

    def __repr__(self):
        return '(%s) zm^%d zp^%d t^%d' % (str(self.p), self.a, self.b, self.c) if self else '0'
Z = F(C.constant(0))
O = F(one)
u, r, y, t = (F(U), F(R), F(Y), F(one, 0, 0, 1))
m = F(MW)
s = t ** 2


def polynomial(l, m, sign=1):
    n = l + 2
    p = [Z] * (n + 2)
    p[n] = O
    for j in range(n - 1, -1, -1):
        p[j] = ((j + 2) * (j + 1) * (1 + u * u) * p[j + 2] - 2 * sign * u * m * (j + 1) * p[j + 1]) / ((j - n) * (j + n - 3))
    return sum((v * (r - 1) ** j for j, v in enumerate(p) if v))
