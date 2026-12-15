"""Exact induction certificate in the spin-series index N. Field is Q(N)."""
from flint import fmpq, fmpq_poly as poly
from functools import lru_cache
from math import factorial, comb
from fractions import Fraction as Q
from collections import defaultdict
import math
from polynomials import S
X = poly([0, 1])


class Rat:

    def __init__(self, p=0, q=1):
        p = poly(p)
        q = poly(q)
        assert q
        h = p.gcd(q)
        self.p = p // h
        self.q = q // h
        cf = self.q.leading_coefficient()
        self.p /= cf
        self.q /= cf

    def __bool__(self):
        return bool(self.p)

    def __mul__(self, z):
        if isinstance(z, Rat):
            return Rat(self.p * z.p, self.q * z.q)
        return Rat(self.p * z, self.q)

    def __neg__(self):
        return Rat(-self.p, self.q)

    def __truediv__(self, z):
        return Rat(self.p, self.q * z)

    def __add__(self, z):
        return Rat(self.p * z.q + self.q * z.p, self.q * z.q)

    def __sub__(self, z):
        return self + -z

    def shift(self, i):
        return Rat(self.p(X - i), self.q(X - i))

    def __repr__(self):
        return '(' + str(self.p) + ')/(' + str(self.q) + ')'

    def at(self, n):
        return self.p(n) / self.q(n)

@lru_cache(None)
def pf(a, b):
    # Coefficients of (1−z)^−a(1+z)^−b at the two poles. Tuple (sign, power, weight)
    parts = []
    for n1, n2, sign in ((a, b, 1), (b, a, -1)):
        if not n1:
            continue
        if not n2:
            parts.append((sign, n1, Q(1)))
            continue
        for j in range(n1):
            parts.append((sign, n1 - j, Q(comb(n2 + j - 1, j), 2 ** (n2 + j))))
    return parts

@lru_cache(None)
def denom(a, b, n):
    if n < 0:
        return Q()
    return sum((sg ** n * comb(n + p - 1, p - 1) * v for sg, p, v in pf(a, b)), Q())

@lru_cache(None)
def symden(a, b, h, par):
    v = poly([0])
    for sg, p, w in pf(a, b):
        coeff = fmpq(w.numerator, w.denominator * factorial(p - 1))
        v += poly([1]) * math.prod([X + t - h for t in range(1, p)]) * coeff * sg ** ((par - h) % 2)
    return v


def prepare(w, j):
    assert w.a <= 0 and w.b <= 0 and (w.c >= 0) and (w.c % 2 == 0)
    a, b = (-w.a, -w.b)
    assert (a, b) == ((0, 3) if j == 2 else (5, 3))
    p = w.p * S ** (w.c // 2)
    deg = 3 if j == 2 else 5
    d = [{} for _ in range(deg + 1)]
    for (i, h, k), v in p.terms():
        i, h, k = map(int, (i, h, k))
        n = 4 - j + a + b - i - h
        assert 0 <= n <= deg, (j, n, i, h)
        d[n][h, k] = Q(str(v))
    return (a, b, d)


def coefficient(data, n, l):
    a, b, d = data
    return sum((2 * v * denom(a, b, n - h) / (n - h + k + 1) for (h, k), v in d[l].items() if n >= h and (not (n - h + k) % 2)), Q())


def sym_coeff(data, l, par):
    a, b, d = data
    v = Rat()
    for (h, k), value in d[l].items():
        if (par - h + k) % 2:
            continue
        num = symden(a, b, h, par) * fmpq(2 * value.numerator, value.denominator)
        v += Rat(num, X + k - h + 1)
    return v


def diag(k, j):
    return (k - (2 - j)) * (k + j + 3)


def expand_all(data, j, m, nmax):
    D = len(data[2]) - 1
    f = [defaultdict(Q) for _ in range(D + 1)]
    for n in range(nmax + 1):
        rhs = [coefficient(data, n, l) for l in range(D + 1)]
        for l in range(D + 1):
            k = 4 - j - n - l
            rhs[l] -= 2 * m * (k + 1) * f[l][n - 1] - (k + 2) * (k + 1) * f[l][n - 2]
        for l in range(D, 0, -1):
            k = 5 - j - n - l
            if k >= -j:
                break
            f[l - 1][n] = -rhs[l] / (2 * k * (k + j))
            rhs[l - 1] -= diag(k, j) * f[l - 1][n]
            rhs[l] = Q()
        for l in range(D + 1):
            k = 4 - j - n - l
            if k < -j:
                break
            if k == 2 - j:
                continue
            z = rhs[l] / diag(k, j)
            rhs[l] = Q()
            f[l][n] = z
            if k != -j:
                assert l < D or not z, (j, m, n, l, k, z)
                if l < D:
                    rhs[l + 1] += 2 * k * (k + j) * z
        assert not any(rhs), (j, m, n, rhs)
    return f


def induct(data, j, m):
    D = len(data[2]) - 1
    hmax = max((h for row in data[2] for h, k in row))
    base = max(6, hmax) + 2 * D
    fs = expand_all(data, j, m, base + 6)
    out = [{} for _ in range(D + 1)]
    out[D] = {0: Rat(), 1: Rat()}
    for l in reversed(range(D + 1)):
        for par in (0, 1):
            k = 4 - j - X - l
            src = sym_coeff(data, l, par)
            res = src - out[l][par] * diag(k, j) - out[l][1 - par].shift(1) * (2 * m * (k + 1)) + out[l][par].shift(2) * ((k + 2) * (k + 1))
            if l:
                out[l - 1][par] = -res / (2 * (k + 1) * (k + 1 + j))
            else:
                assert not res, (j, m, l, par, res)
    for n in range(base, base + 7):
        for l in range(D + 1):
            assert str(out[l][n % 2].at(n)) == str(fs[l][n]), (n, l, out[l][n % 2], fs[l][n])
    for row in out:
        for v in row.values():
            if v:
                # Each reduced denominator follows from linear factors only.
                fac = v.q.factor()[1]
                assert all((p.degree() == 1 and -p[0] / p[1] < base for p, e in fac)), fac
    return (base, fs, out)


def qstr(poly0):
    return [str(a) for a in poly0]
