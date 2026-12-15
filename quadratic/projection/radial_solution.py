"""Close the all-spin series in Q(z)+Q(z) atanh(z) with z=u/r.
Independently integrate the angular rational functions and check the full radial ODE.
Each output field entry is (P(z)+T(z) atanh(z))/(z^7(1-z²)^4), ascending coefficients.
"""
from radial_series import *


def zpow(h):
    return Rat(X ** h) if h >= 0 else Rat(1, X ** (-h))


def word(v):
    return fmpq(str(v))


def dz(rat):
    return Rat(rat.p.derivative() * rat.q - rat.p * rat.q.derivative(), rat.q ** 2)


class Pair:
    __slots__ = ('P', 'T')

    def __init__(self, p=None, t=None):
        self.P = p if p is not None else Rat()
        self.T = t if t is not None else Rat()

    def __add__(self, w):
        return Pair(self.P + w.P, self.T + w.T)

    def __neg__(self):
        return Pair(-self.P, -self.T)

    def __sub__(self, w):
        return self + -w

    def __mul__(self, w):
        return Pair(self.P * w, self.T * w)

    def euler(self, t):
        return Pair(self.P * t - (dz(self.P) + Rat(self.T.p, self.T.q * (1 - X ** 2))) * X, self.T * t - dz(self.T) * X)

    def __bool__(self):
        return bool(self.P or self.T)

    def dump(self):
        p, t = (a * (X ** 7 * (1 - X ** 2) ** 4) for a in (self.P, self.T))
        assert p.q == 1 and t.q == 1, (p.q, t.q)
        return [qstr(p.p), qstr(t.p)]

    def __repr__(self):
        return str(self.P) + ' + (' + str(self.T) + ') atanh(z)'


def binfac(n, sg):
    v = 1 + sg * X
    return Rat(v ** n) if n >= 0 else Rat(1, v ** (-n))


def mon(k):
    # Integral of (1−s x)^(k−1) on [−z,z], independent of s=±1.
    if k == 0:
        return Pair(Rat(), Rat(2))
    return Pair((binfac(k, 1) - binfac(k, -1)) / k)

@lru_cache(None)
def int_pow(a, b, k):
    # First decompose the denominator by exact univariate polynomial division.
    base = (1 - X) ** a * (1 + X) ** b
    top = X ** k
    remainder = Rat(top, base)
    out = Pair()
    # Residues at both poles. Remove each singularity explicitly.
    for sg, deg in ((1, a), (-1, b)):
        if not deg:
            continue
        z0 = poly([1, -sg])
        # Compute the Taylor coefficients of the regularized rational function
        # at x=sg, parametrized by q=1−sg*x.
        den = base // z0 ** deg
        re = Rat(top, den)
        for n in range(deg):
            coef = re.at(sg) * (-sg) ** n / factorial(n)
            p = deg - n
            out += mon(1 - p) * coef
            remainder -= Rat(coef, z0 ** p)
            re = dz(re)
    assert remainder.q == 1
    for exp, v in enumerate(remainder.p):
        if v and (not exp % 2):
            out += Pair(Rat(2 * v / (exp + 1) * X ** (exp + 1)))
    return out


def integral_exact(record):
    a, b = record['powers']
    out = []
    for row in record['source']:
        z = Pair()
        byk = defaultdict(lambda: poly([0]))
        for h, k, value in row:
            byk[k] += X ** h * word(value)
        for k, coeff in byk.items():
            z += int_pow(a, b, k) * (Rat(coeff) * zpow(-1 - k))
        out.append(z)
    return out


def close_piece(start, prefix, seq):
    field = Pair(Rat(poly([word(v) for v in prefix])))
    for par, (p, q) in enumerate(seq):
        a, b = (poly([word(v) for v in p]), poly([word(v) for v in q]))
        rem, proper = divmod(a, b)
        assert rem.degree() <= 3
        n0 = start + (par - start) % 2
        gp = Rat(X ** n0, 1 - X ** 2)
        for value in rem:
            field += Pair(gp * value)
            gp = dz(gp) * X
        for pol, ex in b.factor()[1]:
            assert ex == 1 and pol.degree() == 1
            root = int(-pol[0] / pol[1])
            assert (root - par) % 2 and root < n0 and (not pol(root))
            residue = a(root) / b.derivative()(root)
            proper -= residue * (b // (X - root))
            part = Rat()
            for h in range(1, n0 - root, 2):
                part -= zpow(h + root) * (residue / h)
            field += Pair(part, zpow(root) * residue)
        assert not proper
    return field


def verify_ode(j, m, sol, source_exact):
    low = Pair()
    for d, field in enumerate(sol):
        h = 4 - j - d
        dr = field.euler(h)
        d2 = dr.euler(h - 1)
        lhs = d2 * (1 - X ** 2) + dr * (2 * (j + 1) + 2 * m * X) - field * ((2 - j) * (3 + j)) - low
        rem = lhs - source_exact[d]
        assert not rem, (d, rem)
        low = (d2 + dr * (j + 1)) * 2
    assert not low, low
