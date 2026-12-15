"""Direct vacuum R_ij of the secular metric after clock, angle and centre changes.

Differentiate the metric itself, including its explicit t and log dependence.
All products are polarized on seven monomials (three independent labels).
"""

import time
from secular import Qrat, unit, zero, u, z, du
from geom import I, c, s, W, der, gi
import itertools
from functools import lru_cache


class Jet:
    """A radial degree d means r^d (p + t a/r + log(r) b)."""

    __slots__ = ("p", "a", "b")

    def __init__(self, p=zero, a=zero, b=zero):
        self.p, self.a, self.b = p.norm(), a.norm(), b.norm()

    def __bool__(self):
        return bool(self.p or self.a or self.b)

    def __neg__(self):
        return Jet(-self.p, -self.a, -self.b)

    def __add__(self, v):
        if not v:
            return self
        if not self:
            return v
        return Jet(self.p + v.p, self.a + v.a, self.b + v.b)

    __radd__ = __add__

    def __sub__(self, v):
        return self + (-v)

    def __mul__(self, v):
        if not self or not v:
            return null
        if isinstance(v, Jet):
            assert not ((self.a or self.b) and (v.a or v.b))
            return Jet(self.p * v.p, self.a * v.p + self.p * v.a, self.b * v.p + self.p * v.b)
        return Jet(self.p * v, self.a * v, self.b * v)

    __rmul__ = __mul__

    def derivative(self, d, m, k):
        if k == 0:
            return Jet(self.a)
        if k == 1:
            return Jet(self.p.dr(d) + self.b, self.a.dr(d - 1), self.b.dr(d))
        if k == 2:
            return Jet(*(x.dy() - m * c * x / s for x in (self.p, self.a, self.b)))
        return self * m

    def __repr__(self):
        return f"jet({str(self.p)[:85]},{str(self.a)[:85]},{str(self.b)[:85]})"


null = Jet()
scale_ang = [0, 0, 1, 1]


def matrix(fn):
    return [[fn(i, j) for j in range(4)] for i in range(4)]


def origin_shift(metric, d, m, i, j):
    # X = e_+ at leading Cartesian order. The vector field is X log(r)
    # in the coefficient of G2,-2 G33. Angular harmonics have S^(m/2)
    # removed. Return ordinary and log terms of its Lie derivative.
    X = [zero, unit, -c, -unit / s]
    lie = zero
    ordinary = zero
    for k in I:
        lie += X[k] * der(metric[i][j], d + W[i] + W[j], k, m)
        lie += metric[k][j] * der(X[k], -W[k], i, 1)
        lie += metric[i][k] * der(X[k], -W[k], j, 1)
        if i == 1:
            ordinary += metric[k][j] * X[k]
        if j == 1:
            ordinary += metric[i][k] * X[k]
    return ordinary * z**6, lie * z**6


def metric_data(state, waves, kappa, rotation, rate, translation=zero, envelope=zero, rank=3):
    # T = t + kappa log r.  w_old = w_new + rotation log r on the pair.
    tensors = {}
    for mask in (0, 1, 2, 4, 3, 5, 6, 7):
        metric = state[mask][0]

        def component(i, j, mask=mask, metric=metric):
            p = metric[i][j]
            t = zero
            ell = waves[0][i][j] if mask == 7 else zero
            mult = 2 if rank == 2 and mask == 7 else 1
            if mask in (3, 7) or (rank == 2 and mask == 6):
                seed = state[4 if mask == 7 else 0][0]
                t = du(seed[i][j]) * rate * z**3 * mult
                ell += t * (2 - kappa) * z
                if i == 1:
                    p += seed[3][j] * rotation * z**4 * mult
                if j == 1:
                    p += seed[i][3] * rotation * z**4 * mult
                if mask == 7:
                    ell += seed[i][j] * rotation * rank * z**4 * mult
            if mask == 7 and envelope:
                t += seed[i][j] * envelope * z**3 * mult
                ell -= seed[i][j] * envelope * z**4 * kappa * mult
            if mask in (6, 7) and translation:
                v = mask ^ 6
                ordinary, log = origin_shift(state[v][0], v * 2, v * 2, i, j)
                p += ordinary * translation
                ell += log * translation
            return Jet(p, t, ell)

        raw = matrix(component)

        def transform(i, j, raw=raw):
            value = raw[i][j]
            if i == 1:
                value -= raw[0][j] * (kappa * z)
            if j == 1:
                value -= raw[0][i] * (kappa * z)
            if i == j == 1:
                value += raw[0][0] * (kappa * kappa * z * z)
            return value

        tensors[mask] = matrix(transform)
    return tensors


def verify(state, waves, kappa=zero, rotation=zero, translation=zero, envelope=zero, rank=3):
    assert rank in (2, 3) and (rank == 3 or not translation)
    start = time.time()
    rate = -Qrat(512, 45) * u * (1 - 3 * u**2)
    met = metric_data(state, waves, kappa, rotation, rate, translation, envelope, rank)

    # Invert the sliced background with dT=dt+kappa dr/r.
    def base(i, j):
        val = gi[i][j]
        if i == 0:
            val += gi[1][j] * kappa * z
        if j == 0:
            val += gi[i][1] * kappa * z
        if i == j == 0:
            val += gi[1][1] * (kappa * kappa * z * z)
        return Jet(val)

    inv = {0: matrix(base)}

    @lru_cache(None)
    def split(a):
        return [(i, a ^ i) for i in range(a + 1) if (i | a) == a]

    def mm0(A, B):
        return matrix(lambda i, j: sum((A[i][k] * B[k][j] for k in I), null))

    for a in range(8):
        if a:
            prod = [mm0(met[l], inv[r]) for l, r in split(a) if l]
            inv[a] = mm0(
                inv[0], matrix(lambda i, j, prod=prod: -sum((v[i][j] for v in prod), null))
            )
        for i, j in itertools.product(I, I):
            value = sum((met[l][i][r] * inv[b][r][j] for l, b in split(a) for r in I), null)
            expect = Jet(unit) if not a and i == j else null
            assert not (value - expect), (a, i, j, value)

    def km(a):
        return 2 * bool(a & 1) + 2 * bool(a & 2) + rank * bool(a & 4), 2 * bool(a & 1) - 2 * bool(
            a & 2
        ) + rank * bool(a & 4)

    @lru_cache(None)
    def deriv(a, i, j, k):
        d, m = km(a)
        return met[a][i][j].derivative(d + scale_ang[i] + scale_ang[j], m, k)

    @lru_cache(None)
    def second(a, i, j, k, l):
        d, m = km(a)
        return deriv(a, i, j, k).derivative(
            d + scale_ang[i] + scale_ang[j] + scale_ang[k] - 1, m, l
        )

    @lru_cache(None)
    def gamma(a, i, j, k):
        return (deriv(a, i, j, k) + deriv(a, i, k, j) - deriv(a, j, k, i)) * Qrat(1, 2)

    @lru_cache(None)
    def connection(a, i, j, k):
        return sum((inv[b][i][p] * gamma(t, p, j, k) for b, t in split(a) for p in I), null)

    @lru_cache(None)
    def riemann(a, i, j, k, l):
        if i == j or k == l:
            return null
        if j < i:
            return -riemann(a, j, i, k, l)
        if l < k:
            return -riemann(a, i, j, l, k)
        if (k, l) < (i, j):
            return riemann(a, k, l, i, j)
        h = (
            second(a, i, l, j, k)
            + second(a, j, k, i, l)
            - second(a, i, k, j, l)
            - second(a, j, l, i, k)
        ) * Qrat(1, 2)
        return h + sum(
            (
                connection(b, p, i, l) * gamma(t, p, j, k)
                - connection(b, p, i, k) * gamma(t, p, j, l)
                for b, t in split(a)
                for p in I
            ),
            null,
        )

    for mask in range(8):
        for i, j in itertools.combinations_with_replacement(I, 2):
            ric = sum(
                (
                    inv[b][k][l] * riemann(t, k, i, l, j)
                    for b, t in split(mask)
                    for k, l in itertools.product(I, I)
                ),
                null,
            )
            assert not ric, (mask, i, j, ric)
        print("Direct metric", mask, "passed", round(time.time() - start, 2), flush=True)
    return True
