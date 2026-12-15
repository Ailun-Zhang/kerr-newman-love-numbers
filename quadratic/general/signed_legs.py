"""Reflection and explicit regular Maxwell dipoles for the two chiralities."""
from null_frame import *
from gravity import calculate
from itertools import combinations


def reflected(v):
    symbols = list(C.gens())
    for k in (2, 11, 12, 13):
        symbols[k] = -symbols[k]
    return F(v.p.compose(*symbols), v.b, v.a, v.c)


def gravity_signs():
    plus = calculate(1)[1]
    minus = calculate(-1)[1]
    assert not minus - reflected(plus)
    assert not compute((-1, -1, -1))


def dipoles():
    # H=cos(theta) or sin(theta), leading scalar radial power r.
    for m, e in product((-1, 0, 1), (-1, 1)):
        H0 = t if m else y
        J = s * H0.dy()
        P = (r - 1) ** 2 + 2 * u * m * (r - 1) - (1 + u * u) + 2 * u * u * m * m
        assert not Dlt * P.dr().dr() + 2 * u * m * P.dr() - 2 * P
        K0 = J - e * m * H0
        Av = -(2 * H0 * P + e * u * K0 * P.dr()) / (r - e * u * y)
        Ay = -K0 * ((r + e * u * y) * P.dr() - P) / s
        Aw = (u * s * Av - e * s * Ay).norm()
        if not m:
            assert not Aw or Aw.c >= 2
        pot = [Av, Z, Ay, Aw]
        ff = compact(mat(lambda i, j: deriv(pot[j], i, m) - deriv(pot[i], j, m)))
        up0 = compact(mul(mul(gi, ff), gi))
        for i, j, k in combinations(ix, 3):
            assert not deriv(ff[i][j], k, m) + deriv(ff[j][k], i, m) + deriv(ff[k][i], j, m)
        for j in ix:
            assert not sum((deriv(Sig * up0[i][j], i, m) for i in ix))
    print('Both reflected gravity vertices and six signed Maxwell dipoles passed.')
if __name__ == '__main__':
    gravity_signs()
    dipoles()
