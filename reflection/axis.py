"""Specialize the exact quotient identities to a regular axisymmetric input."""
from pathlib import Path
import sys
sys.dont_write_bytecode=True
from gauge import (gp, C, Fraction, r0, u0, y0, l0, t0, b0, one, u, L, T,
                   x, D, A, S, rd, rs, ru, rm, q, pull, dy, quotient)

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def axis_value(f, pole):
    # m = 0 and J = 0 at either pole for the entire regular scalar family.
    assert not any(f.e[k] for k in (4, 7, 8))
    return f.p.compose(r0, u0, pole*one, l0, 0*one, t0, 0*one)


def specialize_zero(p, flip_y=False):
    sign = -1 if flip_y else 1
    return p.compose(r0, u0, sign*y0, l0, 0*one, t0, sign*b0)


def prove(eps):
    h, v, w = quotient(eps)  # also verifies all six gradient coefficients
    gy = [A*rd, A*rs, -D*S]
    Y = [(v+w)/2, (w-v)*ru/2]
    Y.append(-(h[2][2]-Y[0]*gy[2].d(0)-Y[1]*gy[2].d(2))*rd*rs*rm/2)
    for f in (Y[0], Y[1], S*Y[2]):
        for pole in (-1, 1):
            assert not axis_value(f, pole)
    # Equatorial reflection on an axisymmetric raw ORG leg swaps the two
    # helicities after stripping (-1)^ell. Work before angular specialization.
    a, b = gp.field(eps), gp.field(-eps)
    for i in range(4):
        for j in range(i, 4):
            f, g = a[i][j], b[i][j]
            sign = (-1)**((i == 2) + (j == 2))
            a0 = specialize_zero(f.num, True)*specialize_zero(gp.prod0(g.pow))
            b1 = specialize_zero(g.num)*specialize_zero(gp.prod0(f.pow), True)
            assert not a0 - sign*b1
    print('PASS m=0 helicity', eps, 'six endpoint and ten metric parity tests')


if __name__ == '__main__':
    prove(1)
    prove(-1)

