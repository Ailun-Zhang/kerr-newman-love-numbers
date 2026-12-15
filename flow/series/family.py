"""Coupled three-tide response for unit physical solid electric inputs.
G labels a prescribed mass tide and V a prescribed electric field. q=Q/M,
y=(a/M)^2. The internal G mode is called E (electric parity). All induced
low-order rotations and accelerations are retained in the stationary chart.
"""

import sympy as sy
from collections import Counter
from math import factorial
from solids import (
    D,
    harmonics,
    solution,
    solid,
    logpart,
    project_all,
    co,
    test_ode,
)
import itertools
import math

cq, Y2, iu = sy.symbols("q y u")
b20 = 1 - cq**2


def polynomial(w):
    out = sy.Integer(0)
    for (j, k, i, ln), v in w.p.terms():
        assert not (j or k or ln)
        out += sy.Rational(str(v)) * iu ** int(i)
    return out


def even(expr):
    out = sy.Integer(0)
    for (j,), v in sy.Poly(expr, iu).terms():
        assert j % 2 == 0 or not v
        out += v * (-Y2 / b20) ** (j // 2)
    return sy.factor(out)


def parameter(leg):
    """Strip a common 1/sqrt(1-q^2) from each incoming boost.
    The seed Maxwell dipole cancels the induced target Maxwell dipole.
    For a prescribed Maxwell dipole itself, the target gravitational dipole
    is forced by the stationary support condition and the seed is pure Maxwell.
    """
    l, m, field = leg
    assert field in ("G", "V") and l >= max(1, abs(m))
    if l == 1:
        assert field == "V" and abs(m) == 1
        return [((1, m, "V"), b20)]
    a, c = (1, -cq) if field == "G" else (-cq, 1)
    data = [((l, m, "E"), a), ((l, m, "V"), c)]
    if abs(m) <= 1:
        north = sum(sy.Rational(str(v)) for _, v in harmonics(l, abs(m)).terms())
        residual = (l if m == 0 else 1) * north * iu ** (l - 1)
        data.append(((1, m, "W" if l % 2 == 0 else "V"), cq * a * residual))
    return data


def make(tri, daughter, verbose=False):
    """Return the physical separated applied log and the polynomial factors
    for beta and the in-phase meromorphic connection. The angle functions
    have unit leading coefficient. Divide out repeated-input factorials.
    """
    ell, az = daughter
    assert len(tri) == 3 and 2 <= abs(az) <= ell
    assert all(m != 0 or l % 2 == 0 for l, m, h in tri)
    assert all(abs(x[1] + y[1]) >= 2 for x, y in itertools.combinations(tri, 2))
    D0 = sum(a for a, _, _ in tri) - ell
    assert D >= D0 >= 0 and not D0 % 2
    assert sum(m for _, m, _ in tri) == az
    norm = math.prod(factorial(k) for k in Counter(tri).values())
    weights = [sy.Integer(0), sy.Integer(0)]
    cc = {}
    for arr in itertools.product(*(parameter(t) for t in tri)):
        legs = tuple(sorted(t for t, w in arr))
        weight = sy.prod(w for _, w in arr)
        if legs not in cc:
            key = sum(e[2] in ("V", "W") for e in legs) % 2
            typ = "V" if key else "E"
            deg = sum(l for l, _, _ in legs)
            if deg < ell + 2:
                v = sy.Integer(0)
            else:
                calc = solution(legs, incoming=solid)
                outp = logpart(calc)
                aa, bb = [project_all(outp, deg, ell, az, typ, sg) for sg in (-1, 1)]
                test_ode(aa, deg, ell, az, typ)
                test_ode(bb, deg, ell, az, typ)
                ag, ae = co(aa, deg, ell), co(bb, deg, ell)
                assert not (ag - ae)
                v = polynomial(ag)
            if verbose:
                print("seed", legs, v, flush=True)
            cc[legs] = key, v
        key, v = cc[legs]
        weights[key] += v * weight / norm
    g, e = map(even, weights)
    p = sy.Rational(ell - 1, ell + 2)
    fact = b20 ** (D0 // 2 - 2)
    growth = [sy.factor(fact * a) for a in (g + cq * e, cq * g + e)]
    potential = [sy.factor(b20 * fact * a) for a in (g - p * cq * e, cq * g - p * e)]
    if verbose:
        print("physical", tri, ell, az, "growth", growth, "potential", potential, flush=True)
    return growth, potential, cc


def amplitude(tri, ell, verbose=False):
    """Response vector without the common factors 2i*m*chi (log) and
    pi*m*chi*coth(pi*m*chi/d) (in-phase finite connection), in mass units.
    """
    m = sum(j for _, j, _ in tri)
    growth, pot, _ = make(tri, (ell, m), verbose)
    h = sy.Rational(
        4**ell * factorial(ell + 2) * factorial(ell - 2) * factorial(ell) ** 2,
        factorial(2 * ell + 1) * factorial(2 * ell),
    )
    f = h * sy.prod(1 - cq**2 + Y2 * (sy.Rational(m * m, k * k) - 1) for k in range(1, ell + 1)) / b20
    return growth, [sy.factor(f * w) for w in pot]
