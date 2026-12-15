"""Exact neutral Maxwell solid octupoles, including the crossed |m|=1 output.

Uses the adjacent flow/series Einstein-Maxwell equations with one FLINT
thread. The radial depth 13 reaches the 33 response after a degree-9
input. All quantities are formal polynomials at M=1 and u=i a.
"""
from functools import lru_cache
from pathlib import Path
import os
import sys

if not __debug__:
    raise RuntimeError("Enable Python assertions")
os.environ["DEPTH"] = "13"
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'flow' / 'series'))
import electro as e

u, z, zero, one, Q = e.u, e.z, e.zero, e.one, e.Q
assert e.D == 13
TOP = 9


@lru_cache(None)
def radial(ell, m):
    """Monic ingoing Maxwell polynomial P with x^(ell+1) factored out."""
    n = ell + 1
    coeff = [one]
    for i in range(1, n+1):
        k = n-i
        prev2 = coeff[i-2] if i >= 2 else zero
        row = (k+1)*(2*m*u*coeff[i-1] - (1+u*u)*(k+2)*prev2)
        coeff.append(row/(i*(2*ell+1-i)))
    p = sum((c*z**i for i, c in enumerate(coeff)), zero)
    assert not e.delta*p.dx(n).dx(n-1) + 2*m*u*z*p.dx(n) - ell*n*p
    return p


@lru_cache(None)
def phase(m):
    """Shift from the ingoing azimuth to BL, normalized at infinity."""
    a, b, out = zero, one, one
    for i in range(1, e.D+1):
        a, b = b, ((1+u*u)*(i-2)*a - m*u*b)/i
        out += b*z**i
    assert not e.delta*out.dx(0) - m*u*z*out
    return out


def projected_future(ell, m, sign):
    p = radial(ell, m)
    if sign == 1:
        return phase(m)*p/e.delta
    return phase(m)*p.dx(ell+1).dx(ell)/(ell*(ell+1))


def leg(ell, m, sigma):
    """Chiral scalar with leading H_{ell m}, sigma=+1 for zeta."""
    p = radial(ell, m)
    h = e.H(ell, m)
    k = e.s*h.dy() + sigma*m*h
    num = h*p - sigma*u*z*k*p.dx(ell+1)/(ell*(ell+1))
    return (phase(m)*num/(1+sigma*u*z*e.y)).norm()


@lru_cache(None)
def solid(m):
    """Cartesian electric 31 or 33. W in the code is i times physical W."""
    def chiral(sig):
        f = leg(3, m, sig)
        if abs(m) == 1:
            f += Q(8, 15)*sig*u*z*leg(2, m, sig) + Q(8, 25)*u*u*z*z*leg(1, m, sig)
        return f.norm()
    field = e.bare()[:3] + (chiral(1), chiral(-1))
    e.verify(e.field_eq(dict(e.ebg), 1, field, 3, m), ('linear', m))
    return field


def solve_maxwell(source, m):
    """At odd order g=0 exactly by charge parity, including the low test."""
    ans = e.bare()
    res = source
    for n in range(e.D+1):
        e.check(res[:3], ('no gravity', m, n))
        pair = tuple(e.solve_q(-f.at(n), TOP-n, m, {})[0] for f in res[3:])
        if not any(pair):
            continue
        row = e.scale_all(e.bare()[:3] + pair, z**n)
        ans = e.pair_add(ans, row)
        res = e.pair_add(res, e.field_eq(dict(e.ebg), 1, row, TOP, m))
    e.verify(res, ('Maxwell only', m))
    return ans


def growth_log(weights):
    """Three distinct labels give the full third derivative, even at repeats."""
    history = dict(e.ebg)
    for mask in (1, 2, 4, 3, 5, 6, 7):
        order = mask.bit_count()
        power = 3*order
        m = sum(a for j, a in enumerate(weights) if mask & (1 << j))
        if order == 1:
            field = solid(m)
        else:
            source = e.field_eq(history, mask, e.bare(), power, m)
            if order == 2:
                assert abs(m) == 2 and not any(source[3:])
                field, info = e.solve0(source, power, m)
                assert not any(field[3:])
                assert not any(f.dL() for data in info.values() for row in data
                               for f in row.values())
            else:
                field = solve_maxwell(source, m)
        e.verify(e.field_eq(history, mask, field, power, m), (mask, m))
    answer = tuple(f.dL() for f in field[3:])
    assert not any(f.dL() for f in answer)
    return e.bare()[:3] + answer


def project(field, m, ell):
    """Subtract the entire future wave. Read the first independent decay."""
    results = []
    for sign in (-1, 1):
        chiral = []
        for sig in (-1, 1):
            v = e.project_all(field, TOP, ell, m, 'V', sig, sign)
            e.test_ode(v, TOP, ell, m, 'V', sign)
            alpha = v.at(TOP-ell)
            rest = v - alpha*z**(TOP-ell)*projected_future(ell, m, sign)
            n = TOP+ell+1
            assert n <= e.D
            assert not any(rest.at(i) for i in range(n))
            beta = rest.at(n)
            assert not beta + 2*e.K(ell, m, 1)*alpha
            chiral.append((alpha, beta))
        v, w = zip(*chiral)
        results.append(tuple((f[0]+f[1])/2 for f in (v, w)) +
                       tuple((f[0]-f[1])/2 for f in (v, w)))
    assert not any(a-b for a, b in zip(*results))
    return results[0]


def calculate(weights, target):
    field = growth_log(weights)
    m = sum(weights)
    paired = zero
    for ell in range(abs(m), 4):
        av, bv, aw, bw = project(field, m, ell)
        electric = ell != 2
        if electric:
            assert not aw and not bw
            alpha, beta = av, bv
        else:
            assert not av and not bv
            alpha, beta = aw, bw
        assert not alpha - target[ell]
        # The signed physical Maxwell pairing has a minus on V. For a
        # product of the two formal W amplitudes converting by i adds -1.
        incidence = {1: Q(8, 25)*u*u, 2: Q(8, 15)*u, 3: one}[ell]
        paired += (-1 if electric else 1)*e.ml(ell, m)*incidence*beta
        print('m, ell, alpha:', m, ell, alpha)
    return paired


def main():
    direct = calculate((1, 1, 1), {
        3: 6*Q(1024, 375375)*(1-(100*u**2+4553*u**4)/288)})
    crossed = calculate((1, 1, -3), {
        1: -Q(1673216, 3031875)*u**6 + Q(524032, 1010625)*u**4 - Q(1958912, 27286875)*u**2,
        2: Q(139264, 165375)*u**5 - Q(155648, 218295)*u**3 + Q(4096, 121275)*u,
        3: Q(678592, 225225)*u**4 - Q(1697536, 675675)*u**2 + Q(6144, 25025)})
    assert direct and crossed and not direct+3*crossed
    print('PASS Maxwell 31 and 33 growth, complete future subtraction and crossed sum')


if __name__ == '__main__':
    main()
