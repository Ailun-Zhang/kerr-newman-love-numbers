"""Physical 31 crossings, with a supported gravity dipole at order three.

Compare 12 fresh crossed solutions to the ten direct reference waves. Units
b=1, u=i a/b. A,B,D are independent applied gravity 31, electric 31 and
electric 11 coefficients. H,K are gravity and electric 3,-3 tests.
"""
from functools import lru_cache
from itertools import combinations_with_replacement
from pathlib import Path
import argparse
import json
import math
import os
import sys

if not __debug__:
    raise RuntimeError("Enable Python assertions")
sys.dont_write_bytecode = True
os.environ["DEPTH"] = "13"
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'flow' / 'series'))
import sympy as sp
import solids as f

z, u, s, Q, zero = f.z, f.u, f.s, f.Q, f.zero
assert f.D == 13
legs = {'A': (3, 1, 'E'), 'B': (3, 1, 'V'), 'D': (1, 1, 'V'),
        'H': (3, -3, 'E'), 'K': (3, -3, 'V')}
A, B, D, H, K, U = sp.symbols('A B D H K u')
amplitude = dict(zip('ABDHK', (A, B, D, H, K)))
R = sp.Rational


def metric_inverse(r, k):
    """Flat orbit Ricci solve at m=-1 in the round angular gauge."""
    rr = f.decode(r[0][0], -1)
    div = f.decode((s*r[0][1]).dy()+r[0][2]/s, -1)
    curl = f.decode(r[0][2].dy()+r[0][1], -1)
    trace = f.decode(s*r[1][1]-r[2][2]/s, -1)
    rad = sphere = axial = zero
    for ell in set(rr) | set(div) | set(curl) | set(trace):
        lam = ell*(ell+1)
        v = -2*div.get(ell, zero)/lam
        if ell == 1:
            a, b, c = v, zero, zero
        else:
            # Same high-degree round gauge as flow/series/recur.py.
            a = 2*(rr.get(ell, zero)-(k+1)*v-v.dL())/(lam-2)
            c = -2*curl.get(ell, zero)/(lam*(lam-2))
            if k:
                b = (a-v)/k
                b -= b.dL()/k
            else:
                b = (trace.get(ell, zero)-Q(4+lam, 2)*a-a.dL())/(lam-2)
                b += 3*b.dL()/(lam-2)
        harmonic = f.H(ell, -1)
        rad += harmonic*a
        sphere += harmonic*b
        axial += harmonic*c
    polar = -axial/s
    tangent = axial.dy()*s
    return f.mat(lambda i, j: ((rad, polar, tangent),
                               (polar, sphere/s, zero),
                               (tangent, zero, -sphere*s))[i][j])


def low_field(source, d, gravity):
    """Solve the forced m=-1 system. Every grade is checked on all rows."""
    answer, res, support = f.bare(), source, zero

    def add_row(row):
        return f.pair_add(res, f.field_eq(dict(f.ebg), 1, row, d, -1))

    for n in range(f.D+1):
        k = d-n
        if gravity:
            assert not any(res[3:])
        else:
            f.check(res[:3], ('pure Maxwell', k))
        for attempt in range(2):
            metric = f.bare()[0]
            if gravity:
                rhs = f.sym(lambda i, j: -res[0][i][j].at(n))
                metric = metric_inverse(rhs, k)
            scalars = tuple(f.solve_q(-v.at(n), k, -1, {})[0] for v in res[1:])
            row = f.scale_all((metric,) + scalars, z**n)
            nxt = add_row(row)
            check = (f.sym(lambda i, j: nxt[0][i][j].at(n)),) + tuple(v.at(n) for v in nxt[1:])
            if gravity and k == 0 and not attempt:
                defect = s*check[0][1][1]-check[0][2][2]/s
                support = f.decode(defect, -1).get(1, zero)/12
                assert not support.dL()
                if support:
                    # A unit real growing dipole changes this trace by -12.
                    dip = support*f.H(1, -1)*z**(n-1)
                    aux = (f.bare()[0], dip, dip, zero, zero)
                    res = add_row(aux)
                    answer = f.pair_add(answer, aux)
                    continue
            # This includes the possible axial obstruction at k=-1.
            f.verify(check, ('low weight', k))
            res = nxt
            answer = f.pair_add(answer, row)
            break
    f.verify(res, 'complete low field')
    return answer, support


@lru_cache(None)
def pair_input(key):
    """Solve the labeled pair once. It is independent of the third label."""
    triple = tuple(legs[a] for a in key)
    h = f.Orbit(triple)
    history = dict(f.ebg)
    for i in (1, 2):
        val = f.solid(*triple[i-1])
        f.verify(f.field_eq(history, i, val, h.powers[i], h.ms[i]), ('linear', i))
    d, m = h.powers[3], h.ms[3]
    assert abs(m) == 2
    rhs = f.field_eq(history, 3, f.bare(), d, m)
    field, info = f.solve0(rhs, d, m)
    assert not any(g.dL() for cols in info.values() for v in cols for g in v.values())
    return field


def solve(key, extra=None, alternate=False):
    """All unknowns on proper subsets and the forced triple are verified."""
    triple = tuple(legs[c] for c in key)
    h = f.Orbit(triple)
    h.hist = dict(f.ebg)
    grav = sum(a in 'BDK' for a in key) % 2 == 0
    support = zero
    for i in (1, 2, 4, 3, 5, 6, 7):
        m, d = h.ms[i], h.powers[i]
        if i.bit_count() == 1:
            val = f.solid(*triple[i.bit_length()-1])
        elif i != 7:
            subset = ''.join(c for j, c in enumerate(key) if i & (1 << j))
            val = pair_input(subset)
            if extra is not None and i == extra[0]:
                _, ell, kind = extra
                assert ell <= d and ell >= abs(m)
                val = f.pair_add(val, f.scale_all(f.org(ell, m, kind), z**(d-ell)))
        else:
            rhs = f.field_eq(h.hist, i, f.bare(), d, m)
            assert m == -1
            if alternate:
                val, _ = f.solve0(rhs, d, m)
            else:
                val, support = low_field(rhs, d, grav)
        f.verify(f.field_eq(h.hist, i, val, d, m), ('order', i, key))
        h.fields[i] = val
    field = f.logpart(h)
    assert not any(v.dL() for v in list(field[1:])+[a for row in field[0] for a in row])
    f.verify(f.field_eq(dict(f.ebg), 1, field, d, m), ('homogeneous log', key))
    return field, d, m, grav, support


def polynomial(v):
    assert not v.b
    out = sp.Integer(0)
    for (i, j, n, k), x in v.p.terms():
        assert i == j == k == 0
        out += R(str(x))*U**int(n)
    return out


def projected(key, extra=None, alternate=False):
    """Read the decay after full future subtraction, before using K."""
    field, d, m, grav, support = solve(key, extra, alternate)
    species = 'E' if grav else 'V'
    rows = {}
    for ell in range(max(abs(m), 2 if grav else 1), 4):
        ref = f.org(ell, m, species)
        vals = []
        for eta in (-1, 1):
            pair = []
            for sig in (-1, 1):
                proj = f.project_all(field, d, ell, m, species, sig, eta)
                f.test_ode(proj, d, ell, m, species, eta)
                a = f.co(proj, d, ell)
                wave = f.project_all(ref, ell, ell, m, species, sig, eta)
                assert not wave.at(0)-f.one
                rest = proj-a*z**(d-ell)*wave
                assert not any(rest.at(n) for n in range(d+ell+1))
                beta = rest.at(d+ell+1)
                assert not beta+2*f.K(ell, m, 2 if grav else 1)*a
                pair.append((a, beta))
            (a1, b1), (a2, b2) = pair
            sign = -1 if ell == 2 else 1
            assert not a1-sign*a2 and not b1-sign*b2
            vals.append((a1, b1))
        assert not any(l-r for l, r in zip(*vals))
        rows[ell] = tuple(polynomial(v) for v in vals[0])
    return rows, polynomial(support)


def direct_decay():
    """Read monomials, without extra factorials, in the signed seed basis."""
    path = Path(__file__).resolve().parents[2] / 'flow' / 'octupole' / 'ten.json'
    data = json.loads(path.read_text(encoding="utf-8-sig"))
    source = {"E": A, "V": B, "D": D}
    assert set(data) == {"".join(k) for k in combinations_with_replacement("EVD", 3)}
    result = [0, 0]
    for key, (growing, decay) in data.items():
        i = sum(k in 'VD' for k in key) % 2
        alpha = sum((R(c)*U**int(n) for n, c in growing.items()), sp.Integer(0))
        beta = sum((R(c)*U**int(n) for n, c in decay.items()), sp.Integer(0))
        k = polynomial(f.K(3, 3, 1 if i else 2))
        assert not sp.expand(beta + 2*k*alpha)
        result[i] += math.prod(source[k] for k in key)*beta
    return result


def charged_check(g3, e3, e1, direct):
    """Boost to physical columns, remove the mass dipole, and check both tests.

    Before division by the common (M/b)^4, each input carries one
    additional (M/b). Both the actual and comparison vectors below omit
    this universal scale. g and v are the arbitrary physical 31 inputs,
    h and k the two sectoral test weights.
    """
    q, g, v, h, k = sp.symbols('q g v h k')
    subs = {A: g-q*v, B: v-q*g, D: R(4,5)*q*U**2*(g-q*v),
            H: h-q*k, K: k-q*h}
    shift = -R(15, 2)*U**2*q*e1
    centered = (g3 + q*e3 + shift, q*g3 + e3 + q*shift)
    target = (direct[0] + q*direct[1], q*direct[0] + direct[1])
    residual = (g*centered[0]-v*centered[1]+15*(h*target[0]-k*target[1])).subs(subs)
    assert not sp.expand(residual)
    assert sp.expand((g-q*v)*shift.subs(subs)) != 0
    print('PASS physical mass center, independent charged columns and spin')


def main(controls=False):
    rows = {}
    nonzero_support = 0
    for a, b in combinations_with_replacement('ABD', 2):
        for test in 'HK':
            key = a+b+test
            rows[key], support = projected(key)
            nonzero_support += int(bool(support))
            print('PASS crossed field', key, flush=True)
    direct = direct_decay()
    # beta in the code difference basis carries i on a magnetic channel.
    # The two identical 31 amplitudes require 1/2 of the labeled derivative.
    g3 = e3 = e1 = 0
    for (a, b, test), modes in rows.items():
        factor = amplitude[a]*amplitude[b]*amplitude[test]/(2 if a == b else 1)
        grav = sum(k in 'BDK' for k in (a, b, test)) % 2 == 0
        if grav:
            g3 += factor*(modes[3][1]-R(10, 3)*U*modes[2][1])
        else:
            e3 += factor*(modes[3][1]-R(5, 3)*U*modes[2][1]+3*U**2*modes[1][1])
            e1 += factor*modes[1][1]
    crossed = A*g3 - B*e3 - R(75, 8)*D*e1
    residual = sp.expand(crossed+15*(H*direct[0]-K*direct[1]))
    assert residual == 0, residual
    assert nonzero_support
    print('PASS mixed seed identity for independent A,B,D,H,K and spin')
    charged_check(g3, e3, e1, direct)
    if controls:
        alt, _ = projected('AAH', alternate=True)
        assert alt == rows['AAH']
        print('PASS alternative low-dipole gauge AAH', flush=True)
        for key, extra in (('AAH', (3, 2, 'E')), ('ABK', (3, 4, 'V')),
                           ('BBH', (5, 2, 'V')), ('AAK', (3, 4, 'E'))):
            revised, _ = projected(key, extra)
            assert revised == rows[key], key
            print('PASS additional regular pair', key, extra, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--controls', action='store_true', help='also change four pair fields')
    main(parser.parse_args().controls)
