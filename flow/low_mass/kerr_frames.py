"""Transverse pivots of the low-degree mass pairs, and the static limit.

The two-leg frame is measured from the completed orbit metric. At zero
spin a second calculation specializes the equations before every solve.
It keeps polar force balance and the mass centre and needs no tilt.
"""

import argparse
import functools
import itertools
import json
from pathlib import Path

import kerr_scan as ks


def constant(v):
    return q.F(v.p % q.U, v.b)


def static(v):
    return (q.sym(lambda i, j: constant(v[0][i][j])),) + tuple(constant(a) for a in v[1:])


def ricci_mode(metric, n, m):
    S = q.s
    h = metric[0]
    curl = h[2].at(n).dy() - m * h[1].at(n)
    div = (S * h[1].at(n + 1)).dy() - m * h[2].at(n + 1) / S
    tr = S * metric[1][1].at(n + 1) - metric[2][2].at(n + 1) / S

    def dip(p):
        return q.decode(p, m).get(1, q.zero)

    return -dip(div) / 2 - dip(tr) / 4, -dip(curl) / 2


def static_solve(src, d, m):
    """Schwarzschild with fixed orientation, no axis or force logarithm."""
    residual, answer = static(src), q.bare()
    for n in range(q.D + 1):
        k = d - n
        if abs(m) == 1 and k in (0, -1, -2):
            # Force is fixed by the k=0 momentum row. The k=-1 curl and
            # the k=-2 tilt residual must vanish without using the spin.
            from balance import constraints

            if k == 0 or k == -1:
                rhs = q.sym(lambda j, i, residual=residual, n=n: -residual[0][j][i].at(n))
                f, curl = constraints(rhs, k, m)
                assert not curl
                assert not f.dL() and (k == 0 or not f)
                c = -q.H(1, m) * f * q.z ** (d - 1) / 12
                adjust = (q.bare()[0], c, c, q.zero, q.zero)
            else:
                g, gb = (q.decode(v.at(n), m).get(1, q.zero) for v in residual[1:3])
                assert not (g - gb or g.dL())
                h = q.H(1, m)
                vec = [h, q.s * h.dy(), -m * h / q.s]
                W = [v * constant(q.h0[i][i]) * q.z ** (d + 1) * g / 3 for i, v in enumerate(vec)]
                metric = q.sym(
                    lambda i, j, W=W: (W[j] if not i else q.zero) + (W[i] if not j else q.zero)
                )
                adjust = (metric,) + q.bare()[1:]
            answer = q.pair_add(answer, adjust)
            residual = q.pair_add(residual, static(q.field_eq(dict(q.ebg), 1, adjust, d, m)))
        metric = q.solve_metric(
            q.sym(lambda i, j, residual=residual, n=n: -residual[0][i][j].at(n)), k, m
        )
        fields = tuple(q.solve_q(-v.at(n), k, m, {})[0] for v in residual[1:])
        row = q.scale_all((metric,) + fields, q.z**n)
        answer = q.pair_add(answer, row)
        residual = q.pair_add(residual, static(q.field_eq(dict(q.ebg), 1, row, d, m)))
    q.verify(residual, ("static", d, m))
    return answer


@functools.lru_cache(None)
def pairfield(pair, spinning):
    h = dict(q.ebg)
    d = sum(l for l, a in pair)
    m = sum(a for l, a in pair)
    assert m and q.D >= d + 2
    for i, (l, a) in enumerate(pair):
        leg = q.solid(l, a, "E")
        out = q.field_eq(h, 1 << i, leg if spinning else static(leg), l, a)
        q.verify(out if spinning else static(out), ("leg", l, a))
    source = q.field_eq(h, 3, q.bare(), d, m)
    val = q.solve0(source, d, m)[0] if spinning else static_solve(source, d, m)
    residual = q.field_eq(h, 3, val, d, m)
    q.verify(residual if spinning else static(residual), ("pair", pair, spinning))
    assert not any(w.dL() for w in [*itertools.chain.from_iterable(val[0]), *val[1:]])
    return val


def pairs():
    return sorted(
        {
            pair
            for fam, label, tri, out in ks.grades()
            if label == "transverse"
            for pair in itertools.combinations(tri, 2)
            if abs(sum(m for l, m in pair)) == 1
        }
    )


def frame(pair, spinning):
    d = sum(l for l, a in pair)
    m = sum(a for l, a in pair)
    assert abs(m) == 1
    val = pairfield(pair, spinning)
    T, R = ricci_mode(val[0], d, m)
    c, cb = (q.decode(a.at(d - 1), m).get(1, q.zero) for a in val[1:3])
    assert not any(q.decode(a.at(d + 2), m).get(1, q.zero) for a in val[1:3])
    # Parity of an electric-electric product is (-1)^d. The polar
    # displacement at ell=1 is odd and the axial tilt is even.
    if d % 2:
        assert not R and not c - cb
    else:
        assert not T and not c + cb
    return T, R, c


def vec(p):
    assert not p or p.b == 0
    coeffs = ["0"]
    for (j, k, i, n), c in p.p.terms():
        assert not (j or k or n)
        i = int(i)
        coeffs.extend(["0"] * (i + 1 - len(coeffs)))
        coeffs[i] = str(c)
    return coeffs


def default(p):
    return str(ks.sy.factor(ks.integer_polynomial(p).as_expr()))


def allframes():
    table = []
    for pair in pairs():
        T, R, c = frame(pair, True)
        T0, R0, c0 = frame(pair, False)
        assert not (constant(T) - T0 or R0)
        if sum(l for l, _ in pair) % 2:
            assert not constant(c) - c0
        else:
            assert not c0
        # c is a coefficient of the metric potential, not the force or
        # the precession in a real Cartesian basis.
        row = {
            "pair": pair,
            "T": vec(T),
            "R": vec(R),
            "c": vec(c),
            "T0": default(T0),
            "Rlimit": default(constant(R)),
            "c0": str(c0),
        }
        print(pair, row["Rlimit"], flush=True)
        table.append(row)
    return table


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--series")
    ap.add_argument("--output", type=Path)
    ns = ap.parse_args()
    ks.initialize(ns.series, 8)
    global q
    q = ks.s
    table = allframes()
    if ns.output:
        ns.output.write_text(json.dumps(table, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
