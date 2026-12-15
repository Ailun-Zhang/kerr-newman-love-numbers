"""Two-channel stationary Einstein-Maxwell in the Ernst target.
The background is neutral Kerr. The two independent complex potentials
and their formal conjugates carry indices X,Xbar,Z,Zbar in this order.
Arbitrary subextremal charge is restored by a constant Lorentz boost.
"""

from cross import *
from balance import low_grade


def vec0():
    return [zero, zero, zero]


def addv(*vs):
    return [add(*(v[j] for v in vs)) for j in I]


def mulv(p, x):
    return [(v * x).norm() for v in p]


def pt(h, k):
    return trc(h, k)


def bare():
    return mat(lambda i, j: zero), zero, zero, zero, zero


def pair_add(a, b):
    return (addm(a[0], b[0]),) + tuple((x + y).norm() for x, y in zip(a[1:], b[1:]))


def scale_all(a, x):
    return (scale(a[0], x),) + tuple((v * x).norm() for v in a[1:])


def verify(r, m=""):
    check(r[:3], m)
    assert not (r[3] or r[4]), (m, str(r[3])[:140], str(r[4])[:140])


eta = (1, -1)


def field_eq(history, i, field, d, m):
    a = Elem()
    a.h = field[0]
    a.flds = field[1:]
    a.m = m
    a.d = d
    history[i] = a
    pairs = [(history[b], history[c]) for b, c in part(i)]

    def conv(f):
        return [f(v, w) for v, w in pairs]

    a.f = (1 if not i else zero) - add(
        *[(b.flds[0] * c.flds[1] - b.flds[2] * c.flds[3]) for b, c in pairs]
    )
    if not i:
        a.inv = inv0
        a.ix = ff0
    else:
        a.inv = scale(mm(inv0, addm(*(mm(b.h, c.inv) for b, c in pairs[:-1]))), -1)
        a.ix = -ff0 * add(*(b.f * c.ix for b, c in pairs[:-1]))
    a.ga = ga(a.h, d, m)
    a.ch = sumg(*(cg(b.inv, c.ga) for b, c in pairs))
    a.g = [grad(x, d, m) for x in a.flds]
    a.comp = [
        addv(*(mulv(b.g[j + q], eta[j // 2] * c.flds[j + 1 - q]) for b, c in pairs for j in (0, 2)))
        for q in (0, 1)
    ]
    a.J = [addv(*(mulv(b.comp[j], c.ix) for b, c in pairs)) for j in (0, 1)]
    a.xy = addm(*(scale(pv(b.g[j], c.g[j + 1]), eta[j // 2]) for b, c in pairs for j in (0, 2)))
    a.P = addm(*(scale(b.xy, c.ix) for b, c in pairs), *(pv(b.J[0], c.J[1]) for b, c in pairs))
    rc = addm(
        rd(a.ch, d, m), *(rp(b.ch, c.ch) for b, c in pairs), sym(lambda j, k: -a.P[j][k] - a.P[k][j])
    )
    a.hess = [
        addm(
            hess(a.g[j], d, m),
            *(scale(cder(b.ch, c.g[j]), -1) for b, c in pairs),
            *(scale(pv(b.g[j], c.J[j % 2]), 2) for b, c in pairs),
        )
        for j in range(4)
    ]
    return (rc,) + tuple(add(*(trc(b.inv, c.hess[j]) for b, c in pairs)) for j in range(4))


ebg = {}
verify(field_eq(ebg, 0, (h0, q0, qb0, zero, zero), 0, 0))


def solve0(src, d, m, spec=None, extra=True):
    res = src
    out = bare()
    data = {}
    for n in range(D + 1):
        k = d - n
        if abs(m) == 1 and k in (0, -1, -2):
            adjust = low_grade(res, n, d, m, k)
            out = pair_add(out, adjust)
            res = pair_add(res, field_eq(dict(ebg), 1, adjust, d, m))
        h = (
            solve_metric(sym(lambda i, j: -res[0][i][j].at(n)), k, m)
            if any(any(row) for row in res[0])
            else bare()[0]
        )
        free = (spec or {}).get(n, ({}, {}, {}, {}))
        vv, ii = zip(*(solve_q(-value.at(n), k, m, col) for value, col in zip(res[1:], free)))
        if any(ii):
            data[k] = ii
        if not (any(vv) or any(any(row) for row in h)):
            continue
        row = scale_all((h,) + vv, z**n)
        out = pair_add(out, row)
        res = pair_add(res, field_eq(dict(ebg), 1, row, d, m))
    verify(res, (d, m, "verify"))
    return out, data


def maxproj(field, d, m, chir=1, adv=1):
    spin = chir * u
    q = field[4 if chir == 1 else 3]
    N = [spin * z, one, adv * chir * erg / delta / s]
    return (t * (1 - z * spin * y) * add(*(a * b for a, b in zip(N, grad(q, d, m)))) / erg).norm()


def polar1(v, l, m, sg=1):
    k = H(l, m)
    p = (t * k.dy() + sg * m * k / t).norm()
    return integral(v * p) / integral(p * p)


def ode1(v, d, l, m, adv=1):
    k = d - 1
    pr = adv * u * m
    return (
        delta * v.dx(k).dx(k - 1)
        + 4 * v.dx(k)
        + ((2 * pr * z - pr * pr * z * z) / delta - (l - 1) * (l + 2)) * v
    ).norm()


def project_all(out, d, l, m, b, chir, adv=1):
    if b in ("E", "B", "G"):
        return polar(curv(out[:3], d, m, chir, adv), l, m, chir * adv)
    return polar1(maxproj(out, d, m, chir, adv), l, m, chir * adv)


def test_ode(p, d, l, m, b, adv=1):
    g = ode if b in ("E", "B", "G") else ode1
    assert not g(p, d, l, m, adv), (d, l, m, b, adv, str(g(p, d, l, m, adv))[:130])


@lru_cache(None)
def wave(l, m, b):
    if b in ("E", "B"):
        return incoming(l, m, b) + (zero, zero)
    spec = {}
    val = bare()
    for k in range(l, max(abs(m), l - D) - 1, -1):
        if k == l:
            pair = (one, (one if b == "V" else -one))
        else:
            pair = tuple(-co(project_all(val, l, k, m, b, h), l, k) for h in (-1, 1))
        if not any(pair):
            continue
        spec[l - k] = ({}, {}, {k: pair[0]}, {k: pair[1]})
        val, _ = solve0(bare(), l, m, spec)
    return val


def solution(triple, verify_full=True, incoming=wave):
    h = Orbit(triple)
    h.hist = dict(ebg)
    for i in sorted(range(1, 8), key=lambda i: i.bit_count()):
        m = h.ms[i]
        d = h.powers[i]
        if i.bit_count() == 1:
            l, _, b = triple[i.bit_length() - 1]
            val = incoming(l, m, b)
        else:
            source = field_eq(h.hist, i, bare(), d, m)
            val, data = solve0(source, d, m)
            h.data[i] = data
            if i != 7:
                assert not any(q.dL() for ij in data.values() for a in ij for q in a.values())
        h.fields[i] = val
        if i != 7 or verify_full:
            verify(field_eq(h.hist, i, val, d, m), ("check", i, d, m))
    return h


def logpart(h):
    val = h.fields[7]
    return (sym(lambda j, k: val[0][j][k].dL()),) + tuple(v.dL() for v in val[1:])


def alphas(triple, l, b, verbose=False):
    h = solution(triple)
    m = h.ms[7]
    d = h.powers[7]
    out = logpart(h)
    ps = [project_all(out, d, l, m, b, s0) for s0 in (-1, 1)]
    for p in ps:
        test_ode(p, d, l, m, b)
    e, g = [co(p, d, l) for p in ps]
    if verbose:
        print("raw", e, g, flush=True)
    return (e + g) / 2, (e - g) / 2
