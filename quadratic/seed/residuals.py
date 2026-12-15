"""Independent read-back of the serialized coefficient tables.
No use of the reconstruction solver, Teukolsky projection or linearized Ricci.
Use two-variable nilpotent metric jets and covariant Riemann with first-kind
Christoffel symbols. Check every Cartesian Laurent and angular coefficient.
"""
from fields import *
import hashlib, json, sys, time
import flint
flint.ctx.threads = 1
from itertools import product
from pathlib import Path
A0 = Path(__file__).resolve().parent
wt0 = [0, 0, 1, 1]


def hfields(record, kind):
    val = [Z] * 4 if kind == 'A' else mat(lambda i, j: Z)
    for kp, data in record.items():
        k = int(kp)
        for key, num in data['terms'].items():
            l, j, n = map(int, key.split('.'))
            fac = fmpq(num) * u ** n * r ** k
            h = harmon(l, 2)
            assert l <= 4 + n and n <= 4 - k
            if kind == 'A':
                if j < 2:
                    val[j] += fac * h
                else:
                    val[2] += fac * r * 2 * h / s
                    val[3] += fac * r * s * h.dy()
            elif j == 0:
                val[0][0] += fac * h
            elif j == 1:
                val[0][1] += fac * h
                val[1][0] += fac * h
            elif j == 2:
                val[1][1] += fac * h
            elif j == 3:
                val[2][2] += fac * r ** 2 * h / s
                val[3][3] -= fac * r ** 2 * h * s
            else:
                for coord, q in [(2, 2 * h / s), (3, s * h.dy())]:
                    val[j - 4][coord] += fac * r * q
                    val[coord][j - 4] += fac * r * q
    return [v.norm() for v in val] if kind == 'A' else compact(val)


def first_kind(G, mi):
    d = [mat(lambda i, j: deriv(G[i][j], z, mi)) for z in ix]
    return ([compact(mat(lambda i, j: (d[i][z][j] + d[j][z][i] - d[z][i][j]) / 2)) for z in ix], d)


def assert_orders(z, shift, label):
    a = z.norm()
    if not a:
        return
    for (n, j, m), p in a.p.terms():
        assert j + a.a - shift < -3, (label, n, j + a.a - shift, m, p)


def riemann(a, b, z, p, q, stress_tensor=None):
    G = [g, a, b, z]
    ms = [0, p, q, p + q]
    inv1 = neg(mul(mul(gi, a), gi))
    inv2 = neg(mul(mul(gi, b), gi))
    inv3 = neg(mul(gi, plus(mul(a, inv2), mul(b, inv1), mul(z, gi))))
    U0 = [gi, compact(inv1), compact(inv2), compact(inv3)]
    for mask in range(4):
        ident = plus(*(mul(G[v], U0[v ^ mask]) for v in range(4) if v & mask == v))
        assert not any((ident[i][j] - int(i == j and (not mask)) for i in ix for j in ix))
    parts = [first_kind(v, m) for v, m in zip(G, ms)]
    low = [p0[0] for p0 in parts]
    d = [p0[1] for p0 in parts]
    # Raise the index only on the second first-kind factor.
    con = []
    for mask in range(4):
        splits = [(v, v ^ mask) for v in range(4) if v & mask == v]
        con.append([compact(mat(lambda i, j: sum((U0[v][a][k] * low[w][k][i][j] for v, w in splits for k in ix)))) for a in ix])

    @lru_cache(None)
    def curv(mask, a, b, c, d0):
        v = deriv(d[mask][b][a][d0] - d[mask][a][b][d0], c, ms[mask])
        w = deriv(d[mask][a][b][c] - d[mask][b][a][c], d0, ms[mask])
        cross = sum((low[e][k][a][d0] * con[e ^ mask][k][b][c] - low[e][k][a][c] * con[e ^ mask][k][b][d0] for e in range(4) if e & mask == e for k in ix))
        return ((v + w) / 2 + cross).norm()

    def R4(mask, a, b, c, d0):
        if a == b or c == d0:
            return Z
        sign = 1
        if a > b:
            a, b = (b, a)
            sign *= -1
        if c > d0:
            c, d0 = (d0, c)
            sign *= -1
        if (a, b) > (c, d0):
            a, b, c, d0 = (c, d0, a, b)
        return sign * curv(mask, a, b, c, d0)
    for mask in range(4):
        for j in ix:
            for k in range(j, 4):
                rr = sum((U0[v][i][l] * R4(v ^ mask, i, j, l, k) for v in range(4) if v & mask == v for i in ix for l in ix))
                if mask == 3 and stress_tensor is not None:
                    rr -= stress_tensor[j][k]
                if mask == 3:
                    assert_orders(rr, -2 + wt0[j] + wt0[k], ('Einstein', j, k))
                else:
                    assert not rr, (mask, j, k, rr)
    curv.cache_clear()


def EMsource(f1, f2):
    # Contract F_i^a F_ja explicitly rather than using matrix sandwich.
    prod = mat(lambda i, j: sum(((f1[i][a] * f2[j][b] + f2[i][a] * f1[j][b]) * gi[a][b] for a in ix for b in ix)))
    tr = sum((prod[i][j] * gi[i][j] for i in ix for j in ix))
    return compact(mat(lambda i, j: -2 * prod[i][j] + g[i][j] * tr / 2))


def Maxwell(h, f, a, m):
    gi1 = neg(mul(mul(gi, h), gi))
    vol1 = sum((gi[i][j] * h[i][j] for i in ix for j in ix)) / 2
    curl0 = mat(lambda i, j: deriv(a[j], i, m) - deriv(a[i], j, m))
    dens = mat(lambda i, j: Sig * sum((gi[i][k] * gi[j][l] * (curl0[k][l] + vol1 * f[k][l]) + (gi1[i][k] * gi[j][l] + gi[i][k] * gi1[j][l]) * f[k][l] for k in ix for l in ix)))
    for j in ix:
        rr = sum((deriv(dens[i][j], i, m) for i in ix))
        assert_orders(rr, -wt0[j], ('Maxwell', j))


def main():
    assert N >= 7
    datafile = A0 / 'data' / 'solutions.json'
    data = json.loads(datafile.read_text(encoding='utf8'))
    null = mat(lambda i, j: Z)
    start = time.perf_counter()
    for name, record in data.items():
        which, p, q = name.split('.')
        kind = 'A' if which.startswith('ge') or p == 'A' else 'g'
        fields = hfields(record, kind)
        if which == 'hom':
            if kind == 'g':
                riemann(null, null, fields, 0, 2)
            else:
                Maxwell(null, null, fields, 2)
        else:
            p, q = (int(p), int(q))
            if which == 'gg':
                if p == q:
                    fields = plus(fields, fields)
                riemann(linear(p), linear(q), fields, p, q)
            elif which.startswith('ee'):
                flag = bool(int(which[-1]))
                if p == q:
                    fields = plus(fields, fields)
                riemann(null, null, fields, p, q, EMsource(normalized(p, flag), normalized(q, flag)))
            else:
                Maxwell(linear(p), normalized(q, bool(int(which[-1]))), fields, p + q)
    assert len(data) == 20
    print('Seed 4D checks passed for all 12 particular solutions and eight homogeneous completions.')
