"""Direct 4-D proof for the m=2 electric quadratic sector through physical r^-3.
Reconstruct all ten metric and four potential components in Regge–Wheeler gauge
from the Einstein and Maxwell equations directly, without a curvature inversion.
Every Cartesian order k=4,...,-3 is solved as an overdetermined rational system.
No logarithm, inverse mass or inverse spin is allowed in the ansatz.
"""
from fields import *
import flint
flint.ctx.threads = 1
import time
mout = 2
wt = (0, 0, 1, 1)
Mslots = [(i, j) for i in ix for j in ix if i <= j]


def shape(kind, l, j, k):
    h = harmon(l, mout)
    xy = (mout * h / s, s * h.dy())
    a = h * r ** k
    if kind == 'A':
        if j == 2:
            return [Z, Z, xy[0] * r ** (k + 1), xy[1] * r ** (k + 1)]
        return [a if j == i else Z for i in ix]
    v = mat(lambda i0, j0: Z)
    if j <= 2:
        i1, j1 = Mslots[0] if j == 0 else (0, 1) if j == 1 else (1, 1)
        v[i1][j1] = v[j1][i1] = a
    elif j == 3:
        v[2][2] = a * r * r / s
        v[3][3] = -a * r * r * s
    elif j in (4, 5):
        for z in (0, 1):
            v[j - 4][2 + z] = v[2 + z][j - 4] = xy[z] * r ** (k + 1)
    return v


def vacuum(h):
    return lin_ric(Christoffel1(h, mout), mout)


def curl(a):
    return compact(mat(lambda i, j: deriv(a[j], i, mout) - deriv(a[i], j, mout)))


def equations(kind, h):
    if kind == 'A':
        return current(curl(h), mout)
    return vacuum(h)


def entries(kind, h):
    if kind == 'A':
        return [(i, -wt[i], h[i]) for i in ix]
    return [(4 * i + j, -2 + wt[i] + wt[j], h[i][j]) for i, j in Mslots]


def combine(kind, h, k, sign=1):
    if kind == 'A':
        return [(a + sign * b).norm() for a, b in zip(h, k)]
    return compact(mat(lambda i, j: h[i][j] + sign * k[i][j]))


def zero(kind):
    return [Z] * 4 if kind == 'A' else mat(lambda i, j: Z)


def scale(kind, h, fac):
    if kind == 'A':
        return [a * fac for a in h]
    return mat(lambda i, j: h[i][j] * fac)


def level(kind, rec, k, base=False, assert_high=True):
    out = {}
    for slot, shift_n, z in entries(kind, rec):
        if not z:
            continue
        q = z.norm()
        assert q.b % 2 == 0, (slot, q)
        sh = q.b // 2 + 3
        if sh < 0:
            raise ArithmeticError((slot, q))
        p = q.p * S ** sh
        for (n, j, exp), val in p.terms():
            order = j + q.a - shift_n
            if order > k and assert_high:
                raise ValueError(('prior residual', k, slot, n, order, exp, val))
            if order != k:
                continue
            if base:
                assert n == 0, (k, slot, n, exp, val)
            assert n <= 4 - k, ('inhomogeneous source bound', k, n, slot, exp)
            out[slot, exp, n] = val
    return out

@lru_cache(None)
def operator(kind, k):
    cols = []
    for l in range(2, 9 - k):
        js = ([2] if l % 2 else [0, 1]) if kind == 'A' else [4, 5] if l % 2 else [0, 1, 2, 3]
        for j in js:
            unit = shape(kind, l, j, k)
            eq = equations(kind, unit)
            col = {(i, y): v for (i, y, _), v in level(kind, eq, k, True).items()}
            cols.append((l, j, unit, col))
    return cols


def solve_level(kind, k, src, inject=False):
    cols = operator(kind, k)
    rows = sorted({i for _, _, _, d in cols for i in d} | {(i, j) for i, j, _ in src})
    shift = {v: j for j, v in enumerate(rows)}
    nspin = 5 - k
    nc = len(cols)
    aug = flint.fmpq_mat(len(rows), nc + nspin)
    for j, (_, _, _, d) in enumerate(cols):
        for key, v in d.items():
            aug[shift[key], j] = v
    for (i, j, n), v in src.items():
        aug[shift[i, j], nc + n] = v
    rr, rank = aug.rref()
    out = zero(kind)
    d = {}
    piv = []
    firstpass = [next((j for j in range(nc + nspin) if rr[i, j])) for i in range(rank)]
    freecol = [j for j in range(nc) if j not in firstpass]
    if inject:
        assert len(freecol) == 1
        lf, jf, uf, _ = cols[freecol[0]]
        out = combine(kind, out, uf)
        d[f'{lf}.{jf}.0'] = '1'
    for i in range(rank):
        p = next((ix0 for ix0 in range(nc + nspin) if rr[i, ix0]))
        if p >= nc:
            raise ValueError(('log obstruction or inconsistent basis', kind, k, p - nc))
        piv.append(p)
        l, j, unit, col = cols[p]
        fac = Z
        for n in range(nspin):
            coef = rr[i, nc + n] - (rr[i, freecol[0]] if inject and (not n) else 0)
            if coef:
                assert l <= 4 + n, (l, n)
                d[f'{l}.{j}.{n}'] = str(coef)
                fac += u ** n * coef
        if fac:
            out = combine(kind, out, scale(kind, unit, fac))
    free = [(l, j) for p, (l, j, _, _) in enumerate(cols) if p not in piv]
    return (out, dict(shape=[len(rows), nc, nspin], rank=rank, free=free, terms=d))


def solve_fields(kind, source0, inject=None):
    res = source0
    field = zero(kind)
    record = {}
    for k in range(4, -4, -1):
        rhs = level(kind, res, k)
        sol, data = solve_level(kind, k, rhs, k == inject)
        res = combine(kind, res, equations(kind, sol), -1)
        field = combine(kind, field, sol)
        assert not level(kind, res, k)
        record[k] = data
    final = combine(kind, source0, equations(kind, field), -1)
    assert not level(kind, final, -3)
    return (field, record)


def cases(p, q):
    R = second(p, q)
    yield (f'gg.{p}.{q}', 'g', neg(R))
    for rem in (False, True):
        yield (f'ee{int(rem)}.{p}.{q}', 'g', matter_full(p, q, rem))
        yield (f'ge{int(rem)}.{p}.{q}', 'A', mixed_current(p, q, rem))
        if p != q:
            yield (f'ge{int(rem)}.{q}.{p}', 'A', mixed_current(q, p, rem))


def main():
    assert N >= 7
    time0 = time.perf_counter()
    out = {}
    for p, q in [(0, 2), (1, 1)]:
        for name, kind, src0 in cases(p, q):
            z, record = solve_fields(kind, src0)
            out[name] = record
            print('Solved', name, flush=True)
    for kind in ('g', 'A'):
        for kin in (4, 3, 2, -3):
            z, record = solve_fields(kind, zero(kind), kin)
            assert any((rec['terms'] for rec in record.values()))
            out[f'hom.{kind}.{kin}'] = record
            print('homogeneous', kind, kin, 'PASS', sum((len(r['terms']) for r in record.values())), flush=True)
    (Path(__file__).resolve().parent / 'data' / 'solutions.json').write_text(json.dumps(out, separators=(',', ':')), encoding='utf8')
