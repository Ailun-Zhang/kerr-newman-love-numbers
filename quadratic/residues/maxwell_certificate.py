"""Exact moving-pole transfer for arbitrary λa,λb,m,ia.
Independent full multivariate polynomial identity. No interpolation in verifier.
"""
from maxwell_build import *
from collections import defaultdict
Z0 = R.constant(0)
one = R.constant(1)
d = 1 - Yy ** 2
delta = -Uu * d - 2 * Yy


def zero():
    return R.constant(0)
primitives = json.loads((BASE / 'primitive.json').read_text(encoding='utf8'))


def form(kind):
    return {key: R.from_dict({tuple(idx): Q(v) for idx, v in row}) for key, row in zip(indexes(4), primitives[kind])}


def poles(kind):
    power = 1 if kind.startswith('direct') else 2
    table = defaultdict(zero)
    for a, b, i, j, n, k, co in data[kind]:
        if n <= 0:
            continue
        # group the external r powers, angular numerators in the full polynomial ring.
        pieces = defaultdict(dict)
        for (r0, h, y0, l1, l2, m), v in co:
            assert y0 % 2 == (a + b + int('_' in kind)) % 2, ('angular reflection', a, b, i, j, r0, h, y0)
            pieces[r0][l1, l2, m, h, y0] = Q(v)
        bag = {(a, b, n, k, r0): R.from_dict(p) for r0, p in pieces.items()}
        for _ in range(n - 1):
            out = defaultdict(zero)
            for (ia, ib, np, g, r0), v in bag.items():
                out[ia, ib, np, g, r0] += v.derivative(4)
                out[ia, ib, np, g - 1, r0] -= 2 * g * Yy * v
                out[ia, ib, np + 1, g, r0] -= np * Uu * v
                for z, bit in enumerate((ia, ib)):
                    pair = (1 - ia, ib) if not z else (ia, 1 - ib)
                    out[*pair, np, g - 1, r0] += (Mm ** 2 - d * (Lb if z else La) if bit else one) * v
            bag = out
        now = defaultdict(zero)
        for (ia, ib, np, g, r0), v in bag.items():
            if not v:
                continue
            assert g + power + 1 >= 0
            now[ia, ib, i, j] += v * Q((-1) ** (n - 1), math.factorial(n - 1) * 2 ** np) * Uu ** (r0 - np + 1 - n + 8) * Yy ** (r0 - np + 8) * d ** (g + power + 1)
        for key, w in now.items():
            poly0, rem = divmod(w, Yy ** 8)
            assert not rem, ('pole fraction', key, rem)
            table[key] += poly0
    return table


def transformed(kind):
    raw = poles(kind)
    g = [[Uu * delta, 0], [0, Uu * delta], [La, -2 * Uu * Mm]]
    if not kind.startswith('direct'):
        g = [[2 * Uu * Mm - 2 * Uu * Yy + 2, Uu * delta], [La - 2, 0], [0, La - 2]]
    e = [[Uu * delta, 0], [0, Uu * delta], [Lb, 2 * Uu * Mm]]
    out = {}
    for a, b, i, j in indexes(4):
        val = sum((raw[a, b, p, q] * g[p][i] * e[q][j] for p in range(3) for q in range(3)), Z0)
        val, rem = divmod(val, Uu ** 8)
        assert not rem
        if kind.startswith('direct'):
            val, rem = divmod(val, Uu ** 2 * delta)
            assert not rem
        out[a, b, i, j] = val
    return out


def transport(kind):
    c = form(kind)
    power = 1 if kind.startswith('direct') else 2
    out = defaultdict(zero)
    for key, v in c.items():
        a, b, p, q = key
        out[key] += d * delta * v.derivative(4) + (2 * power * Yy * delta - 2 * (p - q) * Uu * Mm * d) * v
        for n, bit in enumerate(key):
            ab = list(key)
            ab[n] = 1 - bit
            L0 = Lb if n % 2 else La
            if n < 2:
                w = (Mm ** 2 - L0 * d if bit else one) * delta
            else:
                w = (L0 if bit else Uu * delta) * d
            out[tuple(ab)] += w * v
    return out


def verify():
    assert set(data) == set(primitives) == set(('direct', 'raw', 'nob', 'direct_Eb', 'raw_Eb', 'nob_Eb', 'raw_Gb', 'nob_Gb'))
    for kind in data:
        assert len(primitives[kind]) == 16
        a = transport(kind)
        b = transformed(kind)
        assert all((a[k] == b[k] for k in indexes(4))), [(k, str(a[k] - b[k])[:100]) for k in indexes(4) if a[k] != b[k]]
        print('Maxwell', kind, 'passed 16 polynomial identities.')
