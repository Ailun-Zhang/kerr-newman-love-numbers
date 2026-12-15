"""Exact angular/radial transport matrices for arbitrary λa,λb,m at fixed rational u.
Find polynomial primitives in y by rational linear algebra.
"""
from pathlib import Path
import sys, json, itertools, math
BASE = Path(__file__).resolve().parent / 'data' / 'maxwell'
import flint as ft
ft.ctx.threads = 1
Q = ft.fmpq
P = ft.fmpq_poly
Y = P([0, 1])
D = 1 - Y ** 2
data = json.loads((BASE / 'density.json').read_text(encoding='utf8'))


def indexes(n):
    return list(itertools.product(range(2), repeat=n))


def pole_matrix(kind, l1, l2, m, u):
    """Store H with D^{power+1} extracted, before the change in radial basis."""
    power = 1 if kind.startswith('direct') else 2
    pole = {}
    for a, b, i, j, n, k, co in data[kind]:
        if n <= 0:
            continue
        terms = {}
        for (rr, h, yy, z1, z2, mm), val in co:
            idx = (rr, yy)
            terms[idx] = terms.get(idx, Q(0)) + Q(val) * u ** h * l1 ** z1 * l2 ** z2 * m ** mm
        bag = {(a, b, n, k, rr, cy): v for (rr, cy), v in terms.items() if v}
        for t in range(n - 1):
            out = {}

            def add(index, w):
                if w:
                    out[index] = out.get(index, 0) + w
            for (s1, s2, np, g, rr, cy), v in bag.items():
                add((s1, s2, np, g, rr, cy - 1), v * cy)
                add((s1, s2, np, g - 1, rr, cy + 1), -2 * g * v)
                add((s1, s2, np + 1, g, rr, cy), -np * u * v)
                for z, b0 in enumerate((s1, s2)):
                    key = (1 - s1, s2) if not z else (s1, 1 - s2)
                    if not b0:
                        add((*key, np, g - 1, rr, cy), v)
                    else:
                        add((*key, np, g - 1, rr, cy), m * m * v)
                        add((*key, np, g, rr, cy), -(l2 if z else l1) * v)
            bag = out
        for (s1, s2, np, g, rr, cy), v in bag.items():
            if not v:
                continue
            index = (s1, s2, i, j)
            k0 = cy + rr - np
            assert g + power + 1 >= 0, (g, power)
            fac = v * Q((-1) ** (1 - n) if n <= 1 else (-1) ** (n - 1), math.factorial(n - 1) * 2 ** np) * Q(u) ** (rr - np + 1 - n)
            # offset negative powers of y for regularity validation before reduction
            pole[index] = pole.get(index, P()) + fac * Y ** (k0 + 8) * D ** (g + power + 1)
    for key in list(pole):
        v, rem = divmod(pole[key], Y ** 8)
        assert not rem, (kind, key, rem)
        pole[key] = v
    return pole


def radial_basis(l1, l2, m, u, kind):
    dd = u * (Y ** 2 - 1) - 2 * Y
    bg = [[u * dd, 0], [0, u * dd], [l1, -2 * u * m]]
    if not kind.startswith('direct'):
        bg = [[2 * u * m - 2 * u * Y + 2, u * dd], [l1 - 2, 0], [0, l1 - 2]]
    be = [[u * dd, 0], [0, u * dd], [l2, 2 * u * m]]
    return (bg, be, u * u * dd if kind.startswith('direct') else Q(u))


def rhs(kind, la, lb, m, u):
    pole = pole_matrix(kind, la, lb, m, u)
    g, e, den = radial_basis(la, lb, m, u, kind)
    out = {}
    for a, b, i, j in indexes(4):
        val = sum((pole.get((a, b, p, q), P()) * g[p][i] * e[q][j] for p in range(3) for q in range(3)), P())
        value, rem = divmod(val, P(den))
        assert not rem, (a, b, i, j, rem)
        out[a, b, i, j] = value
    return out


def canonical(key, equal):
    if equal and key[0] > key[1]:
        return (key[1], key[0], key[2], key[3])
    return key


def setup(kind, la, lb, m, u, N=10, equal=False):
    righth = rhs(kind, la, lb, m, u)
    power = 1 if kind.startswith('direct') else 2
    dd = u * (Y ** 2 - 1) - 2 * Y
    label = [key for key in indexes(4) if key == canonical(key, equal)]
    terms = len(label) * (N + 1)
    mat = ft.fmpq_mat(len(label) * (N + 6), terms + 1)

    def write(key, v, col, nshift=0):
        start = label.index(canonical(key, equal)) * (N + 6) + nshift
        for z, p in enumerate(v):
            if p:
                mat[start + z, col] += p
    for key, p in righth.items():
        assert p.degree() <= N + 5, (p.degree(), N)
        write(key, p, terms)
    for j, key in enumerate(label):
        a, b, i, k = key
        for h in range(N + 1):
            col = j * (N + 1) + h
            if h:
                write(key, h * D * dd, col, h - 1)
            write(key, 2 * power * Y * dd - 2 * (i - k) * u * m * D, col, h)
            for z, bit in enumerate(key):
                ab = list(key)
                ab[z] = 1 - bit
                L0 = la if not z % 2 else lb
                if z < 2:
                    w = (m * m - L0 * D if bit else P([1])) * dd
                else:
                    w = (L0 if bit else u * dd) * D
                write(tuple(ab), w, col, h)
    return (mat, terms, label)


def solve(kind, la, lb, m, u, N=10, equal=False):
    mat, n, label = setup(kind, la, lb, m, u, N, equal)
    red, rnk = mat.rref()
    if rnk > n or any((red[i, n] and (not any((red[i, k] for k in range(n)))) for i in range(rnk))):
        return None
    piv = [next((z for z in range(n) if red[i, z])) for i in range(rnk)]
    vals = [Q(0)] * n
    for i, p in enumerate(piv):
        vals[p] = red[i, n]
    return {key: P(vals[k * (N + 1):(k + 1) * (N + 1)]) for k, key in enumerate(label)}
