"""Cleared 16-component differential operator and exact rational collocation."""
from gravity_poles import *
import flint
from functools import lru_cache


def differential(F, h=1, den=0):

    def mat(sig, ell):
        lam = ell + h - h * h
        return [C.constant(0), U * delta, lam, -2 * ((1 - h) * (U * Y - 1) + sig * U * MW)]
    a, b = (mat(1, LA), mat(-1, LB))
    G = []
    ag = [da(F[j::4]) for j in range(4)]
    for d in range(4):
        f = F[4 * d:4 * d + 4]
        for i in range(2):
            for j in range(2):
                w = f[2 * i + j]
                G.append(S * Y * delta * w.derivative(2) - (3 * S * delta - 8 * Y ** 2 * delta + den * S * Y * delta.derivative(2)) * w + S * Y * sum((a[2 * k + i] * f[2 * k + j] + f[2 * i + k] * b[2 * k + j] for k in range(2))) + Y * delta * ag[2 * i + j][d])
    return G


def generate(path, parity, nmax):
    h = 1
    den = 0
    data, (e, a, b, gl, g) = angular_matrix(path, parity)
    assert e == -5 and b == -4
    d = gl - 2 * h
    assert d + 1 + den >= 0
    terms = []
    for j in range(16):
        for k in range(nmax + 1):
            V = [C.constant(0) for i in range(16)]
            V[j] = Y ** k
            terms.append(differential(V, h, den))
    tar = [v * delta ** (d + 1 + den) for v in data]
    size = 16 * (nmax + 1)
    nrow = max(5 + nmax, max((f.degrees()[2] for f in tar))) + 1
    cols = []
    for i, row in enumerate(terms + [tar]):
        col = []
        for ii, p0 in enumerate(row):
            for (_, k, j, l, r, m), v in p0.terms():
                col.append((int(ii * nrow + j), int(k), int(l), int(r), int(m), v))
        cols.append(col)
    return (size, int(16 * nrow), cols)


def solve(arr, l, lp, m, u, details=False):
    size, nrows, cols = arr
    mp = flint.fmpq_mat(nrows, size + 1)
    for k, col in enumerate(cols):
        for r0, a, b, b1, c, v in col:
            mp[r0, k] += v * u ** a * l ** b * lp ** b1 * m ** c
    rr, rank = mp.rref()
    if rank > size:
        return None
    if rank < size or not all((rr[j, j] for j in range(size))):
        ri = [next((k for k in range(size + 1) if rr[j, k])) for j in range(rank)]
        if details:
            print('rank', rank, 'size', size, 'lastpiv', ri[-1])
        if size in ri:
            return None
        res = [fmpq(0)] * size
        for j in range(rank):
            res[ri[j]] = rr[j, size]
        return res
    return [rr[j, size] for j in range(size)]
