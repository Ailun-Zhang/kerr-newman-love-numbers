"""Stationary Maxwell modes in ingoing Kerr coordinates.
Separate the gravitationally induced rotation from the independently applied field.
"""
from kerr import *
from itertools import combinations
from pathlib import Path
BASE = Path(__file__).resolve().parent / 'data' / 'maxwell'


def harmon(l, m):
    assert 0 <= abs(m) <= l
    n = l - abs(m)
    vals = [O * 0] * (n + 3)
    vals[n] = O
    for j in range(n - 2, -1, -2):
        vals[j] = -vals[j + 2] * (j + 1) * (j + 2) / ((n - j) * (n + j + 2 * abs(m) + 1))
    return (sum((v * y ** j for j, v in enumerate(vals))) * t ** abs(m)).norm()


def angular_em(l, m, sig=1):
    h = harmon(l, m)
    return ((s * h.dy() - sig * m * h) / t).norm()


def ag(l, m, sig):
    if l < abs(m):
        return Z
    h = harmon(l, m)
    return (s * h.dy() + sig * m * h) / (l * (l + 1))


def radial(l, m, spin):
    n = l + spin
    vals = [Z] * (n + 3)
    vals[n] = O
    for j in range(n - 1, -1, -1):
        vals[j] = ((j + 2) * (j + 1) * (1 + u * u) * vals[j + 2] - 2 * u * m * (j + 1) * vals[j + 1]) / ((j - n) * (j + n + 1 - 2 * spin))
    w = sum((v * (r - 1) ** j for j, v in enumerate(vals) if v))
    assert not Dlt * w.dr().dr() + ((1 - spin) * Dlt.dr() + 2 * u * m) * w.dr() - (l + spin) * (l - spin + 1) * w
    return w.norm()

@lru_cache(None)
def electric(l, m, helicity=0):
    assert l in (1, 2)
    h = harmon(l, m)
    rm = radial(l, m, -1)
    rp = radial(l, m, 1)
    Xy = Yc = A0 = P0 = Wv = U0 = Z
    for sig in [1, -1] if not helicity else [helicity]:
        t0 = sig * u * y
        ang = (s * h.dy() - sig * m * h).norm()
        T = (r + t0) * rm * ang
        Xy -= T / (2 * s)
        Yc += sig * T / 2
        if l == 1:
            g0 = t0
            cp = -2 * g0 * h - 2 * sig * u * ag(l, m, sig)
            intg = (r - t0) ** 2 * h
        else:
            z0 = -1 + u * m / 2
            g0 = t0 * (t0 + z0)
            cp = -2 * g0 * h - 2 * sig * u * z0 * ag(l, m, sig) - 4 * u * u * (ag(l + 1, m, sig) + (l * l - m * m) * ag(l - 1, m, sig) / ((2 * l - 1) * (2 * l + 1)))
            intg = (r - t0) ** 2 * ((3 * (t0 + z0) + 2 * (r - t0)) * h + sig * u * ang / 2)
        assert not cp.dy() - sig * m * cp / s + 2 * g0 * ang / s
        assert not intg.dr() - (r - t0) * (l * (l + 1) * rm * h + sig * u * rm.dr() * ang)
        part = (cp - intg) / (2 * (r - t0) ** 2)
        A0 += part
        P0 += sig * part
        left = rp * (r + t0) * (s * h.dy() + sig * m * h) / 4
        Wv += sig * (Dlt * T / 4 - left) * si
        U0 -= (Dlt * T / 4 + left) / s
    J = Sig * P0 - u * s * Xy
    Yv = (U0 - u * J) * si
    Yw = J + u * s * Yv
    Rw = Yc + u * s * A0
    out = compact([[Z, -A0, -Yv, -Wv], [A0, Z, Xy, Rw], [Yv, -Xy, Z, Yw], [Wv, -Rw, -Yw, Z]])
    check_maxwell(out, m)
    return out


def check_maxwell(ff, m):
    for i, j, k in combinations(ix, 3):
        assert not deriv(ff[j][k], i, m) + deriv(ff[k][i], j, m) + deriv(ff[i][j], k, m)
    up = mul(mul(gi, ff), gi)
    for j in ix:
        assert not sum((deriv(Sig * up[i][j], i, m) for i in ix))

@lru_cache(None)
def normalized(m, remove_B):
    h = electric(2, m)
    if abs(m) > 1 or not remove_B:
        return h
    pos = electric(1, m, 1)
    neg = electric(1, m, -1)
    weight = (u * 2 / 3 if not m else u / 2) * remove_B
    h = compact(mat(lambda i, j: h[i][j] - weight * (pos[i][j] - neg[i][j])))
    check_maxwell(h, m)
    return h
