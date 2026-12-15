"""Direct 4D tidal fields and stress in the EF gauge.
The mass is one, y=cos(theta), w=i phi, u=i a.
V=-A_v has a monic radial coefficient for the incoming scalar harmonic.
"""
from kerr import *
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path


def harmon(l, m):
    assert l >= abs(m)
    # (1−y²)^|m|/2 times monic derivative of Legendre
    n = l - abs(m)
    cs = [Q(0)] * (n + 3)
    cs[n] = Q(1)
    for k in range(n - 2, -1, -2):
        cs[k] = -(k + 1) * (k + 2) * cs[k + 2] / ((n - k) * (n + k + 2 * abs(m) + 1))
    return (sum((y ** j * fmpq(a.numerator, a.denominator) for j, a in enumerate(cs) if a)) * t ** abs(m)).norm()


def radial(l, m, spin):
    # ΔR''+[(1−spin)Δ'+2um]R'−(l+spin)(l−spin+1)R
    n = l + spin
    cs = [Z] * (n + 3)
    cs[n] = O
    for j in range(n - 1, -1, -1):
        cs[j] = ((j + 2) * (j + 1) * (1 + u * u) * cs[j + 2] - 2 * u * m * (j + 1) * cs[j + 1]) / ((j - n) * (j + n + 1 - 2 * spin))
    out = sum((z * (r - 1) ** j for j, z in enumerate(cs) if z))
    assert not Dlt * out.dr().dr() + ((1 - spin) * Dlt.dr() + 2 * m * u) * out.dr() - (l + spin) * (l - spin + 1) * out
    return out.norm()


def int_from(f, r0):
    z = f.norm()
    ret = Z
    for (i, j, k), v in z.p.terms():
        n = j + z.a + 1
        assert n > 0
        ret += u ** i * y ** k * t ** z.b * (r ** n - r0 ** n) * (v / n)
    return ret.norm()


def c_pole(l, m, sig, h, rm):
    """Integrate (d_y−sig*m/s)c = −2t0 R(t0)(h'−sig*m*h/s).
    The variation-of-constants integral uses a finite Legendre expansion.
    The l=0 magnetic or electric charge is fixed to zero in each helicity.
    """
    t0 = sig * u * y
    g = Z
    for (i, j, k), v in rm.p.terms():
        g += u ** i * t0 ** (j + rm.a + 1) * y ** k * t ** rm.b * v
    src = (2 * g.dy() * h).norm()
    corr = Z
    for j in range(2 * l - 1, abs(m) - 1, -1):
        hj = harmon(j, m)
        q = (src / t ** abs(m)).norm()
        if not q:
            break
        assert q.b >= 0 and (not q.b % 2)
        poly = q.p * S ** (q.b // 2)
        coeff = F(C.from_dict({(i, jr, 0): v for (i, jr, k), v in poly.terms() if k == j - abs(m)}), q.a)
        src = (src - coeff * hj).norm()
        if j > 0:
            corr -= coeff * (s * hj.dy() + sig * m * hj) / (j * (j + 1))
        else:
            assert not coeff
    assert not src, (l, m, sig, h, rm, g, src, coeff)
    cp = (corr - 2 * g * h).norm()
    assert not cp.dy() - sig * m / s * cp + 2 * g * (h.dy() - sig * m * h / s)
    return cp

@lru_cache(None)
def electric(l, m, helicity=0):
    h = harmon(l, m)
    rm = radial(l, m, -1)
    rp = radial(l, m, 1)
    X = Yc = A = P = Wv = U0 = Z
    for sig in [1, -1] if not helicity else [helicity]:
        t0 = sig * u * y
        ang = (s * h.dy() - sig * m * h).norm()
        T = (r + t0) * rm * ang
        X -= T / (2 * s)
        Yc += sig * T / 2
        # Σ A=Q1, ΣP=C2, Q1+σ C2 from the radial Maxwell equation
        cp = c_pole(l, m, sig, h, rm)
        G = (r - t0) * (l * (l + 1) * rm * h + sig * u * rm.dr() * ang)
        part = (cp - int_from(G, t0)) / (2 * (r - t0) ** 2)
        A += part
        P += sig * part
        left = rp * (r + t0) * (s * h.dy() + sig * m * h) / 4
        Wv += sig * (Dlt * T / 4 - left) * si
        U0 -= (Dlt * T / 4 + left) / s
    J = Sig * P - u * s * X
    Yv = (U0 - u * J) * si
    Yw = J + u * s * Yv
    Rw = Yc + u * s * A
    ff = compact([[Z, -A, -Yv, -Wv], [A, Z, X, Rw], [Yv, -X, Z, Yw], [Wv, -Rw, -Yw, Z]])
    return ff


def check_maxwell(ff, m, mark=''):
    for i, j, k in combinations(ix, 3):
        res = (deriv(ff[j][k], i, m) + deriv(ff[k][i], j, m) + deriv(ff[i][j], k, m)).norm()
        assert not res, ('dF', mark, (i, j, k), res)
    up = mul(mul(gi, ff), gi)
    for j in ix:
        res = sum((deriv(Sig * up[i][j], i, m) for i in ix)).norm()
        assert not res, ('div', mark, j, res)

@lru_cache(None)
def inputs(m):
    h = linear(m)
    c = check(h, m)
    return (h, c)


def second(a, b):
    h, c = inputs(a)
    k, e = inputs(b)
    # (g^{-1} h_a) Gamma^(1)[h_b]
    cc = [neg(l) for l in raise_index(mul(gi, h), e)]
    RR = plus(lin_ric(cc, a + b), ric_prod(c, e))
    if a != b:
        ce = [neg(l) for l in raise_index(mul(gi, k), c)]
        RR = plus(RR, lin_ric(ce, a + b), ric_prod(e, c))
    assert not any((RR[i][j] - RR[j][i] for i in ix for j in ix))
    return compact(RR)


def checkdiv(R2, m):
    T = mul(gi, R2)
    trace = sum((T[i][i] for i in ix))
    for j in ix:
        z = sum((deriv(T[i][j], i, m) + sum((gb[i][i][k] * T[k][j] - gb[k][i][j] * T[i][k] for k in ix)) for i in ix)) - deriv(trace, j, m) / 2
        assert not z, (j, z)


def normalized(m, remove_B=True):
    h = electric(2, m)
    if abs(m) > 1 or not remove_B:
        return h
    pos = electric(1, m, 1)
    neg = electric(1, m, -1)
    weight = u * 2 / 3 if not m else u / 2
    h = compact(mat(lambda i, j: h[i][j] - weight * (pos[i][j] - neg[i][j])))
    check_maxwell(h, m)
    assert not any((i == 1 and j + h[2][3].a == 2 for (i, j, k), a in h[2][3].p.terms()))
    return h


def current(ff, m):
    up = mul(mul(gi, ff), gi)
    return [sum((deriv(Sig * up[i][j], i, m) for i in ix)).norm() for j in ix]


def mixed_current(hm, fm, remove_B=True):
    h = linear(hm)
    check(h, hm)
    ff = normalized(fm, remove_B)
    check_maxwell(ff, fm)
    up = mul(mul(gi, ff), gi)
    a = mul(mul(gi, h), up)
    # current = derivative of −δ(Σ F^mu nu), trace h=0
    cur = [sum((deriv(Sig * (a[i][j] - a[j][i]), i, hm + fm) for i in ix)).norm() for j in ix]
    assert not sum((deriv(cur[j], j, hm + fm) for j in ix))
    return cur


def matter_full(p, q, remove_B):
    fa = normalized(p, remove_B)
    fb = normalized(q, remove_B)
    raw = mul(mul(fa, gi), fb)
    if p != q:
        raw = plus(raw, mul(mul(fb, gi), fa))
    up = mul(gi, raw)
    tr = sum((up[i][i] for i in ix))
    T = compact(mat(lambda i, j: 2 * raw[i][j] - g[i][j] * tr / 2))
    checkdiv(T, p + q)
    return T
