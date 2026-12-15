"""True quadratic Teukolsky source evaluated algebraically for static Kerr tides.
The curvature source uses Kinnersley normalization in ingoing coordinates.
Use g=g0+e*h1+e^2*h2, no factorial, with monomial multiplicities."""
from kerr import *
from functools import lru_cache
from flint import fmpq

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


def cn(R, p, q):
    return sum((R[i][j] * p[i] * q[j] for i in ix for j in ix)).norm()


def source(R, m, sign=1):
    k = K(sign, m)
    db = k.db
    al, bb, pi, rho, rb = (k.alpha, k.bb, k.pi, k.rho, k.rb)
    n, b = (k.n_up, k.b_up)
    nm, mm, nn = (cn(R, n, b), cn(R, b, b), cn(R, n, n))
    A = db(nm) + (-2 * k.tb + 2 * al) * nm + si * mm.dr() / 2 - (2 * k.mu - k.mub) * mm
    B = -si * nm.dr() / 2 + (2 * k.mu + 2 * k.mub) * nm - db(nn) - (-k.tb + 2 * bb + 2 * al) * nn
    res = si / 2 * (-A.dr() + 7 * rho * A) + db(B) + (-k.tb + bb + 3 * al + 4 * pi) * B
    return (Sig * (r - sign * u * y) ** 4 * res / 2).norm()


def checkdiv(R2, m):
    T = mul(gi, R2)
    trace = sum((T[i][i] for i in ix))
    for j in ix:
        z = sum((deriv(T[i][j], i, m) + sum((gb[i][i][k] * T[k][j] - gb[k][i][j] * T[i][k] for k in ix)) for i in ix)) - deriv(trace, j, m) / 2
        assert not z, (j, z)
import math
from fractions import Fraction as Q
from itertools import combinations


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


def matter(p, q, remove_B):
    fa = normalized(p, remove_B)
    fb = normalized(q, remove_B)
    raw = mul(mul(fa, gi), fb)
    if p != q:
        raw = plus(raw, mul(mul(fb, gi), fa))
    up = mul(gi, raw)
    tr = sum((up[i][i] for i in ix))
    T = compact(mat(lambda i, j: 2 * raw[i][j] - g[i][j] * tr / 2))
    assert not any((T[i][j] - T[j][i] for i in ix for j in ix))
    TT = mul(gi, T)
    assert not sum((TT[i][i] for i in ix))
    checkdiv(T, p + q)
    return T


def jmix(hm, fm, remove_B):
    h, _ = inputs(hm)
    ff = normalized(fm, remove_B)
    up = mul(mul(gi, ff), gi)
    a = mul(mul(gi, h), up)
    cur = [sum((deriv(Sig * (a[i][j] - a[j][i]), i, hm + fm) for i in ix)).norm() for j in ix]
    assert not sum((deriv(cur[j], j, hm + fm) for j in ix))
    return cur


def force(cur, m, sig=1):
    jv, jr, jy, jw = cur
    a = (jv + u * s * jw) / (r + sig * u * y)
    c = jy + sig * s * jw
    return ((s * (a.dy() + sig * u * a.dr()) - sig * m * a - (r - sig * u * y) * c.dr() - 2 * c) / t).norm()


def angular_norm(p):
    v = (p * p).norm()
    assert not v.a and (not v.b) and (v.c >= 0) and (not v.c % 2)
    poly0 = v.p * S ** (v.c // 2)
    return sum((2 * c / (j + 1) for (k, h, j), c in poly0.terms() if not j % 2), fmpq(0))


def modes():
    for p in range(-2, 3):
        for q in range(-2, 3):
            if not 0 <= p + q <= 2 or (not p + q and p < 0):
                continue
            for rem in (0, 1):
                if p >= q:
                    yield (2, p, q, rem)
                yield (1, p, q, rem)


def integrand(j, p, q, rem):
    m = p + q
    if j == 2:
        T = matter(p, q, rem)
        z = -source(T, m)
        h = angular(-m)
    else:
        J = jmix(p, q, rem)
        z = force(J, m)
        h = angular_em(2, m)
    return (z * h / angular_norm(h)).norm()


def extract(a, b):
    m = a + b
    V = second(a, b)
    checkdiv(V, m)
    W = (source(V, m) * angular(-m)).norm()
    assert W.a == -7 and (not W.b) and (W.c % 2 == 0) and (W.c >= 0)
    P = W.p * S ** (W.c // 2)
    norm = Q(2 ** 5 * math.factorial(2 + m) * math.factorial(2 - m), math.factorial(5))
    d = [{} for _ in range(7)]
    for (i, h, j), val in P.terms():
        i, h, j = map(int, (i, h, j))
        mass = 9 - i - h
        assert 0 <= mass <= 6
        d[mass][h, j] = Q(str(val)) / norm
    return d
