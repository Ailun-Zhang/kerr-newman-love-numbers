"""Stationary Maxwell harmonics. Same helicity construction as quadratic/seed,
using the common curvature polynomial algebra to the order required here."""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from curvature import (
    fmpq,
    F,
    C,
    Z,
    Y,
    Dlt,
    S,
    O,
    t,
    r,
    y,
    s,
    si,
    Sig,
    u,
    compact,
    mul,
    gi,
    ix,
    deriv,
    mat,
)


def neg(a):
    return mat(lambda i, j: -a[i][j])


def harmon(l, m):
    assert l >= abs(m)
    # (1−y²)^|m|/2 times monic derivative of Legendre
    n = l - abs(m)
    cs = [Q(0)] * (n + 3)
    cs[n] = Q(1)
    for k in range(n - 2, -1, -2):
        cs[k] = -(k + 1) * (k + 2) * cs[k + 2] / ((n - k) * (n + k + 2 * abs(m) + 1))
    return (
        sum(y**j * fmpq(a.numerator, a.denominator) for j, a in enumerate(cs) if a) * t ** abs(m)
    ).norm()


def radial(l, m, spin):
    # ΔR''+[(1−spin)Δ'+2um]R'−(l+spin)(l−spin+1)R
    n = l + spin
    cs = [Z] * (n + 3)
    cs[n] = O
    for j in range(n - 1, -1, -1):
        cs[j] = ((j + 2) * (j + 1) * (1 + u * u) * cs[j + 2] - 2 * u * m * (j + 1) * cs[j + 1]) / (
            (j - n) * (j + n + 1 - 2 * spin)
        )
    out = sum(z * (r - 1) ** j for j, z in enumerate(cs) if z)
    assert (
        not Dlt * out.dr().dr()
        + ((1 - spin) * Dlt.dr() + 2 * m * u) * out.dr()
        - (l + spin) * (l - spin + 1) * out
    )
    return out.norm()


def int_from(f, r0):
    z = f.norm()
    ret = Z
    for (i, j, k), v in z.p.terms():
        n = j + z.a + 1
        assert n > 0
        ret += u**i * y**k * t**z.b * (r**n - r0**n) * (v / n)
    return ret.norm()


def c_pole(l, m, sig, h, rm):
    """Integrate (d_y−sig*m/s)c = −2t0 R(t0)(h'−sig*m*h/s).
    The variation-of-constants integral uses a finite Legendre expansion.
    The l=0 magnetic or electric charge is fixed to zero in each helicity.
    """
    t0 = sig * u * y
    g = Z
    for (i, j, k), v in rm.p.terms():
        g += u**i * t0 ** (j + rm.a + 1) * y**k * t**rm.b * v
    src = (2 * g.dy() * h).norm()
    corr = Z
    for j in range(2 * l - 1, abs(m) - 1, -1):
        hj = harmon(j, m)
        q = (src / t ** abs(m)).norm()
        if not q:
            break
        assert q.b >= 0 and not q.b % 2
        poly = q.p * S ** (q.b // 2)
        coeff = F(
            C.from_dict({(i, jr, 0): v for (i, jr, k), v in poly.terms() if k == j - abs(m)}), q.a
        )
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
    for sig in ([1, -1] if not helicity else [helicity]):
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


def check_maxwell(ff, m, mark=""):
    for i, j, k in combinations(ix, 3):
        res = (deriv(ff[j][k], i, m) + deriv(ff[k][i], j, m) + deriv(ff[i][j], k, m)).norm()
        assert not res, ("dF", mark, (i, j, k), res)
    up = mul(mul(gi, ff), gi)
    for j in ix:
        res = sum(deriv(Sig * up[i][j], i, m) for i in ix).norm()
        assert not res, ("div", mark, j, res)
