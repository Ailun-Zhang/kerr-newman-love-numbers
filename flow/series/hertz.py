"""Complete linear ORG fields including the low harmonic data.
x=r-1, z=1/x, u=i a, S=1-y², BL w=i phi, b=1. Gravitational E,B are
respectively unit in xi,xibar and unit in xi,-xibar; V,W act on zeta.
"""

from electro import *


@lru_cache(None)
def radius(l, m, j):
    n = l + j
    ai = one
    prev = zero
    v = one
    d2 = 1 + u * u
    for h in range(1, min(n, D) + 1):
        k = n - h
        nxt = ((k + 1) * (2 * u * m * ai - d2 * (k + 2) * prev)) / (h * (k + l - j + 1))
        v += nxt * z**h
        prev, ai = ai, nxt
    assert not (
        delta * v.dx(n).dx(n - 1) + (2 * (1 - j) + 2 * u * m * z) * v.dx(n) - (l + j) * (l - j + 1) * v
    )
    return v


@lru_cache(None)
def phase(m):
    prev = zero
    ai = one
    v = one
    for i in range(1, D + 1):
        nxt = (-u * m * ai + (1 + u * u) * (i - 2) * prev) / i
        v += nxt * z**i
        prev, ai = ai, nxt
    assert not (delta * v.dx(0) - m * u * z * v)
    return v


r1 = 1 + z
sig = r1 * r1 - z * z * u * u * y * y
sigh = r1 * r1 - z * z * u * u
f0 = 1 - 2 * z * r1 / sig
gt = [zero, zero, 2 * u * z * z * r1 * s / sig]
gh = diag(sig / delta, sig / s, -s * (sigh - 2 * z * z * z * r1 * s * u * u / sig))


@lru_cache(None)
def leg1(l, m, e):
    # e=1 gives the unbarred potential. K has the sign of the opposite Maxwell projector.
    lam = l * (l + 1)
    Yh = H(l, m)
    k = s * Yh.dy() + e * m * Yh
    v = radius(l, m, 1)
    return (phase(m) * (Yh * v - e * u * z * k * v.dx(l + 1) / lam) / (1 + e * u * z * y)).norm()


@lru_cache(None)
def leg2(l, m, e):
    lam = l * (l + 1)
    den = lam * (lam - 2)
    Yh = H(l, m)
    angular1 = s * Yh.dy() + e * m * Yh
    G = 2 * (y + e * m) * angular1 - lam * s * Yh
    v = radius(l, m, 2)
    vp = v.dx(l + 2)
    vpp = vp.dx(l + 1)
    Ze = r1 - z * e * u * y
    We = r1 + z * e * u * y
    N = [one, sig / delta, zero, u * z * s]
    B = [-e * u * z, zero, sig / s, e * sigh]
    nn = (v * (den * Yh - 2 * e * u * z * (lam - 2) * angular1 / Ze)).norm()
    nb = ((vp - v / Ze - v / We) * (lam - 2) * angular1 - e * u * z * (1 / Ze - 1 / We) * G * vp).norm()
    bb = ((vpp - 2 * vp / Ze) * G).norm()
    fn = -phase(m) / (We**2 * den)
    t = [
        [
            ((nn * N[i] * N[k] + nb * (N[i] * B[k] + B[i] * N[k]) + bb * B[i] * B[k]) * fn).norm()
            for k in range(4)
        ]
        for i in range(4)
    ]
    h = sym(
        lambda i, j: (
            t[0][0] * gh[i][j] - f0 * t[i + 1][j + 1] - gt[i] * t[0][j + 1] - gt[j] * t[0][i + 1]
        )
    )
    xi = (-t[0][0] * We**2 / (1 + e * u * z * y) ** 2).norm()
    return h, xi


@lru_cache(None)
def org(l, m, b):
    assert abs(m) <= l and b in "EBVW"
    e = 1 if b in "EV" else -1
    if b in "EB":
        g1, v1 = leg2(l, m, 1)
        g2, v2 = leg2(l, m, -1)
        out = addm(g1, scale(g2, e)), v1, e * v2, zero, zero
    else:
        out = bare()[0], zero, zero, leg1(l, m, 1), e * leg1(l, m, -1)
    verify(field_eq(dict(ebg), 1, out, l, m), (l, m, b, "incident"))
    return out
