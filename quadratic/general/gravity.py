"""Null-plane GGG density: no radial or angular integration by parts.
N=(n,b_+) spans a totally null integrable plane. A pair of same-helicity
radiation gauges has common kernel N. Their bilinear Ricci again annihilates N.
"""
from null_frame import *


def dy12(f):
    if not f:
        return Z
    v = f.dy()
    for i in (0, 1):
        z = F(f.p.derivative(11 + i), f.a, f.b, f.c)
        v += z * (ms[i] ** 2 / s - lams[i]) + (f - z * B0[i]) * B0[i] / s
    return v.norm()


def derivative(k, v):
    return (ev[k][1] * (v.dr() + (A0[0] + A0[1]) * v) + ev[k][2] * dy12(v) + ev[k][3] * v * (ms[0] + ms[1])).norm()


def calculate(sign=1):
    M, _, _, _, X = leg(0, sign)
    N, _, _, _, Y = leg(1, sign)
    test = leg(2, -sign)[1]
    nil = (1, 2) if sign == 1 else (1, 3)
    co = (0, 3) if sign == 1 else (0, 2)
    assert all((not conn[x][k][j] for x, j, k in product(nil, co, nil)))
    assert not any((sum((M[i][k] * N[k][j] for k in ix)) for i, j in product(ix, repeat=2)))
    # Z^k_ij, the second-order Christoffel coefficient.
    z = [compact(mat(lambda i, j: -sum((M[k][p] * Y[p][i][j] + N[k][p] * X[p][i][j] for p in ix)))) for k in ix]
    assert all((not z[k][i][j] for k, i, j in product(ix, repeat=3) if k not in nil or i in nil or j in nil))
    assert all((not any((C0[k][i][j] for k, i, j in product(ix, repeat=3) if i in nil and (k in co or j in nil))) for C0 in (X, Y)))
    assert all((not any((C0[k][i][j] for k in co for i in ix for j in nil)) for C0 in (X, Y)))
    # Only the 33 projection survives the opposite-helicity contraction.
    i = co[1]
    rr = Z
    for k in nil:
        rr += derivative(k, z[k][i][i])
        rr += sum((conn[j][k][j] * z[k][i][i] for j in ix))
    rr -= 2 * sum((conn[j][i][k] * z[j][k][i] for j in nil for k in co))
    rr -= 2 * sum((X[k][i][j] * Y[j][i][k] for k, j in product(ix, repeat=2)))
    rr = rr.norm()
    return (rr, (test[i][i] * rr * Sig).norm())


def angular_all(v):
    der = v.dy()
    for i in range(3):
        coeff = F(v.p.derivative(11 + i), v.a, v.b, v.c)
        der += coeff * (ms[i] ** 2 / s - lams[i]) + (v - coeff * B0[i]) * B0[i] / s
    return der.norm()


def check_divergence():
    mx, _, _, _, cx = leg(0, 1)
    my, _, _, _, cy = leg(1, 1)
    _, h, _, _, _ = leg(2, -1)
    w = []
    for k0 in (1, 2):
        z33 = (-sum((mx[k0][p] * cy[p][3][3] + my[k0][p] * cx[p][3][3] for p in ix))).norm()
        # Coordinate flux density Σ h_3^{33} Z^μ_33. Only r and y derivatives survive.
        w.append((Sig * h[3][3] * z33 * ev[k0][k0]).norm())
    dy = angular_all(w[1])
    dr = (w[0].dr() + sum(A0) * w[0]).norm()
    direct = calculate()[1]
    standard = compute((1, 1, -1))
    residual = (direct - standard - dr - dy).norm()
    assert not residual
    print('The two Einstein vertices differ by the exact boundary derivative.')
