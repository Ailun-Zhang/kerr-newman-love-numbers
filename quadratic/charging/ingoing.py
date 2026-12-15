"""Exact rational tests of a 4-D charging formula, including points with f=0.
Coordinates v,r,y=cos(theta),ingoing phi.  No division by f at any step.
Run with Python 3 and SymPy. The order of axes in this chart is left handed.
"""
import sympy as sp
from itertools import permutations
I = sp.I
R = sp.Rational
v, r, y, p = sp.symbols('v r y p', real=True)
x = (v, r, y, p)
dv, dr, dy, dp = tuple((sp.eye(4)[:, i] for i in range(4)))
K = dv


def wedge(u, w):
    return u * w.T - w * u.T


def exterior(u):
    du = u.jacobian(x)
    return du.T - du


def check(a, name):
    residual = [sp.cancel(sp.expand_complex(t)) for t in list(a)] if isinstance(a, sp.MatrixBase) else [sp.cancel(sp.expand_complex(a))]
    assert set(residual) == {0}, (name, residual)


def kn(m, q, a, Rr):
    sig = Rr ** 2 + a ** 2 * y ** 2
    X = dv - a * (1 - y ** 2) * dp
    g = -dv * dv.T + (dr * X.T + X * dr.T) + sig / (1 - y ** 2) * dy * dy.T + (Rr ** 2 + a ** 2) * (1 - y ** 2) * dp * dp.T + (2 * m * Rr - q ** 2) / sig * X * X.T
    pot = -q * Rr / sig * X
    return (sig, X, g, pot, 1 - 2 * m / (Rr + I * a * y), q / (Rr + I * a * y))


def verify(m, q, a, rho, mu, t, label):
    c = (1 + t * t) / (1 - t * t)
    s = 2 * t / (1 - t * t)
    M = c * m + s * q
    Q = s * m + c * q
    sig, X, g, A, E, P = kn(m, q, a, r)
    sigp, Xp, gp, Ap, Ep, Pp = kn(M, Q, a, r + M - m)
    point = {r: rho + m, y: mu}

    def at(u):
        v = u.subs(point)
        return v.applyfunc(sp.cancel) if isinstance(v, sp.MatrixBase) else sp.cancel(v)

    def grad(u):
        return at(sp.Matrix([sp.diff(u, xj) for xj in x]))

    def star(H, G, vol):
        mat = G.inv() * H * G.inv()
        ans = sp.zeros(4)
        for i, j, k, l in permutations(range(4)):
            ans[i, j] += vol * sp.LeviCivita(i, j, k, l) * mat[k, l] / 2
        return ans
    G, Gp = (at(g), at(gp))
    S, Sp = (at(sig), at(sigp))
    k = g * K
    f = -at(k)[0]
    dk = at(exterior(k))
    F = at(exterior(A))
    Fp = at(exterior(Ap))
    U = dk + I * star(dk, G, -S)
    W = F + I * star(F, G, -S)
    Wp = Fp + I * star(Fp, Gp, -Sp)
    D = (1 + c + (1 - c) * E + 2 * s * P) / 2
    C = sigp / sig
    beta = (1 - C) * X
    B = at(beta)
    Z = (1 - c) * U / 2 + (s + (c - 1) * at(P).conjugate()) * W
    check((K.T * U).T - grad(E) - 2 * at(P).conjugate() * grad(P), 'Ernst')
    check((K.T * W).T - grad(P), 'Maxwell')
    check((K.T * Z).T - grad(D), 'dD')
    check(at(D) * at(D).conjugate() - at(C), 'C')
    check(at(Ep * D - (1 - c + (1 + c) * E - 2 * s * P) / 2), 'Ernst prime')
    check(at(Pp * D - (s * (1 - E) / 2 + c * P)), 'Phi prime')
    check(at(exterior(beta)) - 2 * (at(D).conjugate() * Z).applyfunc(sp.re), 'd beta')
    check(Gp - at(C) * G - at(k) * B.T - B * at(k).T + f / at(C) * B * B.T, 'metric')
    Y = (-s * U / 2 + (c + s * at(P).conjugate()) * W - at(Pp) * Z) / at(D)
    check(Wp - at(C) * Y - wedge(B, grad(Pp)), 'selfdual Maxwell')
    for n in (dr, dy, dp):
        N = G.inv() * n
        check(Gp.inv() * n - (N - K * B.dot(N)) / at(C), 'inverse stationary')
    if 'horizon' in label:
        n = G.inv() * dr
        np = Gp.inv() * dr
        check(n[1], 'seed characteristic')
        check(np[1], 'target characteristic')
        check(np[3] / np[0] - a / ((rho + M) ** 2 + a ** 2), 'omega prime')
    if 'ergosurface' in label:
        check(f, 'f=0')


def test_backgrounds():
    verify(5, 3, R(12, 5), R(16, 5), R(3, 7), R(1, 4), 'future horizon')
    verify(5, 3, R(12, 5), 4, 0, R(-1, 3), 'equatorial ergosurface + uncharge')
    verify(5, 3, 3, R(16, 5), R(4, 5), R(1, 5), 'inclined ergosurface')
    verify(5, 3, 3, 3, R(-1, 2), R(-1, 6), 'inside ergoregion')
    verify(5, 3, 3, 9, R(1, 2), R(1, 5), 'exterior')
    verify(5, 0, 3, 4, R(-2, 3), R(1, 3), 'vacuum future horizon')
    verify(5, 0, 0, 5, R(1, 7), R(1, 3), 'nonrotating horizon ergosurface')
    print('Seven exact ingoing electromagnetic and metric checks passed.')
