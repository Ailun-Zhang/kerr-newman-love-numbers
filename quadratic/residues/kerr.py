"""Static electric Kerr quadrupoles, Kinnersley (+---), ingoing v,r,y=cos theta,w=i phi_in.
An angular hat absorbs a factor sqrt(2). Complex conjugation interchanges both u and w signs.
This uses the CCK ORG operator on the monic retarded Hertz solution, with angular normalization
set by the leading gravitoelectric tide. No expansion of the horizon boundary condition."""
from polynomials import *
ix = range(4)
Dlt = r * r - 2 * r - u * u
H = r * r - u * u
Sig = r * r - u * u * y * y
si = Sig ** (-1)
g = [[1 - 2 * r * si, -O, Z, -2 * r * si * u * s], [-O, Z, Z, -u * s], [Z, Z, -Sig / s, Z], [-2 * r * si * u * s, -u * s, Z, s * (H - 2 * r * si * u * u * s)]]
# g^-1 from ingoing Kerr
gi = [[si * u * u * s, -H * si, Z, -u * si], [-H * si, -Dlt * si, Z, -u * si], [Z, Z, -s * si, Z], [-u * si, -u * si, Z, si / s]]
assert not any((sum((g[i][k] * gi[k][j] for k in ix)) - int(i == j) for i in ix for j in ix))


def mat(f):
    return [[f(i, j) for j in ix] for i in ix]


def mul(a, b):
    return mat(lambda i, j: sum((a[i][k] * b[k][j] for k in ix)))


def deriv(F, i, m):
    return Z if i == 0 else F.dr() if i == 1 else F.dy() if i == 2 else F * m


def compact(h):
    return mat(lambda a, b: h[a][b].norm())


class K:

    def __init__(self, sign, m):
        h = u * sign
        self.db = lambda p: (-t * p.dy() + m * sign * p / t) / (r - h * y)
        self.rho = rho = -1 / (r - h * y)
        self.rb = rb = -1 / (r + h * y)
        self.beta = -rb * y / (2 * t)
        self.bb = -rho * y / (2 * t)
        self.pi = h * t * rho * rho
        self.alpha = self.pi - self.bb
        self.tau = -h * t * si
        self.tb = h * t * si
        self.mu = rho * si / 2
        self.mub = rb * si / 2
        self.n_down = [si / 2, Z, Z, u * s * si / 2]
        self.n_up = [Z, -si / 2, Z, Z]
        self.b_up = [-h * t / (r - h * y), Z, -t / (r - h * y), sign / t / (r - h * y)]
        self.b_down = [-h * t / (r - h * y), Z, (r + h * y) / t, sign * H * t / (r - h * y)]
        for i in ix:
            assert not sum((g[i][j] * self.b_up[j] for j in ix)) - self.b_down[i]


def angular(m):
    assert abs(m) <= 2
    return t ** (2 - abs(m)) * (1 - (1 if m >= 0 else -1) * y) ** abs(m)


def ef_hertz(F0, m, sign):
    # Eq. (32) Keidl et al. (2010), with Psi=F0/Delta^2.
    k = K(sign, m)
    db = k.db
    al, bb, pi, rho, rb = (k.alpha, k.bb, k.pi, k.rho, k.rb)
    n, b = (k.n_down, k.b_down)
    p1 = db(F0) + (-4 * al + pi) * F0
    p2 = -(F0.dr() + 3 * rho * F0) * si / 2
    hnn = db(p1) + (-3 * al - bb + 5 * pi) * p1
    hmm = (-p2.dr() + (2 * rho + rb) * p2) * si / 2
    hnm = db(p2) + (-3 * al + bb + 5 * pi + k.tb) * p2 + (-p1.dr() + 2 * (rho - rb) * p1) * si / 2
    return compact(mat(lambda i, j: (r - sign * u * y) ** 4 / 2 * (n[i] * n[j] * hnn + b[i] * b[j] * hmm - (n[i] * b[j] + n[j] * b[i]) * hnm / 2)))


def linear(m, helicity=0):
    co = [1, 2, 1][abs(m)]
    den = [1, 3, 3][abs(m)]
    L = [ef_hertz(-co * polynomial(2, m) * angular(m * h) * (-1 if m * h < 0 and m % 2 else 1) / den, m, h) for h in ([1, -1] if not helicity else [helicity])]
    return compact(mat(lambda i, j: sum((w[i][j] for w in L))))


def gamma_lower(h, m):
    return [mat(lambda i, j: (deriv(h[k][j], i, m) + deriv(h[i][k], j, m) - deriv(h[i][j], k, m)) / 2) for k in ix]


def raise_index(up, l):
    return [compact(mat(lambda i, j: sum((up[k][p] * l[p][i][j] for p in ix)))) for k in ix]


def ric_der(ch, m):
    return mat(lambda i, j: sum((deriv(ch[k][i][j], k, m) - deriv(ch[k][i][k], j, m) for k in ix)))


def ric_prod(c1, c2):
    return mat(lambda i, j: sum((c1[k][k][p] * c2[p][i][j] - c1[k][j][p] * c2[p][i][k] for k in ix for p in ix)))


def plus(*aa):
    return mat(lambda i, j: sum((a[i][j] for a in aa)))


def neg(a):
    return mat(lambda i, j: -a[i][j])
gb = raise_index(gi, gamma_lower(g, 0))


def lin_ric(c1, m):
    return compact(plus(ric_der(c1, m), ric_prod(gb, c1), ric_prod(c1, gb)))


def Christoffel1(h, m):
    a = raise_index(gi, gamma_lower(h, m))
    b = raise_index(mul(gi, h), gb)
    return [compact(plus(x, neg(y_))) for x, y_ in zip(a, b)]


def check(h, m):
    assert not any(h[1])
    assert not sum((gi[i][j] * h[i][j] for i in ix for j in ix))
    c1 = Christoffel1(h, m)
    R1 = lin_ric(c1, m)
    if any((any(row) for row in R1)):
        print('bad', [(i, j) for i in ix for j in ix if R1[i][j]], next((q for row in R1 for q in row if q)))
        raise AssertionError('linear Ricci')
    return c1
