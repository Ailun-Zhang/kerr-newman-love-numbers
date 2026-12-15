"""Ingoing Kerr metric, null tetrad, and on-shell angular derivatives."""
from jets import *
from itertools import product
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


def gamma_lower(h, m):
    return [mat(lambda i, j: (deriv(h[k][j], i, m) + deriv(h[i][k], j, m) - deriv(h[i][j], k, m)) / 2) for k in ix]


def raise_index(up, l):
    return [compact(mat(lambda i, j: sum((up[k][p] * l[p][i][j] for p in ix)))) for k in ix]
gb = raise_index(gi, gamma_lower(g, 0))
lams = list(map(F, ZZ[:3]))
ms = list(map(F, ZZ[3:5]))
ms.append(-ms[0] - ms[1])
A0 = list(map(F, ZZ[5:8]))
B0 = list(map(F, ZZ[8:]))
ev = [[H * si, Dlt * si / 2, Z, u * si], [Z, -O, Z, Z], K(1, 0).b_up, K(-1, 0).b_up]
el = mat(lambda i, j: sum((g[j][k] * ev[i][k] for k in ix)).norm())
E = mat(lambda i, j: sum((el[i][k] * ev[j][k] for k in ix)).norm())
rev = (1, 0, 3, 2)
up = (O, O, -O / 2, -O / 2)
assert not any((E[i][j] * up[i] - int(j == rev[i]) for i in ix for j in ix))


def make_connection():
    vv = []
    for j in ix:
        line = []
        for k in ix:
            v = [sum((ev[j][a] * (deriv(ev[k][l], a, 0) + sum((gb[l][a][b] * ev[k][b] for b in ix))) for a in ix)).norm() for l in ix]
            line.append([(up[i] * sum((el[rev[i]][l] * v[l] for l in ix))).norm() for i in ix])
        vv.append(line)
    for a in ix:
        for b in ix:
            for c in ix:
                assert not vv[a][b][rev[c]] / up[c] + vv[a][c][rev[b]] / up[b]
    return vv
conn = make_connection()


def dy(f, i):
    if not f:
        return Z
    zz = F(f.p.derivative(11 + i), f.a, f.b, f.c)
    return (f.dy() + zz * (ms[i] ** 2 / s - lams[i]) + (f - zz * B0[i]) * B0[i] / s).norm()


def frame_h(i, eps):
    z = r - eps * u * y
    w = r + eps * u * y

    def op(p, k, d):
        return (-t * dy(p, i) + (k * y + d * eps * ms[i]) * p / t).norm()
    g0 = op(op(O, 0, -1), -1, -1)
    g1 = op(g0, 2, 1)
    g2 = op(g1, 1, 1)
    assert not g2 - lams[i] * (lams[i] - 2)
    a = A0[i]
    h = mat(lambda i, j: Z)
    b = 3 if eps == 1 else 2
    h[0][0] = ((g2 - 2 * eps * u * t * g1 / z) / w ** 2).norm()
    h[b][b] = (4 * z * z * (a * a - 2 * a / z) * g0 / w ** 2).norm()
    h[0][b] = h[b][0] = (-2 * z * ((a - 1 / z - 1 / w) * g1 - eps * u * t * g0 * a * (1 / z - 1 / w)) / w ** 2).norm()
    return h


def leg(i, eps):
    h = frame_h(i, eps)

    def cov(a, b, c):
        p = h[b][c]
        return (ev[a][1] * (p.dr() + A0[i] * p) + ev[a][2] * dy(p, i) + ev[a][3] * p * ms[i] - sum((conn[a][b][j] * h[j][c] + conn[a][c][j] * h[b][j] for j in ix))).norm()
    dh = [mat(lambda b, c: cov(a, b, c)) for a in ix]
    ch = [mat(lambda a, b: (up[j] * (dh[a][rev[j]][b] + dh[b][rev[j]][a] - dh[rev[j]][a][b]) / 2).norm()) for j in ix]
    for k in ix:
        assert not sum((ch[j][j][k] for j in ix))
    mix = mat(lambda a, b: up[a] * h[rev[a]][b])
    high = mat(lambda a, b: up[a] * up[b] * h[rev[a]][rev[b]])
    grad = [mat(lambda a, b: (up[a] * up[b] * dh[j][rev[a]][rev[b]]).norm()) for j in ix]
    div = [sum((grad[j][a][j] for j in ix)).norm() for a in ix]
    return (mix, high, grad, div, ch)


def compute(sigs):
    mx, _, __, ___, cx = leg(0, sigs[0])
    my, _, __, ___, cy = leg(1, sigs[1])
    _, h, dh, div, _ = leg(2, sigs[2])
    tot = Z
    for k in ix:
        t1 = compact(mat(lambda a, b: sum((mx[k][p] * cy[p][a][b] + my[k][p] * cx[p][a][b] for p in ix))))
        part = sum((dh[k][a][b] * t1[a][b] for a in ix for b in ix))
        part -= sum((div[a] * t1[a][k] for a in ix))
        cross = Z
        for i in ix:
            for j in ix:
                if h[i][j]:
                    cc = sum((cx[k][j][p] * cy[p][i][k] for p in ix)).norm()
                    cross += cc * h[i][j]
        tot = (tot + part.norm() - 2 * cross.norm()).norm()
    return (Sig * tot).norm()
