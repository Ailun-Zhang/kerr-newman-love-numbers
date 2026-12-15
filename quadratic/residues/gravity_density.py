"""Gravity action for independent angular eigenvalues and opposite azimuths.
The plus-m probe is electric (helicity sum) or magnetic (helicity difference).
The minus-m test uses one helicity. Its two reflection parities span both outputs.
Keep two angular factors H=P_L^m and J=(1-y^2)H'. The angular equation
D J'=(m^2-L(L+1)D)H eliminates higher derivatives."""
from kerr import *
import json, itertools
from pathlib import Path
BASE = Path(__file__).resolve().parent


def angder(f, lam):
    a, b = f
    return ((a.dy() + b * (m * m / s - lam)).norm(), (b.dy() + a / s).norm())


def high(sign, j, magnetic):
    h = [mat(lambda i, j: Z) for k in range(2)]
    lam = F(LA if sign > 0 else LB)
    for e in (1, -1) if sign > 0 else (1,):
        z = r - e * u * y
        w = r + e * u * y
        p, dp, ddp = [O if k == j else Z for k in range(3)]
        N0 = [O, Z, Z, u * s]
        b = [-e * u, Z, Sig / s, e * H]

        def op(f0, k, i):
            return [(-t * g + (k * y + i * e * sign * m) * x / t).norm() for x, g in zip(f0, angder(f0, lam))]
        g0 = op(op((O, Z), 0, -1), -1, -1)
        g1 = op(g0, 2, 1)
        g2 = op(g1, 1, 1)
        assert not g2[1] and (not g2[0] - lam * (lam - 2))
        for h0 in range(2):
            nn = p * (g2[h0] - 2 * e * u * t * g1[h0] / z)
            bb = s * (ddp - 2 * dp / z) * g0[h0]
            nb = t * ((dp - p / z - p / w) * g1[h0] - e * u * t * g0[h0] * dp * (1 / z - 1 / w))
            h[h0] = compact(mat(lambda i, k: h[h0][i][k] + (e if magnetic and sign > 0 else 1) * (nn * N0[i] * N0[k] + bb * b[i] * b[k] + nb * (N0[i] * b[k] + b[i] * N0[k])) / w ** 2))
    return h


def mixed(sign, magnetic):
    lam = F(LA if sign > 0 else LB)
    raw = [high(sign, j, magnetic) for j in range(4)]
    out = {}
    for d, cols in enumerate(raw):
        for h0, h in enumerate(cols):
            mix = compact(mul(gi, h))
            assert not sum((mix[j][j] for j in ix))

            def pd(i, j, k):
                v = h[i][j]
                return Z if k == 0 else v.dr() + (raw[d - 1][h0][i][j] if d else Z) if k == 1 else angder((cols[0][i][j], cols[1][i][j]), lam)[h0] if k == 2 else v * m * sign
            l = [mat(lambda i, j: (pd(k, i, j) + pd(k, j, i) - pd(i, j, k)) / 2) for k in ix]
            q0 = raise_index(gi, l)
            p0 = raise_index(mix, gb)
            conn = [compact(mat(lambda i, j: a[i][j] - b[i][j])) for a, b in zip(q0, p0)]
            assert not any((sum((conn[k][k][i] for k in ix)) for i in ix))
            out[d, h0] = (mix, conn)
    return out


def anchor():
    # Contract with the on-shell m=0 quadrupole. Integrate both derivatives
    # on the second-order connection onto the test tensor.
    A = compact(mul(mul(gi, linear(0)), gi))
    nab = [compact(mat(lambda i, j: deriv(A[i][j], k, 0) + sum((gb[i][k][p] * A[p][j] + gb[j][k][p] * A[i][p] for p in ix)))) for k in ix]
    div = [sum((nab[j][i][j] for j in ix)).norm() for i in ix]
    return (A, nab, div)


def bilinear(anc, a, b):
    Mx, c = a
    My, d = b
    A, nab, div = anc
    aug = Z
    for k in ix:
        T = compact(mat(lambda i, j: sum((Mx[k][p] * d[p][i][j] + My[k][p] * c[p][i][j] for p in ix))))
        aug += sum((nab[k][i][j] * T[i][j] for i in ix for j in ix)) - sum((div[i] * T[i][k] for i in ix))
        aug -= 2 * sum((A[i][j] * c[k][j][p] * d[p][i][k] for i in ix for j in ix for p in ix))
    return (Sig * aug).norm()


def table(magnetic):
    a = anchor()
    P = mixed(1, magnetic)
    Q0 = mixed(-1, magnetic)
    out = {}
    for (i, b), (j, d) in itertools.product(P.keys(), Q0.keys()):
        k = (i, j, 2 * b + d)
        v = bilinear(a, P[i, b], Q0[j, d])
        if not v:
            continue
        out[k] = (out.get(k, Z) + v).norm()
    return out


def export(path, magnetic):
    d = table(magnetic)
    out = []
    for (i, j, b), z in d.items():
        if not z:
            continue
        assert z.c % 2 == 0 and z.a <= 0 and (z.b <= 0)
        out.append([i, j, b, z.a, z.b, z.c // 2, [[list(map(int, k)), str(a)] for k, a in z.p.terms()]])
    path.write_text(json.dumps(out, separators=(',', ':')), encoding='utf8')
    return len(out)
