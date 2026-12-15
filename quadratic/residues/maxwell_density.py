"""GEE action density, symbolic independent angular eigenvalues λ1,λ2 and signed ±m.
Radial derivatives remain off shell. The angular Legendre equation is imposed.
All entries are exact polynomials localized at r±u y and D=1−y².
"""
from maxwell_fields import *
import json, flint, itertools
flint.ctx.threads = 1
la, lb, m0 = (F(LA), F(LB), F(MM))


def angular_input(k):
    return (O, Z) if k == 0 else (Z, O)


def radial_input(i):
    return tuple((O if j == i else Z for j in range(3)))


def em(L, m, z, i, par=0):
    H, J = angular_input(z)
    P, P1, P2 = radial_input(i)
    A = [Z] * 4
    Ar = [Z] * 4
    Ay = [Z] * 4
    # Build values using coefficients of H,J. Differentiate the scalar components
    # explicitly, then add the angular transport terms H'=J/D, J'=(m²/D−λ)H.
    for sig in (1, -1):
        x = r - sig * u * y
        w = r + sig * u * y

        def pair(H1, J1):
            hs = J1 - sig * m * H1
            av = -(L * H1 * P + sig * u * hs * P1) / x
            avd = -(L * H1 * P1 + sig * u * hs * P2) / x - av / x
            ay = -hs * (w * P1 - P) / s
            ayd = -hs * w * P2 / s
            return ([av, Z, ay, u * s * av - sig * s * ay], [avd, Z, ayd, u * s * avd - sig * s * ayd])
        f0, d0 = pair(H, J)
        fy, _ = pair(J / s, (m * m / s - L) * H)
        for a in ix:
            wt = sig if par else 1
            A[a] += wt * f0[a]
            Ar[a] += wt * d0[a]
            Ay[a] += wt * (f0[a].dy() + fy[a])

    def d(a, b):
        return Z if not a else Ar[b] if a == 1 else Ay[b] if a == 2 else m * A[b]
    return compact(mat(lambda i, j: d(i, j) - d(j, i)))


def grav(L, m, z, i, par=0):
    H0, J = angular_input(z)
    P, P1, P2 = radial_input(i)
    N = [O, Z, Z, u * s]
    h = mat(lambda i, j: Z)
    for sig in (1, -1):
        x = r - sig * u * y
        w = r + sig * u * y
        b = [-sig * u, Z, Sig / s, sig * (r * r - u * u)]
        h0 = ((2 * m * (m + sig * y) - L * s) * H0 + 2 * (y + sig * m) * J) / s
        h1 = (L - 2) * (J + sig * m * H0) / t
        h2 = L * (L - 2) * H0
        nn = -P * (h2 - 2 * sig * u * t * h1 / x) / w ** 2
        bb = -s * (P2 - 2 * P1 / x) * h0 / w ** 2
        nb = -t * ((P1 - P / x - P / w) * h1 - sig * u * t * (1 / x - 1 / w) * h0 * P1) / w ** 2
        h = compact(mat(lambda a, b0: h[a][b0] + (sig if par else 1) * (nn * N[a] * N[b0] + bb * b[a] * b[b0] + nb * (N[a] * b[b0] + N[b0] * b[a]))))
    return compact(mul(mul(gi, h), gi))

@lru_cache(3)
def matrices(kind):
    pairs = list(itertools.product(range(2), range(3)))
    right = {ij: em(lb, -m0, *ij, par=kind.endswith('_Eb')) for ij in pairs}
    if kind.startswith('direct'):
        test = compact(mul(mul(gi, linear(0)), gi))
        left = {ij: compact(mul(mul(test, em(la, m0, *ij)), gi)) for ij in pairs}
    else:
        F0 = normalized(0, int(kind.startswith('nob')))
        left = {ij: compact(mul(mul(grav(la, m0, *ij, par=kind.endswith('_Gb')), F0), gi)) for ij in pairs}
    table = {}
    for (ang1, rad1), a in left.items():
        for (ang2, rad2), b in right.items():
            w = (-4 * Sig * sum((a[x][z] * b[z][x] for x in ix for z in ix))).norm()
            if not w:
                continue
            assert w.a == w.b and (not w.c % 2), (kind, ang1, rad1, ang2, rad2, w.a, w.b, w.c)
            table[ang1, ang2, rad1, rad2] = w
    return table


def generate():
    data = {}
    for kind in ('direct', 'raw', 'nob', 'direct_Eb', 'raw_Eb', 'nob_Eb', 'raw_Gb', 'nob_Gb'):
        out = []
        counts = {}
        for key, v in matrices(kind).items():
            arr = [[list(map(int, k)), str(v0)] for k, v0 in v.p.terms()]
            out.append([*key, -v.a, v.c // 2, arr])
            counts[-v.a, v.c // 2] = counts.get((-v.a, v.c // 2), 0) + 1
        data[kind] = out
        print('Maxwell density', kind, len(out), 'rows', flush=True)
    (BASE / 'density.json').write_text(json.dumps(data, separators=(',', ':')), encoding='utf8')
