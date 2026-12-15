"""Compact mixed vertex using the same metric sign as the gravity calculation."""
from null_frame import *
import itertools


def em(i, sign):
    """Raw stationary Maxwell potential followed by its exterior derivative."""
    radial = A0[i]
    ang = B0[i] - sign * ms[i]
    av = -(lams[i] + sign * u * ang * radial) / (r - sign * u * y)
    ay = -ang * ((r + sign * u * y) * radial - 1) / s
    potential = (av, Z, ay, u * s * av - sign * s * ay)

    def der(j, f):
        if j == 0:
            return Z
        if j == 1:
            return f.dr() + f * radial
        if j == 2:
            return dy(f, i)
        return ms[i] * f
    return compact(mat(lambda h, k: der(h, potential[k]) - der(k, potential[h])))


def metric_contravariant(i, sign):
    h = frame_h(i, sign)
    return compact(mat(lambda a, b: sum((ev[k][a] * ev[l][b] * up[k] * up[l] * h[rev[k]][rev[l]] for k, l in product(ix, repeat=2)))))


def density(grav, sign1, sign2):
    h = metric_contravariant(0, grav)
    f, g = (em(1, sign1), em(2, sign2))
    left = compact(mul(mul(h, f), gi))
    return (4 * Sig * sum((left[i][j] * g[j][i] for i, j in product(ix, repeat=2)))).norm()


def compact_density():
    a, b, c = lams
    m, n, p = ms
    jg, jp, jq = B0
    z, w = (r - u * y, r + u * y)
    A, B, Bp, C2 = (m - jg, n - jp, n + jp, -p - jq)
    G = 2 * (m - y) * A - a * s
    dU, dP, dQ = A0
    first = -4 * r * (a - 2) * s * A + (2 * (a - 2) * z * w * s * A + 4 * u * u * y * s * G) * dU
    second = b - (u * B + b * z) * dP
    rest = s * (a - 2) * z * z * B * (a * w - 2 * u * A) * dP ** 2 + b * z * z * G * Bp * (w * dU ** 2 - 2 * dU)
    return (8 * C2 * dQ ** 2 * (first * second + rest) / (s ** 2 * z ** 3)).norm()


def self_dual(i, sign):
    """Clear Delta and impose the Maxwell radial equation before testing duality."""
    field = em(i, sign)
    raised = compact(mul(mul(gi, field), gi))
    for a, b in itertools.combinations(ix, 2):
        c, d = [j for j in ix if j not in (a, b)]
        sign0 = (-1) ** (a + b - 1)
        diff = (Sig * sign0 * raised[c][d] - sign * field[a][b]).norm()
        table = [dict() for _ in range(3)]
        for exps, val in diff.p.terms():
            idx = list(map(int, exps))
            power = idx[8 + i]
            idx[8 + i] = 0
            table[power][tuple(idx)] = val
        c0, c1, c2 = [F(C.from_dict(row)) for row in table]
        assert not Dlt * c0 + lams[i] * c2
        assert not Dlt * c1 - 2 * u * ms[i] * c2


def check_mixed():
    for i, e in product((1, 2), (1, -1)):
        self_dual(i, e)
    raw = density(-1, 1, -1)
    assert not raw - compact_density()
    assert (raw.a, raw.b, raw.c) == (-3, 0, -4)
    for eg, e1 in product((1, -1), repeat=2):
        # Equatorial reflection and interchange of the two Maxwell fields.
        p = list(C.gens())
        refl = eg == 1
        if refl:
            for k in (2, 11, 12, 13):
                p[k] = -p[k]
        if e1 == eg:
            for j, k in ((4, 5), (9, 10), (12, 13)):
                p[j], p[k] = (p[k], p[j])
            p[7] = -p[6] - p[7]
        trans = F(raw.p.compose(*p), raw.b if refl else raw.a, raw.a if refl else raw.b, raw.c)
        assert not trans - density(eg, e1, -e1)
    return raw
