"""Proof of the exact local radial gravitational flux identity.
Variables in Q[r,u,y,a,b,m]. Ordered by two angular then two radial bits.
Use polynomial substitution without numerical or fitted conditions.
"""
from gravity_current import raw, BASE
import flint as f, json, itertools
from collections import defaultdict
f.ctx.threads = 1
C = f.fmpq_mpoly_ctx.get(['r', 'u', 'y', 'a', 'b', 'm'])
r, u, y, a, b, m = C.gens()
S = 1 - y * y
Sig = r * r - u * u * y * y
D = r * r - 2 * r - u * u
dp = 2 * (r - 1)
zero = C.constant(0)
one = C.constant(1)


def radial(L, p):
    V = [[one, zero], [zero, one]]
    for k in range(3):
        lo, hi = (V[-2], V[-1])
        V.append([(L - 2 - k * (k - 3)) * x * (D if k else one) - ((k - 1) * dp + 2 * p) * z for x, z in zip(lo, hi)])
    return V


def project():
    data = raw(1, -1)
    assert (data.a, data.b, data.c) == (-2, -2, -4)
    terms = defaultdict(dict)
    for key, v in data.p.terms():
        i, j, k, h, l, c, p, n, di, dj, dk, ha, hb, hc = map(int, key)
        assert not c and (not n) and (not dk) and (not hc)
        terms[2 * ha + hb, di, dj][i, j, k, h, l, p] = v
    cols = [zero] * 16
    test = radial(a, -u * m)
    field = radial(b, u * m)
    for (ij, i, j), row in terms.items():
        val = C.from_dict(row)
        e = 4 - max(i - 1, 0) - max(j - 1, 0)
        for k, l in itertools.product(range(2), repeat=2):
            cols[4 * ij + 2 * k + l] += val * test[i][k] * field[j][l] * D ** e
    for k, v in enumerate(cols):
        w, rem = divmod(v, D ** 2)
        assert not rem
        cols[k] = w
    # Remove the diagonal target 2 a(a−2) H_test H_field W(P_test,P_field^(4)).
    for k, l in itertools.product(range(2), repeat=2):
        w = (b - 2) * field[3][l] if not k else -field[4][l]
        cols[2 * k + l] -= 2 * a * (a - 2) * S ** 2 * Sig ** 2 * w
    return cols


def stored():
    return [C.from_dict({tuple(idx): f.fmpq(v) for idx, v in row}) for row in json.loads((BASE / 'data' / 'angular_flux.json').read_text(encoding='utf-8'))]


def derivative(F):
    out = [zero] * 16
    for k, v in enumerate(F):
        out[k] += S * Sig * v.derivative(2) - (S * Sig).derivative(2) * v
        out[k ^ 8] += Sig * (m * m - a * S if k & 8 else one) * v
        out[k ^ 4] += Sig * (m * m - b * S if k & 4 else one) * v
    return out


def test():
    F = stored()
    assert len(F) == 16
    rhs = project()
    lhs = derivative(F)
    assert lhs == rhs, [(k, len(x - y)) for k, (x, y) in enumerate(zip(lhs, rhs)) if x != y]
    print('PASS all 16 angular primitive equations. Terms', sum((len(p0) for p0 in F)))
    assert not raw(1, 1)
    count = 0
    for mv, ep in itertools.product((-1, 0, 1), (-1, 1)):
        h = abs(mv)

        def vals(L):
            H = one if h else one + (y - ep) * L / (2 * ep)
            return (H, S * H.derivative(2) - h * y * H)
        for ij in range(4):
            w = sum((x * z * F[4 * k + ij] for k, (x, z) in enumerate(itertools.product(vals(a), vals(b)))))
            check = w.subs({'m': mv}) % (y - ep) ** (2 - h)
            assert not check, (mv, ep, ij, check)
            count += 1
    print('PASS all', count, 'endpoint conditions and equal-chirality zero.')
if __name__ == '__main__':
    test()
