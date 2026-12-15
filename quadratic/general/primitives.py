"""Table-free three-product primitives and their radial residue reductions.
The ring is Q[u,y,a,b,c,m,n], where a,b,c denote angular eigenvalues.
A component uses the lexicographic order of three angular, then three radial bits.
"""
import itertools, math
from collections import defaultdict
import flint as ft
ft.ctx.threads = 1
Q = ft.fmpq
C = ft.fmpq_mpoly_ctx.get(['u', 'y', 'a', 'b', 'c', 'm', 'n'])
u, y, a, b, c, m, n = C.gens()
zero = C.constant(0)
one = C.constant(1)
S = 1 - y * y
D = -u * u * S - 2 * u * y
dp = 2 * u * y - 2
delta = -u * S - 2 * y
lamb = (a, b, c)
mu = (m, n, -m - n)


def z64():
    return [zero] * 64
delta_plus = -u * S - 2 * y
delta_minus = -u * S + 2 * y


def derivative(F, sign, spins, power):
    """Numerator of d_y(F^T V / (S delta^power)) at r=sign*u*y."""
    de = -u * S - 2 * sign * y
    horizon = u * de
    dp0 = 2 * sign * u * y - 2
    out = z64()
    for i, v in enumerate(F):
        out[i] += S * de * v.derivative(1) + (2 * y * de - power * S * de.derivative(1)) * v
        for k in range(6):
            bit = 1 << 5 - k
            ax = k % 3
            if k < 3:
                out[i ^ bit] += de * (mu[ax] ** 2 - lamb[ax] * S if i & bit else one) * v
            else:
                tag = spins[ax]
                out[i ^ bit] += sign * S * (lamb[ax] - tag * (tag - 1) if i & bit else horizon) * v
                if i & bit:
                    out[i] -= sign * S * ((1 - tag) * dp0 + 2 * u * mu[ax]) * v
    return out


def gravity_formula():
    """Coefficients of the compact Einstein primitive in (U1,U2,U3'') radial pairs."""
    delta = delta_minus
    D = u * delta

    def incoming(L, az):
        X = [(L - 2) * (L * y + az), zero, L - 2, zero]
        G0 = 2 * (y + az) * az - L * S
        L0 = [-(L - 2) * az, u * G0, -(L - 2), 2 * u * (y + az)]
        return (L0, X)
    L1, X1 = incoming(a, m)
    L2, X2 = incoming(b, n)
    p = -m - n
    C3 = [-p, one]
    G3 = [-2 * p * (y - p) - c * S, 2 * (y - p)]
    # Output pair is (U3'',U3'''). D U3'''' = c U3'' + 2[1+u(y-p)] U3'''.
    Q4 = [c, 2 * (1 + u * (y - p))]
    F = z64()
    for i, j, k in itertools.product(range(4), repeat=3):
        h = k // 2
        d = k % 2
        # tabulate numerator after multiplication by u S δ² = S δ D
        code = 32 * (i // 2) + 16 * (j // 2) + 8 * h + 4 * (i % 2) + 2 * (j % 2) + d
        F[code] = 2 * ((c - 2) * L1[i] * L2[j] * (C3[h] * delta * Q4[d] - G3[h] * D * d) + 2 * G3[h] * (X1[i] * L2[j] + L1[i] * X2[j]) * Q4[d])
    return F


def maxwell_formula():
    """Coefficients of the compact matter primitive in (U,P,Q') radial pairs."""
    delta = delta_plus
    # Coordinate pair order on each leg: H P, H P', J P, J P'.
    # For the third leg, P is replaced by its radial derivative.
    A = [m, -one]
    B = [n, -one]
    Cp = [m + n, -one]
    Bb = [n, one]
    W = [a * y - m, one]
    G = [-a * S + 2 * (m - y) * m, -2 * (m - y)]

    def ind(i, j, k):
        return i // 2 * 32 + j // 2 * 16 + k // 2 * 8 + i % 2 * 4 + j % 2 * 2 + k % 2
    Lg = [(a - 2) * A[0], -u * G[0], (a - 2) * A[1], -u * G[1]]
    Le = [b, -u * B[0], zero, -u * B[1]]
    L2 = [Cp[0], -delta, Cp[1], zero]
    v = [zero] * 64
    for i, j, k in itertools.product(range(4), repeat=3):
        v[ind(i, j, k)] = 8 * (c * S * Lg[i] * Le[j] * L2[k] - 2 * [zero, Cp[0], zero, Cp[1]][k] * (S * (a - 2) * [W[0], zero, W[1], zero][i] * Le[j] + y * b * [Bb[0], zero, Bb[1], zero][j] * Lg[i]))
    return v


def gg_leg(i):
    hs = (2, 2, 0)
    D = u * delta_minus
    dp = -2 * u * y - 2
    tag = hs[i]
    p = u * mu[i]
    L = lamb[i]
    if i == 2:
        v = [None, ([2 * p, D], 0), ([L, zero], 0), ([zero, L], 0)]
    else:
        v = [([one, zero], 0), ([zero, one], 0)]
    while len(v) <= 9:
        k = len(v) - 2
        (v0, e0), (v1, e1) = v[-2:]
        fact = L - 2 - k * (k - 3)
        v.append(([fact * D ** (e1 - e0) * f - ((k - 1) * dp + 2 * p) * g for f, g in zip(v0, v1)], e1 + 1))
    return v


def gg_residue(data):
    D = u * delta_minus
    # At r=−uy + z, decompose the coefficient of z^q in P33 without differentiating radial tags.
    terms = defaultdict(lambda: defaultdict(int))
    for (rv, iu, iy, ia, ib, ic, im, inn, di, dj, dk, ha, hb, hc), val in data:
        assert not dk and (not hc)
        for q in range(rv + 1):
            terms[di, dj, 2 * ha + hb, q][iu + rv - q, iy + rv - q, ia, ib, ic, im, inn] += Q(val) * math.comb(rv, q) * (-1) ** (rv - q)
    dmap = defaultdict(lambda: zero)
    for (i, j, off, q), row in terms.items():
        coeff = C.from_dict(row)
        if not coeff:
            continue
        for k in (0, 1, 3, 4, 5):
            target = 5 - k - q
            for di in range(target + 1):
                dj = target - di
                dmap[i + di, j + dj, k + 1, off] += coeff * Q(k - 2, math.factorial(k) * math.factorial(di) * math.factorial(dj))
    rad0, rad1, rad2 = (gg_leg(i) for i in range(3))
    common = 8
    accum = defaultdict(lambda: zero)
    # Sum equal first-two derivative slices before applying the third radial leg.
    for (i, j, k, q), val in dmap.items():
        if not val:
            continue
        x, y0, z = (rad0[i], rad1[j], rad2[k])
        power = common - x[1] - y0[1] - z[1]
        assert power >= 0
        w = val * D ** power
        for idx, idy in itertools.product(range(2), repeat=2):
            poly = x[0][idx] * y0[0][idy]
            if poly:
                accum[k, q, idx, idy] += w * poly
    reduced = defaultdict(lambda: zero)
    for (k, q, idx, idy), p in accum.items():
        for idz in range(2):
            reduced[q, 4 * idx + 2 * idy + idz] += p * rad2[k][0][idz]
    result = z64()
    p = -m - n
    G3 = (2 * p * (p - y) - c * S, 2 * (y - p))
    # Physical common denominator c D^8 S².
    # Strip c u² D^5 to recover the numerator over u S² δ³.
    for (q, bits), poly in reduced.items():
        co, rem = divmod(poly, c * u ** 2 * D ** 5)
        assert not rem, (q, bits, len(rem))
        for idx, v in enumerate(G3):
            result[16 * q + 8 * idx + bits] = co * v
    return result


def ge_legs():
    D = u * delta_plus
    dp = 2 * u * y - 2
    legs = []
    for i, spin in enumerate((2, 1, 0)):
        L = lamb[i]
        p = u * mu[i]
        pairs = [([one, zero], 0), ([zero, one], 0)] if i != 2 else [None, ([one, zero], 0), ([zero, one], 0)]
        while len(pairs) < 5:
            d = len(pairs) - 2
            h = (2, 1, 1)[i]
            low, lo = pairs[-2]
            high, hi = pairs[-1]
            aa = L - h * (h - 1) - d * (d + 1 - 2 * h)
            bb = (d + 1 - h) * dp + 2 * p
            pairs.append(([aa * D ** (hi - lo) * x - bb * y0 for x, y0 in zip(low, high)], hi + 1))
        legs.append(pairs)
    return legs


def ge_residue(data):
    # [z^2] of the numerator, z=r-u y. Clear S^2 D^6 before polynomial division.
    D = u * delta_plus
    rad = ge_legs()
    col = z64()
    for (rv, iu, iy, ia, ib, ic, im, inn, i, j, k, ha, hb, hc), v in data:
        assert k == 2
        off = 32 * ha + 16 * hb + 8 * hc
        for q in range(min(rv, 2) + 1):
            idx = (iu + rv - q, iy + rv - q, ia, ib, ic, im, inn)
            val = C.from_dict({idx: Q(v) * math.comb(rv, q)})
            for h0 in range(3 - q):
                for h1 in range(3 - q - h0):
                    h2 = 2 - q - h0 - h1
                    x0, dx = rad[0][i + h0]
                    x1, dy = rad[1][j + h1]
                    x2, dz = rad[2][k + h2]
                    f = val * D ** (6 - dx - dy - dz) / (math.factorial(h0) * math.factorial(h1) * math.factorial(h2))
                    for h, t, l in itertools.product(range(2), repeat=3):
                        col[off + 4 * h + 2 * t + l] += f * x0[h] * x1[t] * x2[l]
    out = []
    for v in col:
        w, rem = divmod(v, u ** 6 * delta_plus ** 4)
        assert not rem
        out.append(w)
    return out


def endpoints(vec):
    tests = 0
    for m0, n0 in itertools.product((-1, 0, 1), repeat=2):
        ms = [m0, n0, -m0 - n0]
        hs = list(map(abs, ms))
        H0 = sum(hs) // 2
        if H0 > 1:
            continue
        for ep in (1, -1):

            def leg(h, L):
                H = one if H0 else one + (y - ep) * L * Q(1, 2 * ep)
                return (H, S * H.derivative(1) - h * y * H)
            vals = [leg(q, g) for q, g in zip(hs, lamb)]
            for j in range(8):
                z = sum((math.prod(v) * vec[8 * i + j] for i, v in enumerate(itertools.product(*vals))), zero)
                w = z.subs({'m': m0, 'n': n0})
                assert not w % (y - ep) ** (2 - H0), (ep, ms, j, w)
                tests += 1
    assert tests == 112


def verify_all(record):
    assert set(record) == {'gravity', 'maxwell'}
    gg, ge = (record['gravity'], record['maxwell'])
    assert gg['powers'] == [1, -8, -2] and ge['powers'] == [-3, 0, -4]
    assert len(gg['terms']) == 3291 and len(ge['terms']) == 949
    F = gravity_formula()
    assert derivative(F, -1, (2, 2, 0), 2) == gg_residue(gg['terms'])
    endpoints(F)
    print('GGG passed. 64 identities and 112 endpoint tests.')
    F = maxwell_formula()
    assert derivative(F, 1, (2, 1, 0), 1) == ge_residue(ge['terms'])
    endpoints(F)
    print('GEE passed. 64 identities and 112 endpoint tests.')
