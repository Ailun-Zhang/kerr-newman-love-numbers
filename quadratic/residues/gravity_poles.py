"""Off-diagonal spherical harmonic tag m is kept independent of L."""
from gravity_density import *
import math
delta = U * (Y * Y - 1) - 2 * Y


def load(path, parity):
    data = json.loads(path.read_text(encoding='utf8'))
    rows = []
    for i, j, g, a, b, k, vals in data:
        n = max(-a, -b)
        p = C.from_dict({tuple(ix): fmpq(v) for ix, v in vals}) * A ** (a + n) * B ** (b + n)
        pol = C.from_dict({tuple(i0): v for i0, v in p.terms() if (int(i0[2]) + g // 2 + g % 2 - parity) % 2 == 0})
        if pol:
            rows.append((i, j, g, n, k, pol))
    return rows


def atpole(p):
    terms = {}
    for (a, b, c, d, e, m), v in p.terms():
        key = (0, int(a + b), int(a + c), int(d), int(e), int(m))
        terms[key] = terms.get(key, 0) + v
    return C.from_dict(terms)


def da(h):
    a = MW ** 2 - LA * S
    b = MW ** 2 - LB * S
    return [b * h[1] + a * h[2], h[0] + a * h[3], h[0] + b * h[3], h[1] + h[2]]


def transfer(path, parity):
    # Collate equal (i,j,n) using the min S exponent. On each moving pole integration
    # by parts, H,J must be differentiated prior to setting r=u y.
    raw = load(path, parity)
    tab = {}
    for i, j, n in sorted({(i, j, n) for i, j, b, n, k, p in raw}):
        vals = {b: (k, p) for ii, jj, b, nn, k, p in raw if (ii, jj, nn) == (i, j, n)}
        k = min((e for e, v in vals.values()))
        h = [C.constant(0)] * 4
        for b, (e, p) in vals.items():
            h[b] = p * S ** (e - k)
        for d in range(n - 1):
            h = [(R + U * Y) * (S * w.derivative(2) - 2 * Y * (k - d) * w + v) - U * S * (n + d) * w for w, v in zip(h, da(h))]
        for b, w in enumerate(h):
            p = atpole(w) * fmpq((-1) ** (n - 1), math.factorial(n - 1) * 2 ** (2 * n - 1))
            if not p:
                continue
            cu = min((int(x[1]) for x in p.monoms()))
            cy = min((int(x[2]) for x in p.monoms()))
            p = p // (U ** cu * Y ** cy)
            e = k - n + 1
            while p and (not p % S):
                e += 1
                p = p // S
            tab[i, j, b] = (p, e, cu + 2 - 3 * n, cy + 1 - 2 * n)
    return tab


def angular_matrix(path, parity):
    """Lower the gravitational radial function U to P=U'. Columns act on P and dP/dr."""
    delta = U * (Y ** 2 - 1) - 2 * Y
    dp = 2 * (U * Y - 1)
    den = U * delta

    # P=U', W=P', d=W'. U=(den W + (2 mu−Δ')P)/(l−1)/(l+2)
    def leg(mu, ll):
        return [[(2 * mu - dp) * den, den ** 2], [(ll - 2) * den, 0], [0, (ll - 2) * den], [(ll - 2) * ll, -(ll - 2) * 2 * mu]]
    A = leg(U * MW, LA)
    B = leg(-U * MW, LB)
    tab = transfer(path, parity)
    e = min((v[1] for v in tab.values()))
    a = min((v[2] for v in tab.values()))
    b = min((v[3] for v in tab.values()))
    coeff = [C.constant(0) for _ in range(16)]
    for (i, j, off), (p, g, h, k) in tab.items():
        z = p * S ** (g - e) * U ** (h - a) * Y ** (k - b)
        for k0 in range(4):
            coeff[off * 4 + k0] += z * A[i][k0 // 2] * B[j][k0 % 2]
    # factor common polynomial gcd
    gg = coeff[0]
    for v in coeff[1:]:
        gg = gg.gcd(v)
    gref = gg
    gl = 0
    while not gg % S:
        e += 1
        gg = gg // S
    while not gg % U:
        a += 1
        gg = gg // U
    while not gg % Y:
        b += 1
        gg = gg // Y
    while not gg % delta:
        gl += 1
        gg = gg // delta
    assert gg.degrees()[2] == 0, gg
    return ([v // gref for v in coeff], (e, a, b, gl, gg))
