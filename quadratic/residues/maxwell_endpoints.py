"""Complete primitive including all moving-pole boundary terms, lower |m| proof.
Use 32 u^6 y^5 D² Delta(uy)^4 as common multiplier, Δ(uy)=u δ.
Only n=3 terms can contribute. Work in exact Q[λa,λb,m,u,y].
"""
from maxwell_certificate import *
Delta = Uu * delta
Dp = 2 * Uu * Yy - 2


def partials(kind):
    # A2=16 u^4 y^4 D c_2, A3=16 u^4 y^4 D c_3.
    two = defaultdict(zero)
    three = defaultdict(zero)
    for a, b, i, j, n, k, row in data[kind]:
        if n <= 1:
            continue
        assert n == 3 and k >= -1
        pieces = defaultdict(dict)
        for (r0, h, y0, l1, l2, m), v in row:
            pieces[r0][l1, l2, m, h, y0] = Q(v)
        for r0, coef in pieces.items():
            # 2 u y N_r−3N and 2u y N at r=u y
            val = (Uu * Yy) ** r0 * R.from_dict(coef) * d ** (k + 1)
            two[a, b, i, j] += (2 * r0 - 3) * val
            three[a, b, i, j] += 2 * Uu * Yy * val
    return (two, three)


def radrows(gravsign, sign):
    lam = La if sign == 1 else Lb
    mu = sign * Uu * Mm
    if gravsign:
        return [[(2 * mu - Dp) * Delta ** 2, Delta ** 3], [(lam - 2) * Delta ** 2, Z0], [Z0, (lam - 2) * Delta ** 2], [(lam - 2) * lam * Delta, -2 * mu * (lam - 2) * Delta]]
    return [[Delta ** 2, Z0], [Z0, Delta ** 2], [lam * Delta, -2 * mu * Delta], [-(Dp + 2 * mu) * lam, lam * Delta + (Dp + 2 * mu) * 2 * mu]]


def composite(kind):
    cross = not kind.startswith('direct')
    fact = Uu if cross else one
    v0 = radrows(cross, 1)
    w0 = radrows(False, -1)
    a2, a3 = partials(kind)
    d3 = defaultdict(zero)
    for key, p in a3.items():
        a, b, i, j = key
        d3[key] += Yy * d * p.derivative(4) - (4 * d - 2 * Yy ** 2) * p
        d3[1 - a, b, i, j] += Yy * (Mm ** 2 - La * d if a else one) * p
        d3[a, 1 - b, i, j] += Yy * (Mm ** 2 - Lb * d if b else one) * p
    out = {key: 32 * Uu ** 6 * Yy ** 5 * d ** (0 if cross else 1) * Delta ** 4 * v for key, v in form(kind).items()}
    for a, b, i, j in set(a2) | set(a3) | set(d3):
        p = fact * (2 * Uu * Yy * d * a2[a, b, i, j] - d3[a, b, i, j])
        q = fact * Uu * Yy * d * a3[a, b, i, j]
        for v, w in indexes(2):
            out[a, b, v, w] += p * v0[i][v] * w0[j][w] + q * (v0[i + 1][v] * w0[j][w] + v0[i][v] * w0[j + 1][w])
    return out


def ang(ht, lam, eps):
    # D^{-h/2} H regular at y=eps. Normalize its value to one.
    p = one
    c0 = one
    for j in range(2 - ht):
        c0 = c0 * (lam - (ht + j) * (ht + j + 1)) / (2 * eps * (ht + j + 1) * (j + 1))
        p += c0 * (Yy - eps) ** (j + 1)
    return (p, d * p.derivative(4) - ht * Yy * p)


def check():
    failures = 0
    for kind in data:
        out = composite(kind)
        assert all((not divmod(v, Yy ** 5)[1] for v in out.values()))
        counts = 0
        for m in (-2, -1, 0, 1, 2):
            h = abs(m)
            for eps in (-1, 1):
                H = ang(h, La, eps)
                K = ang(h, Lb, eps)
                for i, j in indexes(2):
                    z = sum((H[a] * K[b] * out[a, b, i, j] for a, b in indexes(2)), Z0)
                    z = z.subs({'mm': m})
                    for k in range(3 - h):
                        v = z.subs({'yy': eps})
                        if v:
                            print('FAIL', kind, m, eps, i, j, k, len(v), str(v)[:60])
                            failures += 1
                        z = z.derivative(4)
                        counts += 1
        assert counts == 72
    assert failures == 0
