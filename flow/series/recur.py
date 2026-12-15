"""Exact indicial inverses and the vacuum expansion."""

from orbit import *


@lru_cache(None)
def harmonics(l, h):
    h = abs(h)
    n = l - h
    assert n >= 0
    a = [Q(0)] * (n + 3)
    a[n] = Q(1)
    for j in range(n - 2, -1, -2):
        a[j] = -a[j + 2] * (j + 1) * (j + 2) / ((n - j) * (n + j + 2 * h + 1))
    return sum((Y**j * x for j, x in enumerate(a) if x), ctx.constant(0))


def H(l, m):
    return F(harmonics(l, abs(m)), abs(m))


def decode(p, m):
    if not p:
        return {}
    assert (p.b - m) % 2 == 0
    b = (p.b - abs(m)) // 2
    v = p.p
    if b < 0:
        v, x = divmod(v, sp(-b))
        assert not x, (str(p)[:130], p.b, m, str(x)[:180])
    else:
        v = v * sp(b)
    coeffs = {}
    for (z0, j, a, k), r in v.terms():
        J = int(j)
        coeffs.setdefault(J, {})[int(z0), 0, int(a), int(k)] = r
    out = {}
    if not coeffs:
        return out
    poly = [ctx.from_dict(coeffs.get(j, {})) for j in range(max(coeffs) + 1)]
    for j in range(len(poly) - 1, -1, -1):
        if not poly[j]:
            continue
        l = abs(m) + j
        coef = poly[j]
        out[l] = F(coef)
        for (_, w0, _, _), c0 in harmonics(l, abs(m)).terms():
            poly[int(w0)] -= c0 * coef
    assert not any(poly)
    return out


def solve_metric(r, k, m):
    # Solve I h = r. The leading orbit metric operator has no free harmonics.
    assert abs(m) >= 1
    rr = decode(r[0][0], m)
    v = decode((s * r[0][1]).dy() - m * r[0][2] / s, m)
    t0 = decode(r[0][2].dy() - m * r[0][1], m)
    tr0 = decode(s * r[1][1] - r[2][2] / s, m)
    h = K = g = zero
    for l in set(rr) | set(v) | set(t0) | set(tr0):
        lam = l * (l + 1)
        # V is twice the coefficient of the gradient. P the axial.
        V = -2 * v.get(l, zero) / lam
        if l == 1:
            h += H(l, m) * V
            for test in (
                rr.get(l, zero) - (k + 1) * V - V.dL(),
                t0.get(l, zero),
                tr0.get(l, zero) - (k + 3) * V - V.dL(),
            ):
                assert not test, (k, m, "obstruction", test)
            continue
        P = -2 * t0.get(l, zero) / (lam * (lam - 2))
        H0 = 2 * (rr.get(l, zero) - (k + 1) * V - V.dL()) / (lam - 2)
        if k == 0:
            K0 = (tr0.get(l, zero) - Q(4 + lam, 2) * H0 - H0.dL()) / (lam - 2)
            K0 += 3 * K0.dL() / (lam - 2)
        else:
            K0 = (H0 - V) / k
            K0 -= K0.dL() / k
        Y0 = H(l, m)
        h += Y0 * H0
        K += Y0 * K0
        g += Y0 * P
    J = m * g / s
    J2 = g.dy() * s
    return [
        [h.norm(), J.norm(), J2.norm()],
        [J.norm(), (K / s).norm(), zero],
        [J2.norm(), zero, (-K * s).norm()],
    ]


def solve_q(src, k, m, free):
    a = decode(src, m)
    q = zero
    info = {}
    for l in sorted(set(a) | set(free)):
        right = a.get(l, zero)
        v = k * (k + 1) - l * (l + 1)
        if v == 0:
            assert not right.dL(), (l, m, k, str(right))
            h = free.get(l, zero) + right * L / (2 * k + 1)
            info[l] = h
        else:
            assert l not in free
            h = right / v
            h -= h.dL() * (2 * k + 1) / v
        q += h * H(l, m)
    return q.norm(), info


def at(field, n):
    return sym(lambda i, j: field[0][i][j].at(n)), field[1].at(n), field[2].at(n)


def calculate(src, d, m, init=None, report=False, extra=True):
    value = blank()
    res = src
    data = {}
    for n in range(D + 1):
        k = d - n
        b = (init or {}).get(n, ({}, {}))
        h0, p0, q0 = times(at(res, n), -1)
        h = solve_metric(h0, k, m)
        Q1, i = solve_q(p0, k, m, b[0])
        Q2, j = solve_q(q0, k, m, b[1])
        if i or j:
            data[k] = i, j
            if report:
                print("resonances", k, data[k], flush=True)
        row = times((h, Q1, Q2), z**n)
        value = plus(value, row)
        if not (Q1 or Q2 or any(any(r) for r in h)):
            continue
        res = plus(res, eq(row, d, m))
        if extra:
            check(at(res, n), (d, m, k, "jet"))
    check(res, (d, m, "complete"))
    return value, data


class Orbit:
    def __init__(self, amps):  # amplitudes=(l,m,branch), two polarizations per field
        self.amps = amps
        self.n = len(amps)
        self.all = (1 << self.n) - 1
        self.powers = []
        self.ms = []
        self.hist = dict(bg)
        self.data = {}
        self.fields = {}
        self.start = time.time()
        for j in range(self.all + 1):
            self.powers.append(
                sum((l if r.isupper() else -l - 1) for i, (l, w, r) in enumerate(amps) if j & (1 << i))
            )
            self.ms.append(sum(w for i, (l, w, r) in enumerate(amps) if j & (1 << i)))
