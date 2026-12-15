"""Direct Einstein-Maxwell check of the axisymmetric frame for an applied solid harmonic."""

from higher import *
import math

J = D - 2 * LL - 1


def P(j):
    return Ylm(j, 0) * f.fmpq(math.comb(2 * j, j), 2**j)


def applied(l, n, tag):
    """External Cartesian data read in oblate coordinates. Imaginary unit
    amplitude for a magnetic field, compensating the w=i phi convention."""
    mag = l % 2
    k = l - n
    if k < 0:
        return {}
    fixed = {v: {} for v in (((k, 4), (k, 8)) if k % 2 else ((k, 0), (k, 6)))}
    if mag != k % 2:
        return fixed
    # For axial magnetic input work with A_phi/(S r^(l+1)) or parallel g_tphi.
    H = P(l).dy() if mag else P(l)
    rho2 = unit - u**2 * z**2 * s
    v = sum(
        (c ** int(p) * v * rho2 ** ((l - mag - int(p)) // 2) for (j, p, ix, iy), v in H.p.terms()), zero
    )
    if mag:
        v *= (unit - u**2 * z**2) / (l + 1)
    v0 = v.norm()
    assert v0.b >= 0
    pol = (v0.p * sp(v0.b)).to_dict()
    coeff = {int(j): v for (h, j, a, b), v in pol.items() if h == n}
    out = 0
    for rj in range(l, k - 1, -2):
        h = Ylm(rj, 0)
        if mag:
            h = h.dy()
        b = coeff.get(rj - mag, 0) / (rj if mag else 1) if coeff.get(rj - mag) else f.fmpq(0)
        if b:
            for (_, p, _, _), v in h.p.terms():
                coeff[p] = coeff.get(p, 0) - v * b
        if k == rj:
            out = b
    mode = (4 if tag == "G" else 8) if mag else (0 if tag == "G" else 6)
    fixed[k, mode] = {(n, 0): out * (2 if tag == "G" else 1) * (1 if mag else -1)} if out else {}
    return fixed


def gen(l, m, spec, src=None, do=False):
    res = empty() if src is None else src
    out = empty()
    log = None
    for n in range(D + 1):
        k = l - n
        flags = {}
        if m == 0:
            flags = applied(l, n, spec)
        elif k >= m:
            flags = {(k, 0): {}, (k, 6): {}} if (k - m) % 2 == 0 else {(k, 4): {}, (k, 8): {}}
            if not n and src is None:
                flags[k, 0 if spec == "G" else 6] = {(0, 0): f.fmpq(-1, 1 if spec == "G" else 2)}
        rhs = level(res, n)
        sol, free, terms, log = solve(
            rhs, k, m, max(l + n, LL), flags, src is not None and k == -1 - LL
        )
        if do and k >= 1:
            print("fixed", k, flags, flush=True)
        a0 = scale(sol, z**n)
        out = plus(out, a0)
        res = plus(res, eq(a0, l, m))
        if log:
            for symbol, v in log.items():
                ld = scale(generator(symbol, LL, m), z**n * v)
                assert not level(eq(ld, l, m), n)
                shift = scale(plus(eq(ld, l + 1, m), scale(eq(ld, l - 1, m), -1)), f.fmpq(1, 2))
                res = plus(res, shift)
        assert not level(res, n)
    assert not any(x for row in res[0] for x in row) and not any(res[1])
    return out, log


def mixed(a, b):
    sets = {0: bg}
    extend(sets, 1, *a, J, 0)
    extend(sets, 2, *b, LL, LL)
    extend(sets, 3, *empty(), J + LL, LL)
    return calc(sets, 3, J + LL, LL)


def predict(x, y):
    ell = LL
    nf = math.factorial
    h = f.fmpq(4**ell * nf(ell + 2) * nf(ell - 2) * nf(ell) ** 2, nf(2 * ell + 1) * nf(2 * ell))
    norm = 4 * ell**2 * h * u**J * J * (-1) ** J * (1 if x == "G" else -q)
    for i in range(1, ell):
        norm *= 1 - q * q + u * u * (1 - f.fmpq(ell**2, i**2))
    p = f.fmpq(ell - 1, ell + 2)
    return {
        "g": norm * (1 + p * q * q if y == "G" else -(1 + p) * q),
        "A": norm * ((1 + p) * q if y == "G" else -q * q - p) / 2,
    }


if __name__ == "__main__":
    st = time.time()
    a = {v: gen(J, 0, v)[0] for v in ("GE" if J > 1 else "E")}
    b = {v: gen(LL, LL, v)[0] for v in "GE"}
    for x in a:
        for y in b:
            src = mixed(a[x], b[y])
            _, lg = gen(J + LL, LL, None, src)
            pred = predict(x, y)
            dif = {s: (lg.get(s, zero) - val).norm() for s, val in pred.items()}
            print("Anchor", J, "Probe", LL, x + y, dif, round(time.time() - st, 2), flush=True)
            if any(dif.values()):
                print("raw", lg, "pred", pred, flush=True)
            assert not any(dif.values())
