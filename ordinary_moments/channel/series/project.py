"""Curvature and angular projections of stationary orbit fields."""

from recur import *


@lru_cache(None)
def angular(l, m, sg=1):
    Yh = H(l, m)
    return ((2 * m * (m + sg * y) / s - l * (l + 1)) * Yh + 2 * (y + sg * m) * Yh.dy()).norm()


def polar(v, l, m, sg=1):
    k = angular(l, m, sg)
    return integral(v * k) / integral(k * k)


@lru_cache(None)
def extract(n):
    return Q(2, n + 1) if not n % 2 else Q(0)


def integral(v):
    if not v:
        return zero
    v = v.norm()
    assert v.b >= 0 and not v.b % 2, (v.b, str(v)[:100])
    p = v.p * sp(v.b // 2)
    vv = {}
    for (i, j, k, b), q in p.terms():
        if not j % 2:
            tag = int(i), 0, int(k), int(b)
            vv[tag] = vv.get(tag, 0) + q * extract(int(j))
    return F(ctx.from_dict(vv))


def curv(field, d, m, chir=1, adv=1):
    # Use the projection with X=x-uy or x+uy. Use adv=1 in the psi0 projection.
    h, a, b = field
    spin = chir * u
    rx = 1 - z * spin * y
    N = [spin * z, one, adv * chir * erg / delta / s]
    gc = sumg(cg(inv0, ga(h, d, m)), cg(scale(mm(mm(inv0, h), inv0), -1), bg[0].ga))
    q = -(b if chir == 1 else a) * rx * rx
    dp = grad(q, d + 2, m)
    gx = [one, -spin * z, zero]
    t0 = addm(
        hess(dp, d + 2, m),
        scale(cder(bg[0].ch, dp), -1),
        scale(cder(gc, gx), -z),
        scale(h, -z * (1 + z * spin * y) / erg),
    )
    return (-s * trc(t0, pv(N, N)) / (erg**2)).norm()


def ode(v, d, l, m, adv=1):
    # v order x^(d−2), u=i a, BL positive-spin
    q = d - 2
    pr = adv * u * m
    a = (
        delta * v.dx(q).dx(q - 1)
        + 6 * v.dx(q)
        + ((4 * pr * z - pr * pr * z * z) / delta - (l - 2) * (l + 3)) * v
    )
    return a.norm()


def co(v, d, l):
    return v.at(d - l) if l <= d else zero
