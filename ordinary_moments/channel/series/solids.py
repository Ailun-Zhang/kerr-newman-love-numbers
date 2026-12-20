"""Exact conversion between separated incident data and Cartesian multipoles."""

from hertz import *


@lru_cache(None)
def solidpoly(l, m):
    """The flat Cartesian solid harmonic expanded in oblate coordinates."""
    a = abs(m)
    xx = 1 - u * u * z * z * s
    rr = one
    aa = one
    for j0 in range(1, D // 2 + 1):
        aa *= (-u * u * z * z) * Q(a - 2 * j0 + 2, 2 * j0)
        rr += aa
    angular = sum(
        (
            F(val) * y ** int(n) * xx ** ((l - a - int(n)) // 2)
            for (_, n, _, _), val in harmonics(l, a).terms()
        ),
        zero,
    )
    return (t**a * rr * angular).norm()


def first_pair(val, b):
    a = (val[1], val[2]) if b in "EB" else (val[3], val[4])
    return ((a[0] + a[1]) / 2, (a[0] - a[1]) / 2)


def change(l, m, b, val, jn):
    """Projection onto the rank l-jn free harmonic after removing descendants."""
    k = l - jn
    coeff = first_pair(val, b)
    return tuple(decode(g.at(jn), m).get(k, zero) for g in coeff)


@lru_cache(None)
def solid(l, m, b):
    assert abs(m) <= l
    value = org(l, m, b)
    a, b2 = ("E", "B") if b in "EB" else ("V", "W")
    pol = solidpoly(l, m)
    for n in range(1, min(D, l - max(abs(m), 2 if b in "EB" else 1)) + 1):
        k = l - n
        adj = change(l, m, b, value, n)
        for i, (j, v) in enumerate(zip((a, b2), adj)):
            target = decode(pol.at(n), m).get(k, zero) if j == b else zero
            if v - target:
                value = pair_add(value, scale_all(org(k, m, j), (target - v) * z**n))
    verify(field_eq(dict(ebg), 1, value, l, m), (l, m, b, "solid"))
    return value
