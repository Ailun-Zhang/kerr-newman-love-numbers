"""Read out the rotation and uniform magnetic field of the exact quadrupole modes."""
from functools import lru_cache
from math import comb

from maxwell_fields import electric, normalized
from kerr import linear, check, gi, mul, Sig, F, C, S, s, t, u, y, Z


@lru_cache(None)
def binomial(k, n):
    """Taylor coefficient of (1+x)^k for an integer k of either sign."""
    if k < 0:
        return (-1)**n * comb(n-k-1, n)
    return comb(k, n) if n <= k else 0


def radial_power(field, power):
    """Return the Laurent coefficient at infinity, retaining symbolic spin and y."""
    field = field.norm()
    out = {}
    for (i, h, j, la, lb, az), v in field.p.terms():
        assert la == lb == az == 0
        n = int(i) + field.a + field.b - power
        if n < 0:
            continue
        weight = sum((-1)**k * binomial(field.a, k) * binomial(field.b, n-k)
                     for k in range(n+1))
        key = (0, int(h)+n, int(j)+n, 0, 0, 0)
        out[key] = out.get(key, 0) + weight*v
    return F(C.from_dict(out), 0, 0, field.c).norm()


def sphere_mean(field):
    """Average an axisymmetric large-radius coefficient on the unit sphere."""
    if not field:
        return Z
    assert field.a == field.b == 0 and field.c >= 0 and not field.c % 2
    p = field.p * S**(field.c//2)
    return sum((u**int(h) * (v/(j+1))
                for (i, h, j, a, b, m), v in p.terms() if not j % 2), Z)


def verify():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    for m in range(-2, 3):
        g = linear(m)
        check(g, m)
        field = electric(2, m)
        corrected = normalized(m, True)
        mass_mode = (3*y*y-1, 2*y*t, s)[abs(m)]
        electric_mode = (y*y-F(C.constant(1))/3, y*t, s)[abs(m)]
        rotation = (2*y, t, Z)[abs(m)]
        magnetic = (2*y/3, t/2, Z)[abs(m)]
        assert not radial_power(g[0][0], 2) + mass_mode
        assert not radial_power(field[1][0], 1) + 2*electric_mode
        assert not radial_power(g[0][3].dy()-m*g[0][2], 2) + 2*u*rotation
        assert not radial_power(field[2][3], 2) + u*magnetic
        assert not radial_power(corrected[2][3], 2)
        if m == 0:
            for ff in (field, corrected):
                upper = mul(mul(gi, ff), gi)
                assert not sphere_mean(radial_power(Sig*upper[0][1], 0))
                assert not sphere_mean(radial_power(ff[2][3], 0))
    print("Five signed quadrupoles passed. The uniform-field subtraction leaves zero net charge.")


if __name__ == "__main__":
    verify()
