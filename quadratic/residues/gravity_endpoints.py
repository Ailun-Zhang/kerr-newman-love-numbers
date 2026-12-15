"""Local Frobenius test of the primitive at small m endpoints by analytic continuity."""
from gravity_poles import *


def boundary(path, pole, par):
    raw = load(path, par)
    tested = 0
    for i, j, n in sorted({(i, j, n) for i, j, b, n, k, p in raw}):
        ds = {b: p * S ** (k + 2) for ii, jj, b, nn, k, p in raw if (ii, jj, nn) == (i, j, n)}
        vals = []
        for jet in (0, 1):
            ret = C.constant(0)
            for b, p in ds.items():

                def ans(c, l):
                    if c:
                        return -MW * Y * (2 * (MW + 1) + (Y - pole) * (l - MW * (MW + 1)) * pole) + S * (l - MW * (MW + 1)) * pole
                    return 2 * (MW + 1) + (Y - pole) * (l - MW * (MW + 1)) * pole
                z = ans(b // 2, LA) * ans(b % 2, LB) * p
                ret += z if not jet else z.derivative(2)
            val = ret.subs({'y': pole})
            vals.append(val)
        residuals = (vals[0] % (MW - 1) ** 2, vals[0] % MW ** 2, vals[1] % MW ** 2)
        assert not any(residuals), (pole, par, i, j, n)
        tested += 3
    assert tested > 0
    return tested
