"""All-charge 4D growth coefficients of each of the four input monomials.
The upper-triangular conversion multiplies raw BL harmonics before their
conversion to Cartesian solid harmonics. See ../octupole/README.md.
"""

import os

os.environ["KN_RADIAL_DEPTH"] = "6"
if not __debug__:
    raise SystemExit("Run without -O.")
from sources import *


def output(tags):
    a = solve_4d([(3, 1, c) for c in tags], raw=True)
    G = E = zero
    assert set(a).issubset({7, 6, 5, 4, 3})
    for k, tg, te in (
        (3, unit, unit),
        (4, u / 2, u / 4),
        (5, 16 * u**2 / 81, 4 * u**2 / 81),
        (6, 128 * u**3 / 1815, 4 * u**3 / 363),
        (7, 1472 * u**4 / 61347, 160 * u**4 / 61347),
    ):
        h, j = a.get(k, [zero, zero])
        G += tg * (h - q * j)
        E += te * (j - q * h)
    return [G, E]


def formula(g, v):
    a = g - q * v
    b = v - q * g
    d = 1 - q**2
    p = -u * u
    fg = a * (
        (5880 * d * d + 203910 * p * d - 156240 * p * p + 160875 * q * q * p * p) * a * a
        + (-66170 * q * p * p + 2600 * q * p * d) * a * b
        + (-62927 * p * p + 13892 * p * d + 1920 * d * d) * b * b
    )
    fe = (
        q * (5265 * p * p - 1300 * p * d) * a**3
        + (32175 * q * q * p * p - 24216 * p * p + 33856 * p * d + 960 * d * d) * a * a * b
        + 2080 * q * p * p * a * b * b
        + (-4553 * p * p + 100 * p * d + 288 * d * d) * b**3
    )
    return [32 * fg / 16891875, 32 * fe / 3378375]


def expected():
    res = {}
    res["GGG"] = formula(1, 0)
    res["VVV"] = formula(0, 1)
    sum1 = formula(1, 1)
    diff = formula(1, -1)
    res["GGV"] = [(a - b) / 2 - c for a, b, c in zip(sum1, diff, res["VVV"])]
    res["GVV"] = [(a + b) / 2 - c for a, b, c in zip(sum1, diff, res["GGG"])]
    return res


if __name__ == "__main__":
    for tags, req in expected().items():
        raw = output(tags)
        diff = [a - b for a, b in zip(raw, req)]
        print("comparison", tags, diff, flush=True)
        assert not any(diff)
