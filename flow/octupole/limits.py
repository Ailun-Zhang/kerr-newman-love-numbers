"""Continuous limits and the electric-dipole control, in units of M=1."""

import sympy as sp
from mpmath import mp

from octupole import forms, response, branches


def exact():
    g, e, q, z = sp.symbols("g e q z", real=True)
    # The numerator after dividing by the common factors (b/M)^9 T_3(s).
    # Homogeneity removes both inverse boost denominators before taking q -> +-1.
    a, b = g - q * e, e - q * g
    f, l = forms(q, z, a, b)
    v = sp.Rational(32 * 8, 16891875 * 105) * sp.Matrix([a * f - 2 * q * l, q * a * f - 2 * l])
    for s in (-1, 1):
        expected = sp.Rational(512, 1378125) * (4 + 111 * z) * (g - s * e) ** 3 * sp.Matrix([1, s])
        assert sp.expand(v.subs(q, s) - expected) == sp.zeros(2, 1)
    balanced = (
        sp.Rational(-512, 1773646875)
        * e**3
        * (1 - q * q) ** 3
        * (288 + 100 * z - 4553 * z * z)
        * sp.Matrix([q, 1])
    )
    assert sp.expand(v.subs(g, q * e) - balanced) == sp.zeros(2, 1)
    assert v.subs({q: 0, z: 0, g: 1, e: 0}) == sp.Matrix([sp.Rational(2048, 2413125), 0])
    assert v.subs({q: 0, z: 0, g: 0, e: 1}) == sp.Matrix([0, -sp.Rational(16384, 197071875)])
    print("Both charge endpoints, balanced branch and static normalizations passed.")


def numeric():
    mp.dps = 111
    errors = []
    for sign in (-1, 1):
        for s in map(mp.mpf, ("0", ".3", ".72", ".99")):
            b = mp.mpf("1e-18")
            q = sign * mp.sqrt(1 - b * b)
            data = response(q, s * b, mp.mpf(".4"), mp.mpf("-.9"))
            amp = mp.mpf("0.4") + sign * mp.mpf(".9")
            factor = (
                1
                if not s
                else 3
                * mp.pi
                * s
                / mp.tanh(3 * mp.pi * s / mp.sqrt(1 - s * s))
                * (1 + 8 * s * s)
                * (1 + 5 * s * s / 4)
            )
            value = mp.mpf(512) / 1378125 * (4 + 111 * s * s) * factor * amp**3
            errors.extend(abs(k / b**9 - value * scale) for scale, k in zip((1, sign), data["k_res"]))
    assert max(errors) < mp.mpf("1e-32")
    print("Largest deviation from the scaled charge limit at b/M=1e-18:", mp.nstr(max(errors), 8))
    w, _, s, _ = branches(0)[-1]
    false_q = -w
    false_chi = s * mp.sqrt(1 - false_q * false_q)
    dip = -4 * false_q**2 * s**2 / 5
    assert abs(dip + mp.mpf(".0102428337532260772")) < mp.mpf("1e-19")
    assert all(abs(c) > mp.mpf("1e-10") for c in response(false_q, false_chi, 0, 1)["k_res"])
    print(
        "Without the dipole compensation, inferred q, chi and physical dipole:",
        *[mp.nstr(y, 17) for y in (false_q, false_chi, dip)],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    exact()
    numeric()
