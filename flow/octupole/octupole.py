"""Stationary (3,1)^3 -> (3,3) on Kerr-Newman, in units M=1.

All reported cubic coefficients multiply the cube of a common applied
amplitude. G and V are its complex mass and electric weights. The exact
root count and the polynomial source calculation live in separate files.
"""

import argparse
from mpmath import mp


def forms(q, z, a, b):
    """Homogeneous f and h in the seed amplitudes, with the dipole included.

    z = a_Kerr^2 / (M^2 - Q^2). The function also accepts symbolic objects.
    """
    f = (
        (5880 + 203910 * z + (160875 * q * q - 156240) * z * z) * a * a
        + q * z * (2600 - 66170 * z) * a * b
        + (1920 + 13892 * z - 62927 * z * z) * b * b
    )
    h = (
        q * z * (5265 * z - 1300) * a**3
        + (960 + 33856 * z + (32175 * q * q - 24216) * z * z) * a * a * b
        + 2080 * q * z * z * a * b * b
        + (288 + 100 * z - 4553 * z * z) * b**3
    )
    return f, h


def response(q, chi, mass=0, electric=1):
    """Return applied log alpha, independent decay log beta, even connection
    and normalized inner branch (None for zero or exactly extremal spin).
    Take the even part on the kernel, before multiplying complex amplitudes.
    """
    q, chi = mp.mpf(q), mp.mpf(chi)
    if not (abs(q) < 1 and q * q + chi * chi <= 1):
        raise ValueError("Require |q|<1, q^2+chi^2<=1.")
    b = mp.sqrt((1 - q) * (1 + q))
    s = chi / b
    z = s * s
    a, e = (mass - q * electric) / b, (electric - q * mass) / b
    f, h = forms(q, z, a, e)
    norm = 32 * b**6 / 16891875
    fg, fe = norm * a * f, 5 * norm * h
    applied = ((fg + q * fe) / b, (q * fg + fe) / b)
    # h_32=8/105. The Maxwell factor differs by -2/5.
    p = 8 * b**7 * (1 + 8 * z) * (1 + 5 * z / 4) / 105
    transfer = (p * (fg - 2 * q * fe / 5) / b, p * (q * fg - 2 * fe / 5) / b)
    beta = tuple(6 * mp.j * s * x for x in transfer)
    if chi == 0:
        even, inner = transfer, None
    elif q * q + chi * chi == 1:
        even = tuple(3 * mp.pi * x for x in transfer)
        inner = None
    else:
        theta = 3 * mp.pi * chi / mp.sqrt(1 - q * q - chi * chi)
        even = tuple(3 * mp.pi * s * x / mp.tanh(theta) for x in transfer)
        inner = tuple(6 * mp.pi * s * x / mp.sinh(theta) for x in transfer)
    return {"alpha": applied, "beta": beta, "k_res": even, "inner": inner}


def branches(q):
    """All three cancellations. Each record gives w, g/v, s, chi.

    The signs label the boost ratio w, not the physical ratio g/v.
    The polynomial proof in certify.py establishes uniqueness.
    """
    q = mp.mpf(q)
    if abs(q) >= 1:
        raise ValueError("Use a subextremal charge |q|<1.")
    base = mp.sqrt((1 - q) * (1 + q))
    z0 = (50 + 2 * mp.sqrt(328441)) / 4553
    ans = {}
    for sign in (-1, 0, 1):
        if sign:
            # Follow either simple joint zero. Charge reversal flips w.
            u = q * sign
            w, z = mp.findroot(
                lambda w, z: forms(q, z, w, 1),
                (
                    sign * (mp.mpf(".1825") - mp.mpf(".12") * u + mp.mpf(".04") * u * u),
                    mp.mpf(".32")
                    + mp.mpf(".064") * mp.exp(-mp.mpf("1.2") * u)
                    + mp.mpf(".45") * min(u, 0) ** 4,
                ),
                maxsteps=60,
            )
            if not (0 < sign * w < 1 and 0 < z < 1):
                raise ArithmeticError("Unresolved branch. Increase precision.")
        else:
            w, z = mp.mpf(0), z0
        r = (w + q) / (1 + q * w)
        s = mp.sqrt(z)
        ans[sign] = (w, r, s, base * s)
    return ans


def electric_node():
    """The positive charge, positive spin solution with no mass tide."""
    t, z = mp.findroot(
        lambda t, z: forms(mp.sqrt(t), z, -mp.sqrt(t), 1), (mp.mpf(".043"), mp.mpf(".418"))
    )
    return mp.sqrt(t), mp.sqrt((1 - t) * z)


def number(value):
    if "/" in value:
        a, b = value.split("/")
        return mp.mpf(a) / mp.mpf(b)
    return mp.mpf(value)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--charge", default="1/5", help="Q/M")
    p.add_argument("--spin", default=None, help="a/M. Omit to list the three cancellations.")
    p.add_argument("--mass", default="0", help="real mass amplitude")
    p.add_argument("--electric", default="1", help="real electric amplitude")
    p.add_argument("--phase", default="0", help="relative phase of the electric tide, in radians")
    p.add_argument("--digits", type=int, default=20)
    a = p.parse_args()
    if not 5 <= a.digits <= 500:
        p.error("Use 5 to 500 significant digits.")
    mp.dps = a.digits + 35
    disp = lambda x: mp.nstr(x, a.digits)
    q = number(a.charge)
    if a.spin is None:
        print("Q/M =", disp(q))
        print("w                g/v              a/sqrt(M^2-Q^2)          a/M")
        for row in branches(q).values():
            print("  ".join(map(disp, row)))
        print("Pure electric simultaneous zero (Q/M, a/M):", *map(disp, electric_node()))
        return
    e = number(a.electric) * mp.expj(number(a.phase))
    print("Mass and electric outputs, M=1, amplitude monomial, no factorial.")
    for name, vals in response(q, number(a.spin), number(a.mass), e).items():
        if vals is not None:
            print(name, *map(disp, vals))


if __name__ == "__main__":
    main()
