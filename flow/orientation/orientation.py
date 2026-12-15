"""The stationary (mass, electric) octupole response to two quadrupoles and an octupole.

Run this module with --help. Numbers refer to the resonant connection for fixed
applied solid harmonics. They are not a waveform or a total conservative potential.
"""

import argparse
from fractions import Fraction

from mpmath import mp


def num(x):
    """Exact integer, fraction or decimal string converted at current precision."""
    if isinstance(x, (str, Fraction)):
        y = Fraction(x)
        return mp.mpf(y.numerator) / y.denominator
    return mp.mpf(x)


def blocks(q, w, x):
    """Two real growth blocks before the boost. Works also on symbolic scalars.

    x = a^2/(M^2-Q^2), w is the electric-to-mass quadrupole ratio on the seed.
    Common factor 8/31185 excluded. Rows label seed mass and electric output.
    Columns label the mass and electric seed octupoles.
    """
    aligned = (
        (
            2 * (2090 * q * w * x + 119 * w**2 * x + 648 * w**2 - 10024 * x + 3136),
            -2 * (2090 * q * x - 5021 * w * x - 440 * w),
        ),
        (
            5 * (2442 * q * x - 9411 * w * x + 440 * w),
            -5 * (924 * q * w * x - 1691 * w**2 * x - 364 * w**2 - 7192 * x - 912),
        ),
    )
    quadrature = (
        (
            2 * (10010 * q * w * x + 1967 * w**2 * x + 444 * w**2 + 39592 * x + 1568),
            -2 * (2090 * q * x - 2991 * w * x + 296 * w),
        ),
        (
            5 * (2376 * q * w**2 * x + 4026 * q * x + 10141 * w * x - 296 * w),
            -4620 * q * w * x + 4085 * w**2 * x + 316 * w**2 + 32000 * x + 4464,
        ),
    )
    return aligned, quadrature


def det(matrix):
    return matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]


def seed_parameters(q, rho2):
    q, rho2 = num(q), num(rho2)
    if not (abs(q) < 1 and abs(rho2) <= 1):
        raise ValueError("Require |Q/M|<1 and |rho2|<=1.")
    b = mp.sqrt((1 - q) * (1 + q))
    amplitude = (1 - q * rho2) / b
    return q, b, amplitude, (rho2 - q) / (1 - q * rho2)


def bisect(func, lo, hi):
    """Use a certified sign bracket. The caller proves uniqueness."""
    lo, hi = num(lo), num(hi)
    f0, f1 = func(lo), func(hi)
    if not f0:
        return lo
    if not f1:
        return hi
    if f0 * f1 >= 0:
        raise ArithmeticError("Missing sign bracket.")
    for _ in range(mp.prec + 4):
        mid = (lo + hi) / 2
        if mid == lo or mid == hi:
            break
        f = func(mid)
        if not f:
            return mid
        if f * f0 < 0:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


def node(q, rho2=0):
    """Return s, chi and a unit physical octupole column spanning the real kernel.

    The direction is projective. It stays finite even for a pure electric null.
    The quadrupole is uniaxial in the equatorial plane (G20/G22=-2).
    """
    q, b, _, w = seed_parameters(q, rho2)
    x = bisect(lambda t: det(blocks(q, w, t)[0]), 0, 1)
    # Take the larger row of R B^{-1}. Rotate it by pi/2.
    rows = [(p - q * r, r - q * p) for p, r in blocks(q, w, x)[0]]
    p, r = max(rows, key=lambda row: row[0] ** 2 + row[1] ** 2)
    norm = mp.sqrt(p * p + r * r)
    if not norm:
        raise ArithmeticError("Degenerate row normalization.")
    g, e = -r / norm, p / norm
    if g < 0 or (not g and e < 0):
        g, e = -g, -e
    s = mp.sqrt(x)
    return s, b * s, g, e


def polynomial(q, w, shape):
    """Vanishing resultants after imposing rho_2 = rho_3."""
    if shape == "axial":
        return 59 * w**5 + 780 * w**3 - 12488 * w + q * (1904 * w**4 + 456 * w**2 - 14504)
    if shape == "sectoral":
        return 4841 * w**5 - 9324 * w**3 + 50848 * w + q * (940 * w**4 + 4840 * w**2 - 15680)
    raise ValueError("Select axial or sectoral.")


def shared(q, shape="axial"):
    """Return s, chi and the common physical tide ratio, or None outside the interval.

    'axial' here means a uniaxial tide pointing perpendicular to the spin.
    The sectoral comparison has only m=+/-2. Neither denotes a binary solution.
    """
    q, b, _, _ = seed_parameters(q, 0)
    edge = mp.mpf(353) / 368
    if shape == "axial" and abs(q) > edge:
        return None
    if shape == "axial" and abs(q) == edge:
        w = -mp.sign(q)
    else:
        w = bisect(lambda h: polynomial(q, h, shape), -1, 1)
    if shape == "axial":
        x = (784 + 272 * w * w) / (2506 - 1285 * w * w)
    else:
        x = (784 + 470 * w * w) / (24808 + 3960 * q * w - 91 * w * w)
    s = mp.sqrt(x)
    return s, b * s, (w + q) / (1 + w * q)


def response(q, chi, rho2=0, g=1, e=0, ratio=-2):
    """Mass M=1 and G22=1. Return physical separated growth, decay log and k_res.

    g, e are the complex amplitudes in the physical m=+1 solid octupoles.
    G2,-2 = G22, G20 = ratio, and the electric quadrupole equals rho2
    times the gravitational one. Only the term quadratic in the quadrupole
    and linear in the octupole at output (3,3) is reported. For general M
    and G22 multiply the growth by M^4 G22^2 and the two tails by M^11 G22^2.
    The independent log always uses the complete incident-wave subtraction.
    """
    q, b, a2, w = seed_parameters(q, rho2)
    s = num(chi) / b
    if not abs(s) < 1:
        raise ValueError("Require subextremal spin and charge.")
    x = s * s
    g, e = mp.mpc(g), mp.mpc(e)
    z = ((g - q * e) / b, (e - q * g) / b)
    real, imag = blocks(q, w, x)

    def boost(col):
        j, k = col
        return ((j + q * k) / b, (k + q * j) / b)

    alpha = []
    for rr, ii in zip(real, imag):
        total = mp.mpc(0)
        for h, j, p in zip(rr, ii, z):
            # Real = A-2 B, imaginary = -A-2 B.
            total += (h - j) * mp.conj(p) / 2 - num(ratio) * (h + j) * p / 4
        alpha.append(8 * b**4 * a2**2 * total / 31185)
    product = (1 + 8 * x) * (1 + 5 * x / 4)
    transferred = [
        p * k * b**7 * product for p, k in zip(alpha, (mp.mpf(8) / 105, -mp.mpf(16) / 525))
    ]
    thermal = 3 * mp.pi * s / mp.tanh(3 * mp.pi * s / mp.sqrt(1 - x)) if s else mp.mpf(1)
    return {
        "growth": boost(alpha),
        "beta": boost([6j * s * p for p in transferred]),
        "k_res": boost([thermal * p for p in transferred]),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--charge", default="0", help="signed Q/M")
    parser.add_argument("--ratio2", default="0", help="V2/U2, from -1 to 1")
    parser.add_argument("--spin", help="optional subextremal a/M")
    parser.add_argument("--shape", default="-2", help="G20/G22 for the optional response")
    parser.add_argument("--mass", nargs=2, default=("1", "0"), metavar=("REAL", "IMAG"))
    parser.add_argument("--electric", nargs=2, default=("0", "0"), metavar=("REAL", "IMAG"))
    args = parser.parse_args()
    mp.dps = 60
    q, rho = map(num, (args.charge, args.ratio2))
    try:
        root = node(q, rho)
        print("Equatorial uniaxial tide, ratio G20/G22=-2, independent octupoles")
        print("  s, chi, unit mass and electric inputs:", mp.nstr(root, 16))
        for name in ("axial", "sectoral"):
            point = shared(q, name)
            print("Shared ratio,", name, "s, chi, V/U:", mp.nstr(point, 16) if point else "no root")
        if args.spin is not None:
            g = mp.mpc(*map(num, args.mass))
            e = mp.mpc(*map(num, args.electric))
            print("Selected physical columns, mass then electric, M=G22=1")
            for k, h in response(q, args.spin, rho, g, e, args.shape).items():
                print(" ", k, mp.nstr(h, 16))
    except ValueError as err:
        parser.error(str(err))


if __name__ == "__main__":
    main()
