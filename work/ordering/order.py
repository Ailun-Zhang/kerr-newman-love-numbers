"""Three fixed-frame readouts of the 22,22,3(-1),3(-3) mass quartet on Kerr."""

from mpmath import mp
from fractions import Fraction
import argparse


def pieces(y):
    b = (4 - 3 * y) * (126 + 21185 * y + 92976 * y**2)
    h = 27 * (4 + 5 * y) * (1 + 8 * y) * (14 - 443 * y)
    return b, h


def coefficients(chi):
    """Dimensionless labelled coefficients (divide physical values by M^11)."""
    if isinstance(chi, str):
        r = Fraction(chi)
        chi = mp.mpf(r.numerator) / r.denominator
    chi = mp.mpf(chi)
    if abs(chi) >= 1:
        raise ValueError("Use |chi|<1.")
    y = chi**2
    angle = mp.pi * chi / mp.sqrt(1 - y)
    c = mp.mpf(8192) / 21049875
    scale = c * mp.pi * chi / mp.tanh(angle) if chi else c
    b, h = pieces(y)
    v = mp.tanh(angle) ** 2
    c1 = scale * b
    c2 = scale * (1 + v) * (b + h) / 4
    c3 = scale * (1 + 3 * v) * h / (3 + v)
    # For large angle keep the exponentially small difference separately.
    gap = scale * (b - (1 - v) * h / (3 + v)) / (56 * mp.cosh(angle) ** 2)
    return {
        "C1": c1,
        "C2": c2,
        "C3": c3,
        "beta1": 2j * chi * c * b,
        "beta2": -1j * chi * c * (b + h),
        "beta3": 2j * chi * c * h,
        "ray": (c1 + 2 * c2 + c3) / 4,
        "distance": (4 * c1 + 6 * c2 + 4 * c3) / 14,
        "distance - ray": gap,
    }


def reconstruct(values, weights, chi):
    """Recover resonant values from differences. Valid only for sum-rule quartets.

    The transfer is signed by the azimuth of the test. Values may include
    an arbitrary common shift. Use high precision near either limiting spin.
    """
    if len(values) != 4 or len(weights) != 4 or sum(weights) != 0:
        raise ValueError("Four signed azimuths summing to zero are needed.")
    if any(not m or (-m in weights) for m in weights):
        raise ValueError("A zero weight or an opposite pair requires a separate analysis.")
    if not 0 < abs(chi) < 1:
        raise ValueError("Use nonzero subextremal Kerr spin.")
    angle = mp.pi * chi / mp.sqrt(1 - chi * chi)
    t = [mp.tanh(m * angle) for m in weights]
    # Evaluate directly as a product to avoid cancellation in the denominator.
    den = -mp.fprod(mp.sinh((weights[0] + m) * angle) for m in weights[1:])
    den /= mp.fprod(mp.cosh(m * angle) for m in weights)
    if abs(den) < mp.sqrt(mp.eps):
        raise ArithmeticError("Ill-conditioned inversion. Increase mp.dps.")
    return [mp.fsum(w * (a - b) for w, b in zip(t, values)) / den for a in values]


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--spin", default="1/3")
    args = ap.parse_args()
    mp.dps = 65
    for name, value in coefficients(args.spin).items():
        print(name, mp.nstr(value, 20))
