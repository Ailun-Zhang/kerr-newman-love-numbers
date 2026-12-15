"""Calculate third-order stationary tidal coefficients in units of M.
Examples
  python flow/response.py 22G 22G 62G --ell 6 --spin 1/8 --charge 3/5
  python flow/response.py 31V 31V 31V --ell 3 --spin 0.6 --charge 0
  python flow/response.py 2,2,G 2,2,G 4,0,G --ell 6 --spin 0 --exact

Harmonics are monic, repeated amplitudes have no factorial, and the output
is a separated channel. See README.md for the stationary support convention.
"""

import argparse
from itertools import combinations
from pathlib import Path
import os
import sys


def decode_mode(raw):
    try:
        l, m, kind = raw.split(",") if "," in raw else tuple(raw)
        l, m = int(l), int(m)
        kind = kind.upper()
    except ValueError:
        raise argparse.ArgumentTypeError("Use ell,m,G or ell,m,V, e.g. 6,2,G or 62G") from None
    if kind not in ("G", "V") or l < max(1, abs(m)) or (l < 2 and kind == "G"):
        raise argparse.ArgumentTypeError("G requires ell>=2, V requires ell>=1, and |m|<=ell")
    if m == 0 and l % 2:
        raise argparse.ArgumentTypeError("The axial input must have even electric degree.")
    return (l, m, kind)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("applied", nargs=3, type=decode_mode, metavar="mode")
    parser.add_argument("--ell", type=int, required=True, help="degree of the measured harmonic")
    parser.add_argument("--spin", default="1/2", help="a/M, decimal or fraction")
    parser.add_argument("--charge", default="0", help="Q/M, decimal or fraction")
    parser.add_argument(
        "--exact",
        action="store_true",
        help="also print exact algebraic functions of spin squared and charge",
    )
    parser.add_argument(
        "--verbose", action="store_true", help="include the separate seed polarizations"
    )
    args = parser.parse_args()
    tri = tuple(args.applied)
    az = sum(m for l, m, b in tri)
    L = sum(l for l, m, b in tri)
    if not __debug__:
        parser.error("Assertions must be enabled.")
    if not all(abs(i[1] + j[1]) >= 2 for i, j in combinations(tri, 2)) or not 2 <= abs(az) <= args.ell:
        parser.error(
            "Every absolute pair sum and the absolute output azimuth must be >=2, with |m|<=ell."
        )
    if (L - args.ell) % 2 or L < args.ell:
        parser.error("This calculator reads electric outputs with L-ell even and nonnegative.")
    import sympy as sy

    try:
        spin = sy.Rational(args.spin)
        charge = sy.Rational(args.charge)
    except (TypeError, ValueError, ZeroDivisionError):
        parser.error("Use a decimal or an integer fraction for charge and spin.")
    d2 = 1 - spin**2 - charge**2
    if d2 < 0 or abs(charge) >= 1:
        parser.error("Require chi^2+q^2<=1 and |q|<1. The static extremal RN limit is separate.")
    os.environ["DEPTH"] = str(max(2, L - args.ell))
    sys.path.insert(0, str(Path(__file__).resolve().parent / "series"))
    sys.dont_write_bytecode = True
    from family import amplitude, cq, Y2

    growth, base = amplitude(tri, args.ell, args.verbose)
    values = {cq: charge, Y2: spin**2}
    if not spin:
        phase = sy.sqrt(d2)
    elif not d2:
        phase = sy.pi * abs(spin * az)
    else:
        phase = sy.pi * az * spin * sy.coth(sy.pi * az * spin / sy.sqrt(d2))
    print(f"Inputs {tri}, separated output ({args.ell},{az}), a/M={spin}, Q/M={charge}")
    print("Columns are the gravitational and electromagnetic scalar amplitudes.")

    def emit(key, array, scale):
        print(f"{key:<39s}", *[sy.N(scale * v.subs(values), 15) for v in array])

    emit(f"Applied logarithm / M^{L - args.ell}", growth, 1)
    emit(f"Response logarithm / M^{L + args.ell + 1}", base, 2 * sy.I * az * spin)
    emit(f"Even resonant connection / M^{L + args.ell + 1}", base, phase)
    if args.exact:
        print("Exact variables q=Q/M, y=(a/M)^2, and d*=sqrt(1-q^2-y)")
        print("Applied logarithm in the separated basis", growth)
        print("Common vector T", base)
        print("Response log = 2 i m (a/M) T")
        print("Even connection = pi m (a/M) coth[pi m (a/M)/d*] T, with continuous endpoints")
    print("The finite value uses the meromorphic subtraction. It is not a full worldline coefficient.")


if __name__ == "__main__":
    main()
