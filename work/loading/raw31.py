"""The three independent terms of the crossed electric 31 moment, on Kerr."""
from pathlib import Path
import sys
import importlib.util

if not __debug__:
    raise RuntimeError("Enable Python assertions")
sys.dont_write_bytecode = True
spec = importlib.util.spec_from_file_location(
    "work_octupoles", Path(__file__).resolve().parents[1] / "check.py")
w = importlib.util.module_from_spec(spec)
spec.loader.exec_module(w)


def at_three_fifths(poly):
    """Return coefficient divided by i at u = 3 i/5."""
    assert not poly.b
    value = w.Q(0)
    for (iz, iy, n, ilog), c in poly.p.terms():
        assert iz == iy == ilog == 0 and n % 2 == 1
        value += c * (-1)**int((n-1)//2) * w.Q(3, 5)**int(n)
    return value


def main():
    pos = w.growth_log((1, 1, 1))
    neg = w.growth_log((1, 1, -3))
    # Both signs and both chiralities are checked in project(). Read the
    # first independent power from the subtracted field in each case.
    direct = w.project(pos, 3, 3)[1] / 6
    octupole = w.project(neg, -1, 3)[1] / 2
    # W in the projection is i times the physical magnetic amplitude.
    # Thus (5a/3) Wphys = -(5u/3) W, and -3 a^2 = 3 u^2.
    magnetic = -(5*w.u/3) * w.project(neg, -1, 2)[3] / 2
    dipole = 3*w.u**2 * w.project(neg, -1, 1)[1] / 2
    crossed = octupole + magnetic + dipole
    assert direct and not (crossed + 15*direct)
    print("At M=1, chi=3/5, raw coefficients divided by i:")
    for name, v in (("direct", direct), ("cross 31", octupole),
                    ("cross 21 magnetic", magnetic), ("cross 11", dipole),
                    ("cross sum", crossed)):
        print(name, at_three_fifths(v))
    assert at_three_fifths(direct) == w.Q(13305805056, 8553466796875)
    assert at_three_fifths(crossed) == -w.Q(39917415168, 1710693359375)
    print("PASS  B_cross + 15 B_direct = 0 as a polynomial in spin")


if __name__ == "__main__":
    main()
