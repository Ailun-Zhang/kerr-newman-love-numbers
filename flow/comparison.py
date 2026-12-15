"""Fixed output (6,6) on Kerr. Compare 226 and 244, then the earlier 224 term."""

from pathlib import Path
import argparse
import os
import sys
import subprocess
import sympy as sp

root = Path(__file__).resolve().parent


def weights():
    h, t, X, z = sp.symbols("h t X z")

    def weight(l):
        p = sp.legendre(l, sp.sqrt(1 - X**2) * (t + 1 / t) / 2)
        y = sp.cancel(p.expand().coeff(t, 2) / (1 - X**2))
        return sp.expand(y).coeff(X, l - 2)

    a, b, c = [weight(l) for l in (2, 4, 6)]
    assert (a, b, c) == (sp.Rational(3, 8), -sp.Rational(35, 32), sp.Rational(3465, 1024))
    alpha = -sp.Rational(53888, 8423415) + sp.Rational(8513408, 16081065) * h
    alt = -sp.Rational(128, 1137045) * (462 + 2921 * h)
    lead = -sp.Rational(32, 65) * a * a * b
    correction = sp.factor(a * a * c * alpha + a * b * b * alt)
    assert alpha.subs(h, sp.Rational(8841, 731621)) == 0
    assert alt.subs(h, 0) < 0 and alt.subs(h, 1) < 0
    assert lead == sp.Rational(63, 832)
    assert sp.factor(correction - (909623 * h - 229803) / 8712704) == 0
    floor = lead + correction.subs(h, 0)
    assert floor == sp.Rational(61419, 1244672)
    print("PASS weights", a, b, c, "partial sum", lead + z**2 * correction, "lower bound", floor)


def grow():
    sys.path.insert(0, str(root / "physical"))
    from direct import channels, u

    m, e = channels([(2, 2, "G"), (4, 2, "G"), (4, 2, "G")])
    assert not e.p.subs({3: 0})
    assert not (m + 128 * (462 - 2921 * u * u) / 1137045).p.subs({3: 0})
    print("PASS 244 to 66 directly from the four-dimensional metric, neutral limit")


def decay():
    sys.path.insert(0, str(root / "series"))
    from coupled_verify import experiment, Q, u, K

    levels = (2, 4, 4)
    running, tail = experiment(Q(1), Q(0), levels)
    a = -128 * (462 - 2921 * u * u) / 1137045
    assert not running[6]["E"] - a
    assert not tail[1] and not tail[0] + 2 * K(6, 6, 2) * a
    print("PASS 244 independent decay through step 17")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--part", choices=["grow", "decay"])
    args = parser.parse_args()
    if args.part:
        if args.part == "grow":
            grow()
        else:
            decay()
    else:
        weights()
        if args.full:
            for key in ("grow", "decay"):
                subprocess.run(
                    [sys.executable, "-B", str(Path(__file__).resolve()), "--part", key],
                    env={**os.environ, "DEPTH": "17"},
                    check=True,
                )
