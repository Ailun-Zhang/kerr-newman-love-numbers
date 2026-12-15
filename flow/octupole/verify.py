"""Check all three octupole zeros and the independent multipole calculations."""

import argparse
import itertools
import json
import os
from pathlib import Path
import subprocess
import sys
import sympy as sp
from octupole import forms

HERE = Path(__file__).resolve().parent


def read(filename):
    return json.loads((HERE / filename).read_text(encoding="utf8"))


def poly(values, u):
    return sum((sp.Rational(c) * u ** int(i) for i, c in values.items()), sp.Integer(0))


def check():
    # Take b=1. u=i a, q=Q/M. A and B give the two seed octupoles.
    q, u, a, b = sp.symbols("q u A B")
    x = -(u**2)
    dictionary = {"E": a, "V": b, "D": 4 * q * u**2 * a / 5}
    table = read("ten.json")
    assert set(table) == {"".join(i) for i in itertools.combinations_with_replacement("EVD", 3)}
    ag, be = [sp.Integer(0)] * 2, [sp.Integer(0)] * 2
    for label, (alpha, beta) in table.items():
        i = (3 - label.count("E")) % 2
        amplitudes = sp.prod(dictionary[j] for j in label)
        ag[i] += amplitudes * poly(alpha, u)
        be[i] += amplitudes * poly(beta, u)
    f, h = forms(q, x, a, b)
    assert sp.expand(ag[0] - 32 * a * f / 16891875) == 0
    assert sp.expand(ag[1] - 32 * h / 3378375) == 0
    common = 6 * u * sp.Rational(8, 105) * (1 + 8 * x) * (1 + 5 * x / 4)
    assert sp.expand(be[0] - common * ag[0]) == 0
    assert sp.expand(be[1] + common * sp.Rational(2, 5) * ag[1]) == 0
    print("All coefficients of the two exact cubic forms and their independent decays agree.")
    # Charged solutions with g=0, v=1, retaining every power of u.
    cases = read("decays31.json")
    assert set(cases) == {"20/101", "9/41", "3/5", "-8/17", "0"}
    for value, two in cases.items():
        charge = sp.Rational(value)
        mass = 1 / sp.sqrt(1 - charge**2)
        obs = (mass * (be[0] + charge * be[1]), mass * (be[1] + charge * be[0]))
        for target, numeric in zip(obs, two):
            assert (
                sp.expand(target.subs({a: -mass * charge, b: mass, q: charge}) - poly(numeric, u)) == 0
            )
    print("All five charged-orbit checks agree in both polarizations.")


def run(script):
    print("Running", script.name, flush=True)
    subprocess.run([sys.executable, "-B", str(script)], cwd=HERE, check=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--full", action="store_true", help="also solve all charged and seed nonlinear field equations"
    )
    args = parser.parse_args()
    check()
    run(HERE / "certify.py")
    if args.full:
        run(HERE.parent / "physical" / "charged31.py")
        run(HERE / "seed.py")
        run(HERE / "charged.py")
