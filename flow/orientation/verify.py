"""Verify the orientation theorem from 27 seed fields and independent metric data."""

from pathlib import Path
import csv
import json
import argparse
import itertools
import subprocess
import sys

from mpmath import mp
import sympy as sy
from orientation import blocks, node, shared, response, polynomial, num

here = Path(__file__).resolve().parent
q, w, x, u, g, e = sy.symbols("q w x u g e")


def derive():
    """Insert the two physical dipole conditions before summing the cubic terms."""
    fields = json.loads((here / "kn_rows.json").read_text())
    factors = {
        "P": 1,
        "Q": w,
        "A": 1,
        "B": w,
        "W": 4 * q * u / 3,
        "G": g,
        "V": e,
        "D": 4 * u**2 * q * g / 5,
    }
    sums = [sy.zeros(2, 1), sy.zeros(2, 1)]
    count = [0, 0]
    for key, (polarization, terms) in fields.items():
        i = int(key[0] in "ABW")
        d = sy.prod(factors[c] for c in key)
        count[i] += 1
        d *= sy.Rational(1, 2) if key[0] == key[1] else 1
        sums[i][int(polarization == "V")] += d * sum(
            sy.Rational(p) * u ** int(n) for n, p in terms.items()
        )
    assert count == [9, 18]
    a, b = [row.expand().subs(u**2, -x).jacobian([g, e]) * sy.Rational(31185, 8) for row in sums]
    assert not a.has(u) and not b.has(u)
    r, j = map(sy.Matrix, blocks(q, w, x))
    for supplied, expected in ((r, a - 2 * b), (j, -a - 2 * b)):
        assert (supplied - expected).applyfunc(sy.expand).is_zero_matrix
    return r, j, a


def positive_box(p):
    """Return the minimum Bernstein coefficient after mapping both variables to [0,1]."""
    t, z = sy.symbols("t z")
    poly = sy.Poly(p.subs({q: 2 * t - 1, w: 2 * z - 1}), t, z)
    assert poly.degree(t) <= 2 and poly.degree(z) <= 4
    b = sy.binomial
    B = lambda k, i, a: b(k, i) * a**i * (1 - a) ** (k - i)
    data = []
    rebuilt = 0
    for i, k in itertools.product(range(3), range(5)):
        value = sum(v * b(i, c) * b(k, d) / (b(2, c) * b(4, d)) for (c, d), v in poly.terms())
        data.append(value)
        rebuilt += value * B(2, i, t) * B(4, k, z)
    assert sy.expand(rebuilt - poly.as_expr()) == 0
    assert min(data) > 0
    return min(data)


def exact():
    r, j, a = derive()
    d = r.det().expand()
    h = j.det().expand()
    assert sy.degree(d, x) == sy.degree(h, x) == 2
    bound = [
        positive_box(p) for p in [d.subs(x, 0), -d.subs(x, 1), *[h.coeff(x, i) for i in range(3)]]
    ]
    assert bound == [25829440, 48229500, 12920096, 413281352, 2378425500]
    assert (
        (r.subs({q: 0, w: 0}) - sy.diag(112 * (56 - 179 * x), 40 * (114 + 899 * x)))
        .applyfunc(sy.expand)
        .is_zero_matrix
    )
    assert (
        (j.subs({q: 0, w: 0}) - sy.diag(784 * (4 + 101 * x), 16 * (279 + 2000 * x)))
        .applyfunc(sy.expand)
        .is_zero_matrix
    )
    assert (
        sy.factor(
            (j * sy.Matrix([1, w]))[0]
            - 4 * (3960 * q * w * x + 2479 * w * w * x + 74 * w * w + 19796 * x + 784)
        )
        == 0
    )
    for name, matrix, factor, sgn in [("axial", r, 5280, -1), ("sectoral", a, -396, 1)]:
        left, right = matrix * sy.Matrix([1, w])
        f = polynomial(q, w, name)
        assert sy.expand(sy.resultant(left, right, x) - factor * f) == 0
        assert positive_box(left.subs(x, 0)) and positive_box(-left.subs(x, 1))
        assert positive_box(sgn * f.diff(w)) > 0
        end = -33 * (353 + 368 * q) if name == "axial" else 165 * (281 - 60 * q)
        assert sy.expand(f.subs(w, 1) - end) == 0
        assert sy.expand(f.subs(w, -1) + end.subs(q, -q)) == 0
    print("PASS 27 seed fields to both blocks. Five exact Bernstein minima:", bound)


def samples():
    mp.dps = 70
    zero = mp.mpf("1e-54")
    for charge in ("0", "-1/2", "1/5", "3/5", "353/368", "-353/368", "0.99", "-0.99999"):
        for ratio in ("0", "-1", "1", "1/5", "-1/2"):
            s, chi, G, E = node(charge, ratio)
            assert 0 < s < 1
            out = response(charge, chi, ratio, G, E)
            assert max(abs(h) for k in out.values() for h in k) < zero
        for shape in ("axial", "sectoral"):
            root = shared(charge, shape)
            if root is None:
                assert shape == "axial" and abs(num(charge)) > num("353/368")
                continue
            s, chi, rho = root
            assert abs(rho) <= 1 and abs(s) < 1
            assert not num(charge) or (rho * num(charge) > 0) == (shape == "sectoral")
            for phase in [1, 1j] if shape == "sectoral" else [1]:
                out = response(charge, chi, rho, phase, rho * phase, -2 if shape == "axial" else 0)
                assert max(abs(h) for k in out.values() for h in k) < zero
    for chi in (mp.mpf(0), mp.sqrt(num("56/179")), num("0.9"), num("-0.13")):
        y = chi**2
        p = (1 + 8 * y) * (1 + 5 * y / 4)
        t = 3 * mp.pi * chi * p / mp.tanh(3 * mp.pi * chi / mp.sqrt(1 - y)) if chi else 1
        for phase in [1, 1j, mp.mpc(3, 2)]:
            out = response(0, chi, 0, phase, 0)
            a = phase.real * (56 - 179 * y) + 1j * phase.imag * (28 + 707 * y)
            assert abs(out["k_res"][0] * (num("3/8") ** 2) - num("16/51975") * t * a) < zero
            assert (
                abs(out["beta"][0] * (num("3/8") ** 2) - num("16/51975") * 6j * chi * p * a) < zero
            )
            assert not out["k_res"][1]
    print(
        "PASS neutral quadratures, both spin signs and charge signs, common input ratios at both endpoints"
    )


def metric_check():
    """The comparison uses independently computed held-out charge pairs."""
    points = here.parent / "physical" / "kn_4d_points.csv"
    with points.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 36
    err = []
    for line in rows:
        s, chi, g, e = node(line["q"], line["rho2"])
        err.extend(
            [abs(s - num(line["s"])), abs(chi - num(line["chi"])), abs(e - g * num(line["rho3"]))]
        )
    assert max(err) < mp.mpf("1e-24"), max(err)
    print(
        "PASS independent 4D data on 36 slices, maximum absolute discrepancy", mp.nstr(max(err), 4)
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="also rerun field recursions")
    args = parser.parse_args()
    exact()
    samples()
    metric_check()
    if args.full:
        for name in ["seed.py", "charged.py"]:
            subprocess.run([sys.executable, "-B", str(here / name)], check=True)
