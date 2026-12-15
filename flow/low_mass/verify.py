"""Canonical audits of the low-mass-multipole tables and optional regeneration."""

import argparse
import collections
import csv
import functools
import itertools
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

import sympy as sy

import kerr_scan as ks
import static_stf as stf

ROOT = Path(__file__).resolve().parent
x, y, u = sy.symbols("x y u")
S = 1 - y * y
if not __debug__:
    raise RuntimeError("enable assertions")


def read(name):
    return json.loads((ROOT / name).read_text(encoding="utf-8"))


def poly(entries, variable=x):
    return sum(sy.Rational(c) * variable**i for i, c in enumerate(entries))


def mu(l, m):
    return (
        sy.factorial(l + m)
        * sy.factorial(l - m)
        / sy.factorial(l) ** 2
        / (sy.binomial(2 * l, l) / 2**l) ** 2
    )


@functools.lru_cache(None)
def H(l, m):
    # Real, signed-monomial angular function, with the azimuth stripped.
    p = sy.diff(sy.legendre(l, y), y, abs(m))
    return sy.expand(p / sy.LC(p, y)) * S ** sy.Rational(abs(m), 2)


@functools.lru_cache(None)
def matrix_element(b, l, m):
    if abs(m + b) > l:
        return sy.Integer(0)
    p = H(l, m)
    h = H(1, b)
    ratio = sy.cancel((b * h * sy.diff(p, y) - sy.diff(h, y) * m * p) / H(l, m + b))
    assert ratio.is_rational
    return ratio


def frames():
    expected = {
        pair
        for fam, status, tri, out in ks.grades()
        if status == "transverse"
        for pair in itertools.combinations(tri, 2)
        if abs(sum(m for l, m in pair)) == 1
    }
    selected = {}
    for row in read("frames.json"):
        pair = tuple(map(tuple, row["pair"]))
        (l, i), (k, j) = pair
        b = i + j
        p = poly(row["T"], u)
        r = poly(row["R"], u)
        c = poly(row["c"], u)
        r0 = r.subs(u, 0)
        assert abs(b) == 1
        if (l + k) % 2:
            assert r == 0 and c.subs(u, 0) == sy.Rational(row["c0"])
        else:
            assert p == 0 and sy.Rational(row["c0"]) == 0
            assert r0 == 2 * c.subs(u, 0)
        assert sy.Rational(row["T0"]) == p.subs(u, 0) == 0
        assert r0 == sy.Rational(row["Rlimit"])
        pred = 0
        if l == k:
            pred = -b * (i - j) * stf.h(l) * mu(l, j) * matrix_element(-b, l, i)
        assert r0 == pred, (pair, r0, pred)
        selected[pair] = r0
    assert expected == set(selected) and len(selected) == 23
    return selected


def roots(p):
    if p == 0:
        return []
    P = sy.Poly(p, x, domain=sy.QQ)
    exact = []
    for (a, b), n in P.intervals(inf=0, sup=1, eps=sy.Rational(1, 10**24)):
        if a == b and a in (0, 1):
            continue
        assert 0 < a <= b < 1 and n == 1
        exact.append((a, b))
    assert len(exact) <= 1
    # A second test uses Sturm root counts, removing any endpoint factors.
    while P.degree() > 0 and not P.eval(0):
        P = P.exquo(sy.Poly(x, x))
    while P.degree() > 0 and not P.eval(1):
        P = P.exquo(sy.Poly(x - 1, x))
    assert int(P.count_roots(0, 1)) == len(exact)
    return exact


def output_value(p):
    if p == 0:
        return "identically zero"
    intervals = roots(p)
    if not intervals:
        return "positive" if p.subs(x, sy.S.Half) > 0 else "negative"
    a, b = intervals[0]
    return f"{sy.sqrt((a + b) / 2).evalf(12)}"


def check(csv_path=None):
    cases = list(ks.grades())
    counts = collections.Counter((fam, status) for fam, status, tri, out in cases)
    assert counts == {
        ("2222", "zero"): 10,
        ("2222", "transverse"): 2,
        ("2233", "zero"): 51,
        ("2233", "odd_axial"): 8,
        ("2233", "transverse"): 20,
        ("2233", "direct"): 1,
        ("2224", "zero"): 33,
        ("2224", "transverse"): 15,
        ("2224", "direct"): 5,
    }
    expected = [r for r in cases if r[1] in ("direct", "transverse")]
    rows = read("mass.json")
    spinless = read("static.json")
    shifts = frames()
    assert len(expected) == len(rows) == len(spinless) == 43
    quartets = collections.defaultdict(dict)
    stats = collections.Counter()
    equator = collections.Counter()
    tilted = 0
    workbook = []
    for case, row, prior in zip(expected, rows, spinless):
        fam, status, tri, out = case
        l, m = out
        for r in (row, prior):
            assert (r["family"], tuple(map(tuple, r["applied"])), tuple(r["measured"])) == (
                fam,
                tri,
                out,
            )
        assert row["status"] == status
        norm = math.prod(math.factorial(v) for v in collections.Counter(tri).values())
        assert norm == row["norm"]
        is_eq = ks.equatorial(tri, out)
        assert is_eq == row["equatorial"]
        equator[fam] += int(is_eq)
        A = poly(row["alpha"])
        F = poly(row["folded"])
        # Each lower degree has its own radial transfer. The term at the
        # degree of the test must equal the isolated separated response.
        transfer = stf.h(l) * sy.prod(
            1 + x * (sy.Rational(m * m, j * j) - 1) for j in range(1, l + 1)
        )
        assert sy.expand(A * transfer - poly(row["pieces"][str(l)])) == 0
        assert F == sum(poly(v) for v in row["pieces"].values())
        assert (m == 1 and l == 2 and fam == "2224") == bool(row["pole"])
        if fam in ("2222", "2224"):
            base = (4 - 3 * x) * (1 + 3 * x)
            if fam == "2224":
                base *= x
            assert sy.cancel(F / base).is_rational
        if fam == "2224" and l == 4:
            assert A == 0
        static = stf.applied_alpha(tri, out) if fam == "2233" else sy.Integer(0)
        correction = 0
        for index, (k, a) in enumerate(tri):
            b = m - a
            if k == l and abs(b) == 1:
                pair = tri[:index] + tri[index + 1 :]
                correction += shifts[pair] * matrix_element(b, k, a) / sy.Integer(norm)
        assert static == sy.Rational(prior["static"])
        assert correction == sy.Rational(prior["tilt"])
        assert static + correction == sy.Rational(prior["corrected"]) == A.subs(x, 0)
        if correction:
            assert not is_eq
            tilted += 1
        for tag, p in (("alpha", A), ("folded", F)):
            result = "zero" if p == 0 else "root" if roots(p) else "steady"
            stats[fam, tag, result] += 1
            if status == "direct":
                assert result != "root"
        # Positive output representatives are converted to the signed test amplitudes.
        full = tuple(sorted(tri + ((l, -m),)))
        reverse = ks.reverse(full)
        if reverse < full:
            full, leg = reverse, (l, m)
        else:
            leg = (l, -m)
        assert leg not in quartets[full]
        quartets[full][leg] = leg[1] * mu(*leg) * norm * F
        if csv_path:
            workbook.append(
                [
                    fam,
                    status,
                    is_eq,
                    " ".join(f"({k},{a})" for k, a in tri),
                    f"({l},{m})",
                    norm,
                    sy.factor(A),
                    output_value(A),
                    sy.factor(F),
                    output_value(F),
                    static,
                    correction,
                    row["pole"],
                ]
            )
    assert tilted == 12 and equator == {"2222": 0, "2233": 8, "2224": 2}
    assert len(quartets) == 16
    for full, terms in quartets.items():
        assert set(terms) == {leg for leg in full if leg[1]}
        assert sy.expand(sum(terms.get(leg, 0) for leg in full)) == 0
    assert [
        stats[fam, tag, result]
        for fam in ("2222", "2233", "2224")
        for tag in ("alpha", "folded")
        for result in ("zero", "root", "steady")
    ] == [0, 0, 2, 0, 0, 2, 0, 7, 14, 0, 7, 14, 9, 0, 11, 7, 0, 13]
    if csv_path:
        with csv_path.open("w", encoding="utf-8", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(
                [
                    "degrees",
                    "scope",
                    "equatorial",
                    "inputs",
                    "output",
                    "input_factorial",
                    "alpha(x)",
                    "alpha_sign_or_root_chi",
                    "beta_solid/(2 i m chi)",
                    "solid_sign_or_root_chi",
                    "static_alpha",
                    "tilt_limit_shift",
                    "ordinary_dipole_pole",
                ]
            )
            w.writerows(workbook)
    print(
        "PASS: 145 classified, 43 radiative tests, 23 transverse pairs, 16 signed sums,"
        " 21 static STF checks, 12 tilt shifts, 7 reversals in the solid tests."
    )


def full(series):
    jobs = (
        ("kerr_frames.py", "frames.json"),
        ("kerr_static.py", "static.json"),
        ("kerr_scan.py", "mass.json"),
    )
    with tempfile.TemporaryDirectory(prefix="kerr_mass_") as tmp:
        for program, dataset in jobs:
            output = Path(tmp) / dataset
            cmd = [sys.executable, "-B", str(ROOT / program), "--output", str(output)]
            if series:
                cmd += ["--series", series]
            subprocess.run(cmd, check=True)
            assert json.loads(output.read_text(encoding="utf-8")) == read(dataset)
            print("Regenerated", dataset, flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--series")
    ap.add_argument("--csv", type=Path)
    args = ap.parse_args()
    check(args.csv)
    if args.full:
        full(args.series)
