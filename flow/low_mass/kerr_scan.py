"""Inventory of the three lowest pure-gravity quartets in stationary Kerr.

Use --series DIR to point to the companion flow/series modules. Run from
the package root or install this file below flow. Python >=3.10, python-flint,
sympy. Coefficients on the three input potentials are monomials. The test
row in the output uses the weighted transpose of the complete incident map.
folded = beta_solid / (2 i m chi), after removal of the complete future
wave and in units where M=1. x = chi^2 in the coefficient lists.
Low weights are kept separately. A vanishing *pair* azimuth or output
requires another boundary problem and is not computed.
"""

import argparse
import collections
import itertools
import json
import math
import os
import sys
import time
from pathlib import Path

if not __debug__:
    raise RuntimeError("enable assertions")

FAMS = ((2, 2, 2, 2), (2, 2, 3, 3), (2, 2, 2, 4))


def reverse(inputs):
    return tuple(sorted((l, -m) for l, m in inputs))


def grades():
    for fam in FAMS:
        for ell in sorted(set(fam)):
            ls = list(fam)
            ls.remove(ell)
            for ms in itertools.product(*(range(-l, l + 1) for l in ls)):
                tri = tuple(zip(ls, ms))
                if tri != tuple(sorted(tri)):
                    continue
                m = sum(ms)
                if m < 0 or m > ell or (m == 0 and tri < reverse(tri)):
                    continue
                forced = min([m] + [abs(x + y) for x, y in itertools.combinations(ms, 2)])
                if forced == 0:
                    status = "zero"
                elif any(l % 2 and not a for l, a in tri):
                    status = "odd_axial"
                elif forced == 1:
                    status = "transverse"
                else:
                    status = "direct"
                yield "".join(str(l) for l in fam), status, tri, (ell, m)


def equatorial(tri, out):
    return all((l - m) % 2 == 0 for l, m in tri + (out,))


def initialize(series, depth):
    os.environ["DEPTH"] = str(depth)
    candidates = [
        Path.cwd() / "flow/series",
        Path(__file__).resolve().parent / "series",
        Path(__file__).resolve().parent.parent / "series",
    ]
    if series:
        candidates = [Path(series)]
    path = next((d for d in candidates if (d / "solids.py").exists()), None)
    if not path:
        raise RuntimeError("use --series to point to the flow/series directory")
    sys.path.insert(0, str(path))
    global s, sy
    import solids as s
    import sympy as sy

    assert s.D == depth


def integer_polynomial(p, shift=0):
    x = sy.Symbol("x")
    assert not p or p.b == 0
    result = 0
    for (j, k, u, L), c in p.p.terms():
        j, k, n, L = map(int, (j, k, u - shift, L))
        assert j == k == L == 0 and n >= 0 and n % 2 == 0
        result += sy.Rational(str(c)) * (-x) ** (n // 2)
    return sy.Poly(result, x, domain=sy.QQ)


def project_both(field, l0, ell, m, adv):
    ps = tuple(s.project_all(field, l0, ell, m, "E", sg, adv) for sg in (-1, 1))
    for v in ps:
        s.test_ode(v, l0, ell, m, "E", adv)
    return ps


def scan(tri, out):
    ell, m = out
    degree = sum(l for l, _ in tri)
    assert s.D >= degree + ell + 1
    for (l1, m1), (l2, m2) in itertools.combinations(tri, 2):
        assert m1 + m2
        if abs(m1 + m2) == 1:
            assert s.D >= l1 + l2 + 2
    inputs = tuple((l, a, "E") for l, a in tri)
    norm = math.prod(math.factorial(n) for n in collections.Counter(tri).values())
    shift = 2 if m == 1 else 0

    # The forced m=1 output has two balance pivots that each divide by u.
    # Work over Q[u] by multiplying one labeled leg by u^2. This is
    # reversible in the punctured domain. Detect singular ordinary dipoles
    # separately. Sign and root tests use only the unscaled radiative logs.
    def incoming(l, a, b):
        nonlocal scale_next
        wave = s.solid(l, a, b)
        if scale_next:
            scale_next = False
            return s.scale_all(wave, s.u**shift)
        return wave

    scale_next = bool(shift)
    rec = s.solution(inputs, incoming=incoming)
    pole = 0
    if shift:
        dip = [s.decode(w.at(degree - 1), m).get(1, s.zero) for w in rec.fields[7][1:3]]
        pole = max([0] + [shift - int(k) for w in dip for (_, _, k, j), v in w.p.terms() if not j])
    logged = s.logpart(rec)
    assert all(not u.dL() for u in [*itertools.chain.from_iterable(logged[0]), *logged[1:]])
    test = s.solid(ell, -m, "E")
    reduced = s.zero
    entries = {}
    for l in range(max(m, 2), ell + 1):
        taps = project_both(test, ell, l, -m, 1)
        incidence = [s.co(w, ell, l) for w in taps]
        parity = 1 if (ell - l) % 2 == 0 else -1
        assert not incidence[0] - parity * incidence[1]
        if l == ell:
            assert not incidence[0] - s.one
        # Both signs of the radial projector on both gravitational partners.
        values = []
        for adv in (-1, 1):
            waves = project_both(logged, degree, l, m, adv)
            org = project_both(s.org(l, m, "E"), l, l, m, adv)
            for field, unit in zip(waves, org):
                growth = s.co(field, degree, l)
                assert not unit.at(0) - s.one
                tail = field - growth * s.z ** (degree - l) * unit
                assert not any(tail.at(n) for n in range(degree + l + 1))
                decay = tail.at(degree + l + 1)
                assert not decay + 2 * s.K(l, m) * growth
                values.append((growth, decay))
        for i in (1, 2, 3):
            sign = parity if i % 2 else 1
            assert all(not a - sign * b for a, b in zip(values[0], values[i]))
        A, B = values[0]
        # Both imaginary-parity amplitudes carry a factor i in real variables.
        contribution = parity * incidence[0] * B * s.ml(l, m) / s.ml(ell, m) / (2 * m)
        reduced += contribution
        entries[l] = integer_polynomial(contribution / norm, shift=shift + 1)
    alpha = integer_polynomial(A / norm, shift=shift)
    folded = integer_polynomial(reduced / norm, shift=shift + 1)
    return norm, alpha, folded, entries, pole


def coeffs(p):
    return [str(t) for t in p.all_coeffs()[::-1]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--series")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--depth", default=11, type=int)
    args = parser.parse_args()
    if args.depth < 11:
        parser.error("use at least 11 grades")
    initialize(args.series, args.depth)
    cases = list(grades())
    print(
        "Inventory",
        collections.Counter((fam, status) for fam, status, tri, out in cases),
        flush=True,
    )
    rows = []
    start = time.perf_counter()
    for fam, status, tri, out in cases:
        if status in ("zero", "odd_axial"):
            continue
        print(f"{len(rows) + 1:2d}", fam, status, tri, "->", out, end=" ", flush=True)
        norm, alpha, folded, pieces, pole = scan(tri, out)
        row = {
            "family": fam,
            "status": status,
            "applied": tri,
            "measured": out,
            "equatorial": equatorial(tri, out),
            "norm": norm,
            "pole": pole,
            "alpha": coeffs(alpha),
            "folded": coeffs(folded),
            "pieces": {str(l): coeffs(p) for l, p in pieces.items()},
        }
        rows.append(row)
        print(sy.factor(alpha.as_expr()), f"({time.perf_counter() - start:.1f} s)", flush=True)
    assert len(rows) == 43
    args.output.write_text(json.dumps(rows, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
