"""Compare the public raw.py interface with the measured field expansions.

All calculations here use fractions. The input grows as a polynomial through
a^4 at b=1. After division by P, a path k -> n -> l has polynomial degree
at most 4 + (k-n) + 2*n + (l-n) <= 20, since k<=7 and l<=9.
Twenty-one exact interpolation points therefore suffice. These are auxiliary
polynomial arguments, not estimates of the accuracy at large spin.
"""
from __future__ import annotations
import argparse
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from raw import reduced, load

POINTS = tuple(F(j, 22) for j in range(1, 22))
# P = 1 + (-1/2+18 zeta(2))a^2 + (-1/8+9 zeta(2)-162 zeta(4))a^4 + O(a^6).
# In the field-table format, tags 3 and 5 denote zeta(2) and zeta(4).
SCALE = {(0,0): F(1), (2,0): F(-1,2), (2,3): F(18),
         (4,0): F(-1,8), (4,3): F(9), (4,5): F(-162)}


def lagrange(nodes):
    """Low five coefficients of every Lagrange cardinal polynomial."""
    table = []
    for a in nodes:
        p = [F(1)] + [F(0)]*4
        den = F(1)
        for other in nodes:
            if a != other:
                den *= a - other
                p = [(p[k-1] if k else 0) - other*p[k] for k in range(5)]
        table.append([v/den for v in p])
    return tuple(zip(*table))


def terms(rows, l):
    """Convert powers u=ia to the real E or W component for a real input."""
    for k, tag, value in rows:
        if (k+l) % 2 == 1:
            yield k, tag, (-1)**(k//2) * F(value)


def one_case(record, interpolation):
    q = F(record["q"])
    # The supplied settings have b=1 and rational M=1/sqrt(1-q^2).
    bfrac = 1 - q*q
    mass = F(isqrt(bfrac.denominator), isqrt(bfrac.numerator))
    if mass*mass*bfrac != 1:
        raise ValueError("A rational M is required for these field tables.")
    charge = q*mass

    def slot(l, species):
        return ("E_" if l % 2 else "W_") + species

    # The nonlinear calculation stores seed fields after fixing the
    # physical mass center. Boost both growth and measured moments.
    def forward(g, e):
        return mass*g + charge*e, charge*g + mass*e

    samples = []
    for a in POINTS:
        growth = {}
        for l in range(3, 10):
            growth[l] = {}
            for species in ("g", "e"):
                raw = record[species]["raw"][str(l)]
                if any(tag or k > 4 or l > 7 or (k+l)%2 != 1 for k, tag, v in raw):
                    raise ValueError("Unexpected growing-log support")
                value = sum((v*a**k for k, _, v in terms(raw, l)), F(0))
                growth[l][slot(l, species)] = value
            g, e = slot(l, "g"), slot(l, "e")
            growth[l][g], growth[l][e] = forward(growth[l][g], growth[l][e])
        row = reduced({"M": mass, "Q": charge, "a": a, "m": 3, "growth": growth})
        samples.append(row["ordinary_over_P"])

    total = 0
    for l in range(3, 10):
        for species in ("g", "e"):
            key = slot(l, species)
            channels = [{(k, tag): v for k, tag, v in terms(
                record[s]["moments"][str(l)], l)} for s in ("g", "e")]
            target = {}
            for idx in set(channels[0]) | set(channels[1]):
                boosted = forward(*(c.get(idx, F(0)) for c in channels))
                value = boosted[int(species == "e")]
                if value:
                    target[idx] = value
            values = [F(sample[str(l)][key][0]) for sample in samples]
            p = [sum(c*v for c, v in zip(row, values)) for row in interpolation]
            measured = {}
            for i, v in enumerate(p):
                for (k, tag), c in SCALE.items():
                    if i+k <= 4:
                        idx = (i+k, tag)
                        measured[idx] = measured.get(idx, F(0)) + c*v
            measured = {k:v for k,v in measured.items() if v}
            if measured != target:
                raise ArithmeticError(f"Mismatch at m=3, degree {l}, component {key}.")
            total += 1
    return total


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path, help="Results from reproduce.py --output records")
    records = parser.parse_args().records
    files = sorted(records.glob("*result_4_full.json"))
    if len(files) != 9:
        parser.error("Expected nine freshly generated field measurements.")
    interpolation = lagrange(POINTS)
    count = sum(one_case(load(file), interpolation) for file in files)
    if count != 126:
        raise ArithmeticError("Incomplete comparison.")
    print(f"PASS  raw.reduced reproduces all {count} entries through a^4.")


if __name__ == "__main__":
    main()

