"""Nonrotating cubic reference from the earlier RN static vertex.

Use the six supplied rational entries by default. Only reproduce_static() needs
a separate checkout of the published program and its SymPy dependency.
"""

import json
from fractions import Fraction as Q
from pathlib import Path
import sys

DATA = Path(__file__).resolve().parents[1] / "data"
LABELS = ("GGG", "EEG", "GEE", "GGE", "GEG", "EEE")
H6 = (Q(1024, 1486485), -Q(640, 1486485))


def read(name, data=DATA):
    return json.loads((Path(data) / name).read_text(encoding="utf-8"))


def static_table(data=DATA):
    table = read("static.json", data)
    assert set(table) == set(LABELS)
    assert H6[1] / H6[0] == -Q(5, 8)
    for name, row in table.items():
        assert Q(row["decay"]) == H6[name.count("E") % 2] * Q(row["growth"])
    return table


def neutral(v, table, quantity="growth"):
    """v=(g2,e2,g4,e4). The mixed coefficient includes both orderings."""
    g, e, h, f = map(Q, v)
    terms = (g * g * h, e * e * h, g * e * f, g * g * f, g * e * h, e * e * f)
    answer = [Q(0), Q(0)]
    for name, power in zip(LABELS, terms):
        answer[name.count("E") % 2] += power * Q(table[name][quantity])
    return tuple(answer)


def charged(row, table):
    M, q, b = (Q(row[name]) for name in ("M", "Q", "b"))
    assert 0 < b <= M and b * b == M * M - q * q

    def boost(pair, sign):
        x, y = map(Q, pair)
        return (M * x + sign * q * y) / b, (sign * q * x + M * y) / b

    incident = boost(row["v"], -1) + boost(row["w"], -1)

    def vector(which, power):
        return tuple(b**power * v for v in boost(neutral(incident, table, which), 1))

    return vector("growth", 2), vector("decay", 15)


def transfer(k, b):
    """Return the predicted 16 coefficients in u=i a, including zero orders."""
    h = [Q(0)] * 16
    h[1] = 12 * k / b
    for j in range(1, 6):
        for n in range(15, 1, -1):
            h[n] += Q(j * j - 36, j * j * b * b) * h[n - 2]
    return h


def reproduce_static(path):
    """Evaluate the six static inputs in a trusted copy of the previous RN package."""
    path = Path(path).resolve()
    if not all((path / f).is_file() for f in ("response.py", "radial_kernel.py")):
        raise SystemExit(
            "--prior needs the earlier route_a folder containing response.py and radial_kernel.py"
        )
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(path))
    import response as kernel

    assert Path(kernel.__file__).resolve() == path / "response.py"
    # Real parts of monic solid harmonics. Angular average and the response
    # normalization are those of Zhang's route A.
    x, y, z = kernel.x, kernel.y, kernel.z
    y22 = x * x - y * y
    y42 = y22 * (z * z - kernel.r2 / 7)
    y66 = x**6 - 15 * x**4 * y**2 + 15 * x**2 * y**4 - y**6
    table = {}
    for labels in LABELS:
        legs = [(l, k, h) for l, k, h in zip((2, 2, 4), labels, (y22, y22, y42))]
        species = "E" if labels.count("E") % 2 else "G"
        # cos(2phi)^3 contains one quarter cos(6phi). Divide by 2! only
        # for identical labeled quadrupoles.
        value = 4 * kernel.seed_kernel((6, species, y66), tuple(legs))
        if labels[0] == labels[1]:
            value /= 2
        alpha = value / kernel.legendre_ratio(6, species)
        table[labels] = {"growth": str(Q(str(alpha))), "decay": str(Q(str(value)))}
    return table
