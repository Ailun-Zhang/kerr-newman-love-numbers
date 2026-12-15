"""Check every numeric column of direct_cubic.csv against the charged Einstein-Maxwell solutions."""

from fractions import Fraction
from pathlib import Path
import csv
import json

HERE = Path(__file__).resolve().parent


def points():
    cases = json.loads((HERE.parent / "cubic/data/charged.json").read_text(encoding="utf-8"))
    for row in cases:
        if row["v"] != ["0", "1"] or row["w"] != row["v"]:
            continue
        mass = row["M"]
        a = Fraction(mass, 2)

        def imaginary(coefficients):
            series = list(map(Fraction, coefficients))
            assert not any(series[::2])
            return (
                sum(c * a**j * (-1) ** ((j - 1) // 2) for j, c in enumerate(series) if j % 2) / mass**15
            )

        yield (Fraction(row["Q"], mass), a / mass, *map(imaginary, row["beta"]))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    with (HERE / "direct_cubic.csv").open(encoding="utf-8", newline="") as f:
        data = csv.reader(f)
        assert next(data) == ["Q_over_M", "a_over_M", "Im_beta_G_over_M15", "Im_beta_E_over_M15"]
        tab = [tuple(map(Fraction, line)) for line in data]
    assert len(tab) == 4 and sorted(points()) == tab
    print("All eight charged points agree with the four field solutions.")
