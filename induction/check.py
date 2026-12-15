"""Exact upper-grade and boundary-condition tests for the stationary induction.

Run with Python 3.12 and python-flint 0.9.0. The angular and radial equations
are imported from the adjacent flow module. No saved result tables are read.
"""

from pathlib import Path
import os
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Run without -O so the field-equation checks are active.")

HERE = Path(__file__).resolve()
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parents[1] / "flow" / "series"))


def solve(legs, *, allow_final_log=False):
    """Fully polarize the quotient equations on every nonempty subset."""
    import electro as eq

    history = dict(eq.ebg)
    series = eq.Orbit(legs)
    roots = {}
    for mask in sorted(range(1, series.all + 1), key=int.bit_count):
        power, m = series.powers[mask], series.ms[mask]
        assert abs(m) >= 2
        spec = {}
        if mask.bit_count() == 1:
            ell, _, kind = legs[mask.bit_length() - 1]
            channel = kind.upper()
            assert channel in {"E", "B", "V", "W"}
            # E,B denote gravitational sum and difference. V,W are Maxwell.
            # A lower-case label uses the free decay root in the same basis.
            offset = 2 if channel in {"V", "W"} else 0
            sign = -1 if channel in {"B", "W"} else 1
            free = [{}, {}, {}, {}]
            free[offset][ell] = eq.one
            free[offset + 1][ell] = sign * eq.one
            spec = {0: tuple(free)}
        source = eq.field_eq(history, mask, eq.bare(), power, m)
        field, data = eq.solve0(source, power, m, spec)
        eq.verify(eq.field_eq(history, mask, field, power, m), (legs, mask))
        if mask != series.all or not allow_final_log:
            components = list(field[1:]) + [v for row in field[0] for v in row]
            assert not any(v.dL() for v in components), (legs, mask, data)
        roots[mask] = data
    return roots[series.all], len(roots)


def upper():
    """Both signs of m and all four chiral combinations occur in these tests."""
    import electro as eq

    assert eq.D == 1
    cases = [
        [(2, 2, "E"), (3, 3, "B"), (2, 2, "V"), (2, 2, "W")],
        [(2, -2, "V"), (3, -2, "E"), (2, -2, "E"), (2, -2, "B"), (2, -2, "W")],
        [(3, 2, "W"), (2, 2, "V"), (2, 2, "E"), (2, 2, "B"), (3, 3, "E"), (2, 2, "V")],
    ]
    checked = 0
    for legs in cases:
        assert sum(l - abs(m) for l, m, _ in legs) <= 1
        _, count = solve(legs)
        checked += count
    assert checked == 109
    print("PASS upper two grades on 109 subsets of orders 1 through 6")


def scope():
    import electro as eq

    assert eq.D == 6
    a, b = (2, 2, "E"), (5, 4, "E")

    def coefficient(legs, root, ell):
        data, _ = solve(legs, allow_final_log=True)
        real, partner, em, other = data[root]
        value = real[ell].dL()
        assert not value.dL() and not (value - partner[ell].dL())
        assert not em and not other
        return value

    # This grouping isolates the derivative with respect to one lower pair
    # datum on a four-label block, without changing the other two inputs.
    decay = coefficient([a, a, (6, 4, "e")], -9, 8)
    q, u = eq.Q, eq.u  # u = i a, neutral seed mass one
    expected = (
        q(194176, 4497129) * eq.one
        - q(44463801152, 32896498635) * u**2
        + q(43281152, 7677285) * u**4
    )
    assert not (decay - expected)
    print("PASS free lower decay, exact polynomial in spin")

    # Cross the static term to a growth test, including the full monic norm.
    growth = coefficient([a, a, (8, -8, "E")], 6, 6)
    static = growth.p.to_dict().get((0, 0, 0, 0), q(0))
    assert static == q(-136699904, 41759055)
    assert not (eq.ml(6, 4) * static + eq.ml(8, 8) * q(194176, 4497129))
    print("PASS static crossed normalization")

    one_pair = coefficient([a, a, (6, 4, "E")], 8, 8)
    two_pairs = coefficient([b, b, a], 10, 10)
    assert not (one_pair + q(48544, 61047) * eq.one)
    assert not (two_pairs - q(111712, 152145) * eq.one)
    print("PASS one excess-two insertion and two disjoint excess-one insertions")


def main():
    # The imported coefficient ring has a fixed truncation per process.
    if len(sys.argv) == 1:
        for job, depth in (("upper", "1"), ("scope", "6")):
            subprocess.run(
                [sys.executable, "-B", str(HERE), job],
                env={**os.environ, "DEPTH": depth},
                check=True,
            )
    elif sys.argv[1:] == ["upper"]:
        upper()
    elif sys.argv[1:] == ["scope"]:
        scope()
    else:
        raise SystemExit("Usage: python -B induction/check.py")


if __name__ == "__main__":
    main()
