"""Exact checks for the cubic 2246 tidal response. Run with Python 3.10 or newer."""

from pathlib import Path
from fractions import Fraction as Q
from decimal import Decimal, localcontext
import argparse
import sys

if not __debug__:
    raise SystemExit("Run without -O. The exact identities use Python assertions.")

ROOT = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / "calculation"))

from reference import DATA, H6, read, static_table, charged, transfer, reproduce_static
from green2246 import main as green
from recurrence import audit
from rebuild import regenerate


def physical_checks():
    """Compare measured physical log coefficients with the earlier static response."""
    table = static_table()
    upper = read("upper.json")
    assert len(upper) == 8
    assert {(row["M"], row["Q"]) for row in upper} == {(1, 0), (5, 3)}
    assert len({(row["M"], *row["v"], *row["w"]) for row in upper}) == 8
    for row in upper:
        alpha, _ = charged(row, table)
        assert alpha == tuple(map(Q, row["alpha"]))
    print("Eight upper-mode tests. The first applied wave is at deficit 2.")
    cases = read("charged.json")
    assert len(cases) == 8
    expected = {(25, 7), (37, 12), (13, 5), (5, 3), (17, -8)}
    assert {(row["M"], row["Q"]) for row in cases} == expected
    assert len({(row["M"], row["Q"], *row["v"], *row["w"]) for row in cases}) == 8
    negative = next(case for case in cases if case["Q"] < 0)
    assert negative["v"] == ["2", "-1"] and negative["w"] == ["-3", "5"]
    assert tuple(map(Q, negative["alpha"])) == (Q(290072, 273), -Q(2429096, 1365))
    observed_signs = {}
    for case in cases:
        alpha, k0 = charged(case, table)
        assert alpha == tuple(map(Q, case["alpha"]))
        assert len(case["beta"]) == 2
        for s in (0, 1):
            series = list(map(Q, case["beta"][s]))
            assert len(series) == 16 and series == transfer(k0[s], case["b"])
            assert not any(series[::2]) and not any(series[12:])
        q = Q(case["Q"], case["M"])
        if case["v"] == case["w"] == ["0", "1"]:
            # Divide the observed linear-in-u terms by F/a at a=0.
            f = 12 * case["M"] ** 4 * H6[0] * case["b"] ** 10 / 1365
            signs = tuple(Q(row[1]) / f for row in case["beta"])
            assert signs == (q * (1142 * q * q - 115), 672 * q**4 + 430 * q * q - 75)
            observed_signs[q] = tuple("+" if z > 0 else "-" for z in signs)
    assert observed_signs == {
        Q(7, 25): ("-", "-"),
        Q(12, 37): ("+", "-"),
        Q(5, 13): ("+", "+"),
        Q(3, 5): ("+", "+"),
    }
    print("Eight charged solutions. Both response polynomials and the applied coefficients match.")
    for q, signs in sorted(observed_signs.items()):
        print(f"  Q/M = {str(q):>5}    signs of beta/i at positive spin     {signs[0]}  {signs[1]}")
    with localcontext() as context:
        context.prec = 45
        g = (Decimal(115) / 1142).sqrt()
        e = ((Decimal(386500).sqrt() - 430) / 1344).sqrt()
        assert Decimal(7) / 25 < g < Decimal(12) / 37 < e < Decimal(5) / 13
        print(f"Nontrivial charge zeros |Q/M| = {g:.12f} and {e:.12f}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    variant = p.add_mutually_exclusive_group()
    variant.add_argument(
        "--full", action="store_true", help="Regenerate all field tables in a temporary directory."
    )
    variant.add_argument(
        "--charged", action="store_true", help="Regenerate only the charged and upper-mode tests."
    )
    variant.add_argument(
        "--sources",
        action="store_true",
        help="Regenerate only the neutral source and lower-mode tables.",
    )
    p.add_argument(
        "--prior",
        type=Path,
        metavar="ROUTE_A",
        help="Also evaluate the six static inputs in Zhang's earlier program.",
    )
    args = p.parse_args()
    green()
    audit()
    physical_checks()
    if args.prior:
        assert reproduce_static(args.prior) == static_table()
        print("All six static growth and decay coefficients agree with the earlier RN calculation.")
    if args.full:
        regenerate(DATA)
    elif args.charged:
        regenerate(DATA, ["upper", "charged"])
    elif args.sources:
        regenerate(DATA, ["sources", "decaying", "growing", "incident"])
    print("All requested cubic checks passed.")


if __name__ == "__main__":
    main()
