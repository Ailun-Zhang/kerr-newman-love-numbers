"""Evaluate the first three radial grades separately at charge ratios 0 and 3/5."""

from charged_cases import experiment


def upper_cases():
    for M, Qc, b in ((1, 0, 1), (5, 3, 4)):
        for v, w in (((1, 0), (1, 1)), ((0, 1), (1, 1)), ((1, 1), (1, 1)), ((0, 1), (0, 1))):
            yield experiment(M, Qc, b, v, w, upper_only=True)


if __name__ == "__main__":
    from reference import charged, static_table
    from fractions import Fraction as Q

    if not __debug__:
        raise SystemExit("Run without -O.")
    table = static_table()
    for row in upper_cases():
        assert tuple(map(Q, row["alpha"])) == charged(row, table)[0]
        print("No applied logs at deficits 0 or 1.", row)
