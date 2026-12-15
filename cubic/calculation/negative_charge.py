"""Negative-charge control, with distinct incident species ratios at l=2 and l=4."""

from charged_cases import experiment


def negative_case():
    return experiment(17, -8, 15, (2, -1), (-3, 5))


if __name__ == "__main__":
    from reference import charged, static_table, transfer
    from fractions import Fraction as Q

    if not __debug__:
        raise SystemExit("Run without -O.")
    row = negative_case()
    alpha, k0 = charged(row, static_table())
    assert tuple(map(Q, row["alpha"])) == alpha
    assert alpha == (Q(290072, 273), -Q(2429096, 1365))
    for i in range(2):
        assert list(map(Q, row["beta"][i])) == transfer(k0[i], 15)
    print("Q/M = -8/17. Applied coefficients:", *alpha)
    print("Both response polynomials agree with the static transfer.")
