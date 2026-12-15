"""Determine the two polar dipole constants of a (3,1) wave from compatibility."""

from indicial import *


def support(res, n, d, m, ellmax, fixed):
    """Use the next radial grade to fix a free dipole column at k=1 or -1.

    The first pivot determines the acceleration of the stationary chart.
    The second fixes a coordinate displacement by disallowing a log
    translation. Neither step prescribes a decaying dipole moment.
    """
    k = d - n
    assert d == 3 and m == 1 and k in (-1, 1) and n < D
    key = (1, 0) if k == 1 else (1, 3)

    def trial(c):
        row = solve(level(res, n), k, m, ellmax, {**fixed, key: {(0, 0): c}})[0]
        return level(plus(res, eq(scale(row, z**n), d, m)), n + 1)

    r0, r1 = trial(0), trial(1)
    columns = cols(k - 1, m, ellmax + 1, False)
    rows = sorted(
        {(i, j) for _, _, col in columns for i, j, a, b in col}
        | {(i, j) for tab in (r0, r1) for i, j, a, b in tab}
    )
    pos = {v: i for i, v in enumerate(rows)}
    mat = f.fmpq_mat(len(columns), len(rows))
    for h, (_, _, col) in enumerate(columns):
        for (i, j, a, b), val in col.items():
            assert not (a or b)
            mat[h, pos[i, j]] = val
    rref, rank = mat.rref()
    pivots = [next(j for j in range(len(rows)) if rref[i, j]) for i in range(rank)]

    def project(tab):
        polynomials = [ctx.constant(0) for _ in rows]
        for (i, j, a, b), val in tab.items():
            polynomials[pos[i, j]] += val * U**a * Q**b
        return [
            polynomials[j]
            - sum(
                (rref[i, j] * polynomials[h] for i, h in enumerate(pivots) if rref[i, j]),
                ctx.constant(0),
            )
            for j in range(len(rows))
            if j not in pivots
        ]

    value = None
    for f0, f1 in zip(project(r0), project(r1)):
        if f0 == f1:
            assert not f0
            continue
        val, remainder = divmod(-f0, f1 - f0)
        assert not remainder and (value is None or val == value)
        value = val
    assert value is not None
    print("Balanced dipole", key, "at power", k, value, flush=True)
    return {key: {(int(a), int(b)): val for (i, j, a, b), val in value.terms()}}
