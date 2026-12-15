"""The transverse dipole at nonzero spin. b = 1 and u = i a.

The helper assumes positive-degree prescribed legs with analytic spin data.
The transverse pair must reach k=-2. A general homogeneous-decay input may
need Laurent powers of u and is outside this particular implementation."""

from orbit import F, U, h0, mat, s, sym, z, zero
from recur import H, decode


def constraints(rhs, k, m):
    v = -decode((s * rhs[0][1]).dy() - m * rhs[0][2] / s, m).get(1, zero)
    curl = decode(rhs[0][2].dy() - m * rhs[0][1], m).get(1, zero)
    tr = decode(s * rhs[1][1] - rhs[2][2] / s, m).get(1, zero)
    return tr - (k + 3) * v - v.dL(), curl


def divu(v):
    result, rem = divmod(v.p, U)
    assert not rem, (v, "non-analytic stationary limit")
    return F(result, v.b)


def low_grade(res, n, d, m, k):
    # Returned field is added before the ordinary metric and scalar solve.
    if k in (0, -1):
        rhs = sym(lambda i, j: -res[0][i][j].at(n))
        f, curl = constraints(rhs, k, m)
        if k == 0:
            assert not (curl or f.dL())
            v1 = v2 = -f / 12
        else:
            assert not (f or curl.dL())
            v1 = divu(curl) / (6 * m)
            v2 = -v1
        return (
            mat(lambda i, j: zero),
            H(1, m) * v1 * z ** (d - 1),
            H(1, m) * v2 * z ** (d - 1),
            zero,
            zero,
        )
    assert k == -2
    g, gb = (decode(v.at(n), m).get(1, zero) for v in res[1:3])
    assert not (g.dL() or gb.dL())
    a = (g + gb) / 6
    b = divu(g - gb) / (6 * m)
    h = H(1, m)
    # Regular metric part of L_{log x (a translation + b rotation)} gamma.
    X = [
        a * h * z ** (d + 1),
        a * s * h.dy() * z ** (d + 1) + b * m * h * z**d,
        -a * m * h / s * z ** (d + 1) - b * h.dy() * z**d,
    ]
    W = [X[i] * h0[i][i] for i in range(3)]
    return (
        sym(lambda j, k: (W[j] if k == 0 else zero) + (W[k] if j == 0 else zero)),
        zero,
        zero,
        zero,
        zero,
    )

