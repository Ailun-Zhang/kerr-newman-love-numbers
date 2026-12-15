"""Second-frequency logarithm from the four-dimensional vacuum equations.

Run as a standalone script with Python, python-flint, and the repository's
flow/physical modules. No Teukolsky equation is used in the dynamic solve.
The Kerr static decay through the fifth inverse power is matched first.
Signature +--- in this solver. M=1, u=i*a, z=1/r, q=i*omega*r, m=2.
"""

import argparse
from functools import lru_cache
import os
from pathlib import Path
import sys

if __name__ != "__main__":
    raise ImportError("Run metric.py as a standalone check.")
if not __debug__:
    raise RuntimeError("Run without -O.")
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--repository", type=Path, default=Path(__file__).resolve().parents[1])
args = parser.parse_args()
sys.path.insert(0, str(args.repository / "flow" / "physical"))
sys.dont_write_bytecode = True
os.environ["KN_RADIAL_DEPTH"] = "7"
os.environ["USE_Q"] = "0"
os.environ.pop("USE_U", None)
import geom as ge
import indicial as ii
from indicial import (
    F,
    I,
    M,
    Q,
    W,
    Z,
    basis,
    bg,
    c,
    christ,
    ctx,
    empty,
    eq,
    f,
    g,
    generator,
    gi,
    invpair,
    level,
    mat,
    mm,
    mulm,
    negm,
    plus,
    q,
    s,
    scale,
    shape,
    solve,
    tr,
    unit,
    zero,
    z,
    addm,
)

FQ = f.fmpq
assert not ge.charge and ge.spin.p == ge.U and ge.D == 7


def trim(poly):
    """Truncate in inverse radius and in the frequency marker."""
    if poly and poly.degrees()[0] > 7:
        poly = poly % M
    if poly and poly.degrees()[3] > 2:
        poly = poly % (Q**3)
    return poly


def derivative(value, degree, index, m, log=False):
    """Act on r^degree z^k q^n, with the usual angular factors stripped."""
    if log:
        return value if index == 1 else zero
    if not value:
        return zero
    if index == 0:
        return -q * value if m else zero
    if index == 1:
        poly = value.p
        return F(degree * poly - Z * poly.derivative(0) + Q * poly.derivative(3), value.b)
    if index == 2:
        return value.dy() - m * c * value / s
    return m * value


# Isolated process. USE_Q=0 has already disabled electric charge in the
# exact background. The unused formal variable now counts i*omega*r.
ge.der = derivative
ge.trim = trim


def at_order(field, k, n):
    return {(i, a, j, 0): coeff for (i, a, j, b), coeff in level(field, k, False).items() if b == n}


def log_source(field, degree=2, m=2):
    """Derivative of the operator w.r.t. radial degree, exact for a quadratic."""
    return scale(plus(eq(field, degree + 1, m), scale(eq(field, degree - 1, m), -1)), FQ(1, 2))


def free_mode(ell, m):
    return generator("g", ell, m) if (ell - m) % 2 == 0 else shape(4, ell, m)


@lru_cache(None)
def columns(k, m, ellmax, log):
    """Vacuum indicial matrix, including growing and decaying logarithms."""
    out = []
    for (ell, j), wave in basis(m, ellmax):
        if j < 6:
            out.append(((ell, j), wave, at_order(eq(wave, k, m), 0, 0)))
    ell = k if k >= m else -k - 1
    if log and ell >= m:
        mode = free_mode(ell, m)
        assert not at_order(eq(mode, k, m), 0, 0)
        out.append(((ell, "g"), mode, at_order(log_source(mode, k, m), 0, 0)))
    return out


ii.cols = columns


def solve_metric(b, homogeneous):
    """h_tt=-r^2 Y22. b times the axial raw column has c=4b in README.md."""
    reg, lg = empty(), empty()
    res, rlog = empty(), empty()
    for k in range(8):
        for n in range(3):
            power = 2 + n - k
            ellmax = max(4, 2 + n + k)
            fixed = {}
            if power >= 2:
                name = (power, 4 if power % 2 else 0)
                val = -1 if (k, n) == (0, 0) else b if (k, n) == (0, 1) else 0
                fixed[name] = {(0, 0): FQ(val)} if val else {}
            elif power <= -3:
                ell = -1 - power
                name = (ell, 4 if ell % 2 else 0)
                fixed[name] = {
                    (i, 0): FQ(value) for i, value in homogeneous.get((k, n), {}).items()
                }
            src_log = at_order(rlog, k, n)
            if src_log:
                sol, free, _, more = solve(
                    src_log, power, 2, ellmax, {key: {} for key in fixed}, False
                )
                assert not (free or more)
                term = scale(sol, z**k * q**n)
                lg = plus(lg, term)
                rlog = plus(rlog, eq(term, 2, 2))
                res = plus(res, log_source(term))
            sol, free, _, newlog = solve(at_order(res, k, n), power, 2, ellmax, fixed, True)
            assert not free
            term = scale(sol, z**k * q**n)
            reg = plus(reg, term)
            res = plus(res, eq(term, 2, 2))
            if newlog:
                assert set(newlog) == {"g"}
                ell = power if power >= 2 else -power - 1
                term = scale(free_mode(ell, 2), z**k * q**n * newlog["g"])
                lg = plus(lg, term)
                rlog = plus(rlog, eq(term, 2, 2))
                res = plus(res, log_source(term))
            assert not at_order(res, k, n)
            assert not at_order(rlog, k, n)
    # Recompute all ten components from the final fields and check every
    # retained grade of both the ordinary powers and the single logarithm.
    assert not any(term for row in plus(eq(reg, 2, 2), log_source(lg))[0] for term in row)
    assert not any(term for row in eq(lg, 2, 2)[0] for term in row)
    return reg[0], lg[0]


def equator(value):
    return F(ctx.from_dict({(i, 0, k, t): v for (i, j, k, t), v in value.p.terms() if not j}))


def projected_riemann(d, field, inverse, first):
    """R_{i y j y} on the equator y=cos(theta)=0, y index numbered 2."""
    m = 2 if d else 0

    def dd(i, j, k, l):
        deg = d + W[i] + W[j]
        return derivative(derivative(field[i][j], deg, k, m), deg - 1 + W[k], l, m)

    def curvature(i, j):
        if i == 2 or j == 2:
            return zero
        res = (dd(i, 2, j, 2) + dd(2, j, i, 2) - dd(2, 2, i, j) - dd(i, j, 2, 2)) / 2

        def product(up, a, b):
            return sum(
                (
                    up[h][k] * (a[h][2][j] * b[k][i][2] - a[h][2][2] * b[k][i][j])
                    for h in I
                    for k in I
                ),
                zero,
            )

        base = bg[3]
        if d:
            res += (
                product(inverse, base, base) + product(gi, first, base) + product(gi, base, first)
            )
        else:
            res += product(gi, base, base)
        return equator(res)

    return mat(curvature)


def trace_product(left, right):
    return tr(left, mat(lambda i, j: right[j][i]))


def ring(field):
    """Linear curvature-ring variation from the metric.

    The fixed-radius displacement multiplies the derivative of the
    identically zero background X. Tangential changes of the radial normal
    vanish since B_ri=0 at zeroth order for i other than the radial index.
    """
    raw0 = projected_riemann(0, g, gi, bg[3])
    b0 = mulm(raw0, -equator(gi[2][2]))
    g0 = mat(lambda i, j: equator(gi[i][j]))
    g1 = negm(mm(g0, mm(mat(lambda i, j: equator(field[i][j])), g0)))
    c0 = mm(g0, b0)
    assert -c0[1][1].p == Z
    c0z = mat(lambda i, j: F(c0[i][j].p // Z))
    assert trace_product(c0z, c0z).p == 6
    raw1 = projected_riemann(2, field, negm(invpair(gi, field)), christ(field, 2, 2))
    b1 = addm(mulm(raw1, -g0[2][2]), mulm(raw0, -g1[2][2]))
    c1 = addm(mm(g0, b1), mm(g1, b0))
    return -2 * c1[1][1] - trace_product(c0z, c1) / 3


def check_case(b, extra=None, shift=FQ(0)):
    # Fixed by the static ring on Kerr, including the absorptive component.
    anchor = {1: FQ(16, 15), 2: FQ(80, 21) + shift, 3: -FQ(16, 5), 4: -FQ(4, 27)}
    power, log = solve_metric(b, {(5, 0): anchor, **(extra or {})})
    inc = ring(power)
    lng = ring(log)
    # A derivative acting on ln r creates an ordinary power. Its earliest
    # radial grades are q^1 z^6 or q^2 z^2, so it cannot combine with another
    # log to affect q^2 z^7. Only the single-log variation is required.
    assert inc.p[(0, 0, 0, 0)] == 1
    static = F(
        ctx.from_dict({idx: value for idx, value in inc.p.terms() if idx[3] == 0 and idx[0] <= 5})
    )
    assert static.p[(5, 0, 2, 0)] == -FQ(4, 3) - shift
    assert static.p[(5, 0, 1, 0)] == -FQ(16, 15)
    assert static.p[(5, 0, 3, 0)] == FQ(16, 5)
    assert static.p[(5, 0, 4, 0)] == 0
    inv, err = unit, unit - inc
    for _ in range(4):
        inv *= unit + err
        err *= err
    assert not err
    result = (inv * lng * (1 - 2 * z) ** 2).p
    # q^n z^(5+n) u^j -> (i omega)^n (i a)^j r^-5.
    # Restrict the complex logarithm to its real part for real a,omega.
    lin = {
        int(j): v * (-1) ** ((1 + j) // 2)
        for (k, _, j, n), v in result.terms()
        if (k, n) == (6, 1) and j % 2
    }
    quad = {
        int(j): v * (-1) ** ((2 + j) // 2)
        for (k, _, j, n), v in result.terms()
        if (k, n) == (7, 2) and j % 2 == 0
    }
    assert lin == {1: -FQ(64, 15), 3: -FQ(64, 5)}
    assert quad == {
        0: FQ(64, 15),
        2: FQ(64, 135) * (107 - 96 * b) + FQ(428, 105) * shift,
        4: FQ(64, 135) * (24 - 288 * b),
    }
    print("c", 4 * b, "static shift", shift, "omega^2 coefficients", quad, flush=True)


if __name__ == "__main__":
    check_case(FQ(0))
    check_case(-FQ(5, 12))
    check_case(FQ(1))
    check_case(
        -FQ(5, 12),
        extra={
            (6, 1): {0: 2, 1: 1, 2: 4},
            (6, 0): {0: 8, 1: 3},
            (7, 0): {0: 37},
            (7, 1): {0: -9},
            (7, 2): {0: 11},
        },
    )
    check_case(FQ(0), shift=FQ(1, 7))
    print("PASS five independent metric comparisons")
