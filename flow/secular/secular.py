"""First secular derivative in the four-dimensional Kerr buffer Einstein equations."""

import os
import sys
import time
from pathlib import Path

probe_degree = int(os.environ.get("KN_SECULAR_DEGREE", "3"))
assert probe_degree in (2, 3, 4)
os.environ["KN_RADIAL_DEPTH"] = str(5 + 2 * probe_degree)
os.environ["USE_Q"] = "0"
os.environ.pop("USE_U", None)
here = Path(__file__).resolve().parent
sys.path.insert(0, os.environ.get("KN_SECULAR_PHYSICAL", str(here.parent / "physical")))
from geom import (
    D,
    F,
    bg,
    calc,
    empty,
    eq,
    extend,
    plus,
    scale,
    unit,
    z,
    zero,
    sym,
    I,
    part,
    sumg,
    cg,
    addm,
    rd,
    rp,
    mulm,
    ctx,
    sp,
)
from kerr_metric import incident, Qrat, u, ordinary, solve, level, logder, build, no

if not __debug__:
    raise RuntimeError("Run without -O to retain all Ricci and clock checks.")


def du(v):
    return F(v.p.derivative(2), v.b)


def gradient(source, tag, clock, envelope=False):
    """Correction to Gamma from derivatives of u(t,r) alone."""
    a = clock
    g = source[tag][0]
    ref = (lambda h: h if tag == 4 else zero) if envelope else du

    def entry(i, j, k):
        return (a[k] * ref(g[i][j]) + a[j] * ref(g[i][k]) - a[i] * ref(g[j][k])) / 2

    return [sym(lambda j, k, i=i: entry(i, j, k)) for i in I]


def commutator(state, tag, rate, tpart=1, rpart=2, probe=3, envelope=False):
    # Tags 0 and 4 refer to background and first-order probe.
    assert tag in (0, 4)
    degree = 4 if tag == 0 else 4 + abs(probe)
    m = 0 if tag == 0 else probe
    clock = [tpart * rate * z**3, rpart * rate * z**4, zero, zero]
    pairs = part(tag)
    c = {
        h: sumg(*(cg(state[i][2], gradient(state, j, clock, envelope)) for i, j in part(h)))
        for h, _ in pairs
    }
    y = state[tag][4]
    ref = (lambda h: h if tag == 4 else zero) if envelope else du
    correction = sym(
        lambda i, j: sum((clock[k] * ref(y[k][i][j]) - clock[j] * ref(y[k][i][k]) for k in I), zero)
    )
    out = addm(
        rd(c[tag], degree, m),
        correction,
        *(rp(c[i], state[j][4]) for i, j in pairs),
        *(rp(state[i][4], c[j]) for i, j in pairs),
    )
    return out, [zero] * 4


def dipole(curvature, slot, n):
    """Project the angular one-form on X_w=1-y^2, on the m=0 sector."""
    g = curvature[0][slot][3]
    row = F(
        ctx.from_dict({(0, j, a, b): v for (k, j, a, b), v in g.p.terms() if k == n}), g.b
    ).norm()
    if not row:
        return zero
    assert row.b >= 0
    coeff = zero
    for (_, j, a, b), v in (row.p * sp(row.b)).terms():
        assert not b
        if not j % 2:
            coeff += u ** int(a) * Qrat(3, 2 * int(j + 1)) * v
    return coeff


def axis_solve(source, frame=zero, choice=None, verbose=False, infer=False):
    # Radial coefficients of the two independent commutators are fixed
    # by left-null directions at consecutive powers. Conditions on the
    # ordinary homogeneous columns are independent of this extraction.
    rates = []
    out = empty()
    residual = source
    for n in range(D + 1):
        k = 4 - n
        top = 4 + n
        cols = []
        for l in range(top + 1):
            kinds = (0, 2) if l == 0 else (4, 5) if l % 2 else (0, 1, 2, 3)
            cols.extend(ordinary(l, 0, j, k) for j in kinds)
        fixed = {(1, 5): frame if k == 0 else zero}
        if choice and k in choice:
            fixed.update(choice[k])
        if infer and n in (5, 6):
            slot = 6 - n
            pivot = commutator({0: bg}, 0, unit, slot, 1 - slot)
            den = dipole(pivot, slot, n)
            assert den and den.p.is_constant()
            num = dipole(residual, slot, n)
            val = -num / den
            rates.append(val)
            residual = plus(residual, scale(pivot, val))
            if verbose:
                print(
                    "Axis pivot", k, "numerator", num, "denominator", den, "rate", val, flush=True
                )
        sol, waves, _, free = solve(level(residual, n), cols, fixed)
        rank = max(k, -k - 1)
        key = (rank, 4 if rank % 2 else 3) if rank else (0, 0 if k == 0 else 2)
        assert free == ({key} - set(fixed)), (k, free, key)
        assert no(waves)
        row = scale(sol, z**n)
        out = plus(out, row)
        residual = plus(residual, eq(row, 4, 0))
        assert not level(residual, n)
        if verbose:
            print("axis k", k, "free", free, flush=True)
    assert no(residual)
    if infer:
        return out, rates
    return out


def experiment(frame=zero, verbose=False, choice=None, probe=3, envelope=zero, center=0):
    assert probe in (-4, -3, -2, 2, 3, 4)
    rank = abs(probe)
    assert D == 5 + 2 * rank
    pair_masks = (3, 6) if rank == 2 else (3,)
    multiplicity = len(pair_masks)
    rate = -Qrat(512, 45) * u * (1 - 3 * u**2)
    state = {0: bg}
    start = time.time()
    coeff = {}
    for mask in (1, 2, 4, 3, 5, 6, 7):
        degrees = (2, 2, rank)
        azimuths = (probe, -probe, probe) if rank == 2 else (2, -2, probe)
        d, m = [
            sum(value for j, value in enumerate(values) if mask & (1 << j))
            for values in (degrees, azimuths)
        ]
        waves = empty()
        shift = empty()
        if mask in (1, 2, 4):
            from kerr_waves import mode

            val = mode(d, m) if d == 4 else incident(d, m)
        else:
            extend(state, mask, *empty(), d, m)
            if mask in pair_masks or mask == 7:
                # Equal quadrupoles are separately labelled. Either positive
                # label can supply the conjugate pair in the cubic term.
                k = 4 if mask == 7 else 0
                slope = rate * multiplicity if mask == 7 else rate
                shift = commutator(state, k, slope, 1, 2, probe)
                if mask == 7 and envelope:
                    shift = plus(
                        shift, commutator(state, 4, envelope * multiplicity, 1, 0, probe, True)
                    )
                if mask == 3:
                    raw = commutator(state, 0, rate, 0, 1)
                    other = logder(
                        (mulm(sym(lambda i, j: du(bg[0][i][j])), rate * z**4), [zero] * 4), 4, 0
                    )
                    assert no(plus(raw, scale(other, -1)))
            src = plus(calc(state, mask, d, m), shift)
            if mask in pair_masks:
                val, rates = axis_solve(calc(state, mask, d, m), frame, choice, verbose, True)
                assert not (rates[0] - rate or rates[1] - 2 * rate)
            else:
                val, waves, terms, _pivs = build(
                    d, m, src, mask == 7, center, verbose and mask == 7
                )
                if mask == 7:
                    coeff = {k: v / multiplicity for k, v in terms.items()}
        extend(state, mask, *val, d, m)
        assert no(plus(plus(calc(state, mask, d, m), shift), logder(waves, d, m)))
        assert no(eq(waves, d, m))
        if verbose:
            print(
                "Ricci and log tests passed", mask, d, m, round(time.time() - start, 2), flush=True
            )
    return state, waves, coeff, rates
