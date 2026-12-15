"""11PN control with ordinary powers A^p B^q instead of labelled derivatives.

A=G22, B=G2,-2 for the self-coupling and A=G20,B=G22 for the aligned pair.
Use the unused electric-charge slot as the variable tau=t+2 ln r.
"""

import argparse
import os
import time
from contextlib import contextmanager

if not __debug__:
    raise SystemExit("Run with assertions enabled.")
os.environ["USE_Q"] = "0"
os.environ.pop("USE_U", None)
os.environ["KN_RADIAL_DEPTH"] = "10"
from shoom import aligned

import geom
from geom import (
    A,
    D,
    F,
    Q,
    Z,
    bg,
    calc,
    empty,
    eq,
    extend,
    g,
    plus,
    scale,
    sym,
    unit,
    z,
    zero,
)
from indicial import level
from kerr_metric import columns, ordinary, solve
from kerr_waves import Qrat, incident, u
from sources import logder, no

assert D == 10 and not geom.charge


def parts(tag):
    """All ordered splits in Q[A,B]/(A^3,B^2), encoded by p+3q."""
    p = tag % 3
    q0 = tag // 3
    return [(i + 3 * j, (p - i) + 3 * (q0 - j)) for i in range(p + 1) for j in range(q0 + 1)]


oldder = geom.der


def clock(v, d, i, m, log=False):
    # The formal variable tau=t+2 ln(r/R) has the same angular
    # scaling as a constant. A time derivative restores one radial power.
    base = oldder(v, d, i, m, log)
    if log or not v or i > 1:
        return base
    slope = v.p.derivative(3)
    if not slope:
        return base
    if not i:
        a, b = divmod(slope, Z)
        assert not b
        return F(a, v.b)
    return base + F(2 * slope, v.b)


@contextmanager
def ordinary_ring():
    oldparts, oldclock = geom.part, geom.der
    try:
        geom.part = parts
        geom.der = clock
        yield
    finally:
        geom.part = oldparts
        geom.der = oldclock


tau = F(Q)
rate = -512 * u * (1 - 3 * u**2) / 45
K = -16 * u * (1 - 3 * u**2) / 15


def derivative(fld):
    return (sym(lambda i, j: F(fld[0][i][j].p.derivative(2), fld[0][i][j].b)), [zero] * 4)


def power(source, d, m, read, twist=zero, rot=zero, verbose=False):
    """Match grades 0,...,9. Retain one more grade before differentiating t."""
    out, wave = empty(), empty()
    res = source
    logs = {}
    for n in range(10):
        k = d - n
        fixed = {}
        if m == 0:
            cols = []
            for l in range(d + n + 1):
                js = (0, 2) if l == 0 else (4, 5) if l % 2 else (0, 1, 2, 3)
                cols.extend(ordinary(l, m, j, k) for j in js)
            fixed[1, 5] = twist if k == 0 else zero
            if k == 1:
                fixed[1, 4] = rot
            if k == 0:
                fixed[0, 0] = zero
        else:
            cols = columns(k, m, d + n, d % 2, read)
        row = level(res, n)
        assert all(not index[3] for index in row), ("unexpected secular terms", d, m, n)
        try:
            part, lg, terms, free = solve(row, cols, fixed)
        except Exception:
            print("indicial failure", d, m, n, flush=True)
            raise
        insert = scale(part, z**n)
        out = plus(out, insert)
        res = plus(res, eq(insert, d, m))
        if not no(lg):
            add = scale(lg, z**n)
            wave = plus(wave, add)
            res = plus(res, logder(add, d, m))
        for (_, t), v in terms.items():
            if t == "log":
                logs[k] = v
        if verbose:
            print("level", d, m, n, k, free, logs.get(k), flush=True)
        assert not level(res, n)
    assert no(eq(wave, d, m))
    return out, wave, logs


def run(kind, twist=zero, rot=zero, env=zero, verbose=False):
    state = {0: bg}
    start = time.time()
    if kind == "axis":
        pair1, pair2 = aligned()
        m1, m2 = 0, 2
        inc = incident(2, 2)
    else:
        pair1 = incident(2, 2)
        m1, m2 = 2, -2
        inc = incident(2, -2)
    for tag in (1, 3, 2, 4, 5):
        a, b = tag % 3, tag // 3
        d, m = 2 * (a + b), m1 * a + m2 * b
        waves = empty()
        if tag == 1:
            val = pair1
        elif tag == 3:
            val = inc
        elif tag == 2 and kind == "axis":
            # aligned() returns the derivative wrt two labelled copies.
            val = scale(pair2, Qrat(1, 2))
        else:
            seed = empty()
            if kind == "self" and tag == 4:
                seed = scale(derivative((g, A)), z**4 * tau * rate)
            if kind == "self" and tag == 5:
                # The time-dependent background changes one full 22 wave.
                # A B times A has multiplicity one in this ring.
                seed = scale(plus(scale(derivative(pair1), rate), scale(pair1, env)), z**4 * tau)
            extend(state, tag, *seed, d, m)
            src = calc(state, tag, d, m)
            reg, waves, logs = power(src, d, m, tag == 5, twist, rot, verbose)
            val = plus(reg, seed)
        extend(state, tag, *val, d, m)
        check = plus(calc(state, tag, d, m), logder(waves, d, m))
        assert not level(check, 9), (kind, tag)
        assert no(eq(waves, d, m))
        if verbose:
            print(
                "Direct coefficient",
                tag,
                a,
                b,
                d,
                m,
                "passed",
                round(time.time() - start, 2),
                flush=True,
            )
    alpha = logs.get(2, zero)
    beta = logs.get(-3, zero)
    if verbose:
        print("result", kind, logs, "remainder", beta + 2 * K * alpha, flush=True)
    return alpha, beta


def check_multiplicity():
    """Extract the coefficient of tau before its derivatives are taken."""
    # Differentiate R'[g] h=0. A representative second label here stands
    # for the entire AB background block. Its product with A is A^2 B.
    h = incident(2, 2)
    history = {0: bg}
    extend(history, 1, *h, 2, 2)
    extend(history, 3, *scale(derivative((g, A)), z**4 * rate), 4, 0)
    delta = scale(derivative(h), z**4 * rate)
    extend(history, 4, *delta, 6, 2)
    assert no(calc(history, 4, 6, 2))
    extend(history, 4, *scale(delta, 2), 6, 2)
    mismatch = calc(history, 4, 6, 2)
    assert any(q0 and q0.p % Z**10 for row in mismatch[0] for q0 in row)


def odd(v):
    assert not v.b
    return F(geom.ctx.from_dict({key: c for key, c in v.p.terms() if key[2] % 2}))


def test(full, verbose):
    a, b = run("self", verbose=verbose)
    a0, b0 = run("axis", verbose=verbose)
    check_multiplicity()
    assert not (a - odd(a) - 512 * u * u / 9)
    assert not (a0 - 512 * u * u / 81)
    assert not (odd(b) + 2 * K * (a - odd(a)))
    assert not (b0 + 2 * K * a0)
    print("PASS A^2 B multiplicity and both Ricci solutions.", flush=True)
    print("Self growth", a, "odd decay", odd(b), flush=True)
    print("Aligned pair growth", a0, "decay", b0, flush=True)
    # Real uniaxial P2 with axis in the equatorial plane.
    a_sum = Qrat(3, 8) ** 3 * (a - odd(a)) + Qrat(-3, 4) ** 2 * Qrat(3, 8) * a0
    b_sum = Qrat(3, 8) ** 3 * odd(b) + Qrat(-3, 4) ** 2 * Qrat(3, 8) * b0
    assert not (a_sum - 13 * u * u / 3)
    assert not (b_sum - 416 * u**3 * (1 - 3 * u * u) / 45)
    print("PASS equatorial 22 response", a_sum, b_sum, flush=True)
    if not full:
        return
    # A unit tau drift of the amplitude equals t drift plus an additional
    # 2 ln r incident wave. Subtract the complete extra incident log.
    ac, bc = run("self", env=unit, verbose=verbose)
    assert not (ac + 2 - a) and not (bc - b - 4 * K)
    ao, bo = run("self", rot=u, twist=u**3, verbose=verbose)
    assert not (ao - a - 2 * u**3) and not (bo - b + 8 * u * K)
    print("PASS fixed-amplitude control, rotation and radial twist.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--verbose", action="store_true")
    options = parser.parse_args()
    with ordinary_ring():
        test(options.full, options.verbose)
