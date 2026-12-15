"""Check the opposite quadrupoles, the aligned pair and drift sensitivity.

The default run isolates the torque obstruction and the formal growth.
With --full also check the exact axial solution and homogeneous changes.
"""

import argparse
import os
import subprocess
import sys

if not __debug__:
    raise SystemExit("Use assertions.")
ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--full", action="store_true")
args = ap.parse_args()
if args.full:
    # Each depth uses a different truncated coefficient ring.
    subprocess.run([sys.executable, "-B", __file__], check=True)

os.environ["USE_Q"] = "0"
os.environ.pop("USE_U", None)
os.environ["KN_RADIAL_DEPTH"] = "11" if args.full else "5"
from shoom import aligned

from geom import (
    D,
    F,
    I,
    addm,
    bg,
    calc,
    cg,
    christ,
    delinv,
    empty,
    eq,
    extend,
    g,
    gi,
    mm,
    negm,
    plus,
    rd,
    rp,
    s,
    scale,
    sig,
    sumg,
    sym,
    unit,
    w,
    z,
    zero,
)
from indicial import level
from kerr_center import Ufield, radial
from kerr_metric import build, columns, ordinary, signed_shape, solve
from kerr_waves import Qrat, incident, mode, u
from sources import logder, no


def du(hh):
    return sym(lambda i, j: F(hh[i][j].p.derivative(2), hh[i][j].b))


def comm(h, d, m):
    """[R'[g], t] h. Effective radial degree d+1."""
    lo = bg[3]

    def td(k, i, j):
        return (
            (h[k][i] if j == 0 else zero)
            + (h[k][j] if i == 0 else zero)
            - (h[i][j] if k == 0 else zero)
        ) / 2

    ct = cg(gi, [sym(lambda i, j, k=k: td(k, i, j)) for k in I])
    cu = sumg(cg(negm(mm(mm(gi, h), gi)), lo), cg(gi, christ(h, d, m)))
    tt = sym(lambda i, j: cu[0][i][j] - (sum((cu[k][i][k] for k in I), zero) if j == 0 else zero))
    return addm(tt, rd(ct, d + 1, m), rp(ct, bg[4]), rp(bg[4], ct)), [zero] * 4


def mass():
    v = {
        (0, 0): -w,
        (0, 3): -u * z * s * w,
        (3, 3): -((u * z * s) ** 2) * w,
        (1, 1): -2 * z * sig * delinv**2,
    }
    return sym(lambda i, j: v.get((i, j), zero)), [zero] * 4


def crosscheck(pair):
    assert no(eq(pair, 4, 0))
    state = {0: bg}
    extend(state, 1, *pair, 4, 0)
    extend(state, 2, *incident(3, 3), 3, 3)
    extend(state, 3, *empty(), 7, 3)
    rhs = calc(state, 3, 7, 3)
    return check(rhs)


def check(rhs):
    f0, f1, logs, _ = build(7, 3, rhs, True, 0)
    assert no(plus(rhs, plus(eq(f0, 7, 3), logder(f1, 7, 3))))
    assert no(eq(f1, 7, 3))
    return logs


def freedom(kind):
    if kind == "spin":
        return scale((du(g), [zero] * 4), z**4)
    if kind == "mass":
        return scale(mass(), z**4)
    if kind in ("rotation", "clock"):
        k = int(kind == "rotation")
        v = 3 * k
        h = sym(lambda i, j: (g[v][j] if i == 0 else zero) + (g[i][v] if j == 0 else zero))
        return scale((h, [zero] * 4), z ** (4 - k))
    if kind == "angle":
        h = sym(lambda i, j: (g[3][j] if i == 1 else zero) + (g[i][3] if j == 1 else zero))
        return scale((h, [zero] * 4), z**4)
    if kind == "time":
        h = sym(lambda i, j: (g[0][j] if i == 1 else zero) + (g[i][0] if j == 1 else zero))
        return scale((h, [zero] * 4), z**5)
    ell = abs(kind)
    k = ell if kind > 0 else -ell - 1
    return scale(mode(ell, 0, ell % 2, kind < 0), z ** (4 - k))


def aligned_check():
    first, second = aligned()
    state = {0: bg}
    for mask in (1, 2, 3):
        val = second if mask == 3 else first
        d = 4 if mask == 3 else 2
        extend(state, mask, *val, d, 0)
        residual = calc(state, mask, d, 0)
        if not no(residual):
            for n in range(12):
                row = level(residual, n)
                if row:
                    print("axis nonzero", n, list(row.items())[:2])
                    break
        assert no(residual)
    print("Axis pair direct residual zero")
    g1 = Ufield(first)
    c0 = radial(g1, 0, 0, 2)
    assert not (c0 - 1)
    ht = first[0][0][3] / s
    shift = radial(ht, 1, 0, 0)
    print("First axial normalization", c0, "shift", shift, flush=True)
    assert not (shift - 4 * u / 3)
    return first, second


def run(inputs):
    assert D == 11
    first, second = aligned_check()
    norm = 2 if inputs[:2] == ((2, 0), (2, 0)) else 1
    state, known = {0: bg}, {}
    for mask in (1, 2, 4, 3, 5, 6, 7):
        legs = tuple(v for j, v in enumerate(inputs) if mask & (1 << j))
        d, m = map(sum, zip(*legs))
        if legs in known:
            state[mask] = known[legs]
            continue
        waves = empty()
        if m == 0:
            assert all(v == (2, 0) for v in legs) and len(legs) <= 2
            val = first if d == 2 else second
        elif len(legs) == 1:
            val = incident(d, m)
        else:
            extend(state, mask, *empty(), d, m)
            rhs = calc(state, mask, d, m)
            val, waves, logs, _pivs = build(d, m, rhs, mask == 7, 0)
        extend(state, mask, *val, d, m)
        assert no(plus(calc(state, mask, d, m), logder(waves, d, m))) and no(eq(waves, d, m))
        known[legs] = state[mask]

    dat = {j: v / norm for j, v in logs.items()}
    print("Monomial", inputs, dat, flush=True)
    beta = dat.get(-4, zero)
    a0 = dat.get(3, zero)
    kk = 2 * m * u * Qrat(8, 105) * (1 - 8 * u * u) * (1 - 5 * u * u / 4)
    assert not (beta - kk * a0)
    return a0


def axis(source, rot=zero, twist=zero, clock=zero, verbose=False):
    d, m = 4, 0
    out = empty()
    res = source
    for n in range(6):
        k = d - n
        col = []
        for l in range(d + n + 1):
            js = (0, 2) if l == 0 else (4, 5) if l % 2 else (0, 1, 2, 3)
            for j in js:
                col.append(ordinary(l, m, j, k))
        fixed = {}
        if k == 1:
            fixed[1, 4] = rot
        if k == 0:
            fixed[1, 5] = twist
            fixed[0, 0] = clock
        if k == -1:
            t = signed_shape(5, 1, 0)
            # Use the auxiliary slot to measure the missing axial Ricci
            # coefficient. This placeholder is never put in the metric.
            col.append(((1, "log"), t, level(t, 0)))
        part, extra, coeff, free = solve(level(res, n), col, fixed)
        if verbose:
            print("axis", n, "free", free, "entries", coeff, flush=True)
        step = scale(part, z**n)
        out = plus(out, step)
        res = plus(res, eq(step, d, m))
        if k == -1:
            if verbose:
                print("missing", coeff.get((1, "log"), zero), "residual", res[0][1][3], flush=True)
            assert no(plus(res, scale(extra, z**n)))
            return out, coeff.get((1, "log"), zero)
        assert not level(res, n)
    raise ValueError()


def last(source, d, m, verbose=False):
    res = source
    out, waves = empty(), empty()
    logs = {}
    for n in range(5):
        k = d - n
        col = columns(k, m, d + n, d % 2, True)
        v, w, terms, free = solve(level(res, n), col, {})
        step = scale(v, z**n)
        lift = scale(w, z**n)
        out = plus(out, step)
        waves = plus(waves, lift)
        res = plus(res, plus(eq(step, d, m), logder(lift, d, m)))
        assert not level(res, n)
        for (_, tag), val in terms.items():
            if tag == "log":
                logs[k] = val
        if verbose:
            print("last", n, "free", free, "logs", logs, flush=True)
    assert no(eq(waves, d, m))
    return logs


def trial(rot=zero, twist=zero, clock=zero, verbose=False, retarded=1, slope=zero):
    inp = ((2, 2), (2, -2), (3, 3))
    state = {0: bg}
    for mask in (1, 2, 4, 3, 5, 6, 7):
        legs = tuple(v for j, v in enumerate(inp) if mask & (1 << j))
        d, m = map(sum, zip(*legs))
        if len(legs) == 1:
            val = incident(d, m)
            if d == 2 and retarded != 1:
                K = -8 * m * u * (1 - 3 * u * u) / 15
                val = plus(val, scale(mode(d, m, False, True), (retarded - 1) * K * z**5))
        else:
            extend(state, mask, *empty(), d, m)
            src = calc(state, mask, d, m)
            if m == 0:
                val, torque = axis(
                    plus(src, scale(slope_field(), slope)), rot, twist, clock, verbose
                )
            elif mask != 7:
                val, _wav, _logs, _pivs = build(d, m, src, False, 0)
            else:
                return torque, last(src, d, m, verbose)
        extend(state, mask, *val, d, m)
        if m:
            assert no(calc(state, mask, d, m))


def slope_field():
    return scale(comm(du(g), 0, 0), z**3)


def torque_checks():
    assert D == 5
    # For a unit rate the time commutator gives +3 S/r^2.
    assert not (slope_field()[0][1][3] - 3 * s * z**5)
    rate = -512 * u * (1 - 3 * u * u) / 45
    expected = (896 + 155072 * u * u) / 1485 - 512 * u**3 / 315
    for branch in (1, 0, -1):
        residual, logs = trial(retarded=branch)
        assert not (residual - 3 * branch * rate)
        assert not (logs[3] - expected)
        print("PASS branch", branch, "required Ricci coefficient", residual, flush=True)
    residue, logs = trial(rot=u, twist=u**3, clock=unit, slope=rate)
    assert not residue
    assert not (logs[3] - expected - 3 * u**3)
    print("PASS torque row and azimuthal transport")


def deep():
    assert D == 11
    x = -u * u
    # The distorted family fixes the area, spin and normalization of time.
    a0 = run(((2, 0), (2, 0), (3, 3)))
    assert not (a0 - (1568 - 6032 * x) / 1485)
    a1 = run(((2, 0), (2, 2), (3, 1)))
    assert not (a1 + 128 * (7 + 44 * x) / 1485)
    print("PASS aligned pair and linear-axis check", flush=True)
    K = -3 * u * Qrat(8, 105) * (1 - 8 * u * u) * (1 - 5 * u * u / 4)
    # Raw tt measured in the full incident metric still contains power
    # descendants. Even its odd part differs from the connection K.
    raw = radial(Ufield(incident(3, 3)), 7, 3, 3)
    remainder = 399 * u**6 / 2288 + 25 * u**5 / 88 + 263 * u**4 / 660 + u**3 / 10 - 4 * u**2 / 5
    assert not (raw - K - remainder)
    h33 = incident(3, 3)[0]
    drift = check(scale(comm(h33, 3, 3), z**3))
    assert set(drift) == {-4} and not (drift[-4] - 4 * K)
    # At order E^2 these additions interact with the linear 33 field.
    for name in ("rotation", "clock", "angle", "time", "mass", "spin", 2, 3, 4, -2, -3, -4):
        out = crosscheck(freedom(name))
        if name == "rotation":
            assert set(out) == {-4} and not (out[-4] + 12 * K)
        elif name == "angle":
            assert set(out) == {3} and not (out[3] - 3)
        else:
            assert not out
    print("PASS drift, reference frame and homogeneous controls")


if __name__ == "__main__":
    if args.full:
        deep()
    else:
        torque_checks()
