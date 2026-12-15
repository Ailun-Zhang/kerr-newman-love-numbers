"""Coupled Einstein-Maxwell stationary growth with signed solid inputs.

M=1, u=i a/M and q=Q/M. All rows checked directly on the charged metric.
"""

import itertools
import math
import os
from collections import Counter
from functools import lru_cache

os.environ["KN_RADIAL_DEPTH"] = "5"
os.environ.pop("USE_U", None)
os.environ.pop("USE_Q", None)
from geom import (
    D,
    F,
    I,
    Q,
    U,
    bg,
    calc,
    charge,
    ctx,
    empty,
    eq,
    extend,
    f,
    plus,
    q,
    s,
    scale,
    spin,
    sym,
    u,
    unit,
    z,
    zero,
)
from indicial import cols, generator, level, shape, solve
from sources import logder, no, solid_c

if not __debug__:
    raise SystemExit("Use Python without -O")
assert D == 5 and not (charge - q or spin - u)
Qrat = f.fmpq


def as_row(v):
    return {(int(a), int(b)): c0 for (_, _, a, b), c0 in v.p.terms()}


def mirror(value):
    """T and azimuth reversal, accompanied by a Maxwell sign reversal."""
    sg = (-1, 1, 1, -1)
    h0, a0 = value
    # Only m=+1 is reflected in this calculation.
    return sym(lambda i, j: h0[i][j] * sg[i] * sg[j] * s), [-a0[i] * sg[i] * s for i in I]


def support(res, n, d, m, lm, params):
    """Use the next compatibility row to fix the force or translation."""
    k = d - n
    assert k in (1, -1) and m == 1 and n < D
    key = (1, 0) if k == 1 else (1, 3)

    def test(v):
        seed = solve(level(res, n), k, m, lm, {**params, key: as_row(v)})[0]
        return level(plus(res, eq(scale(seed, z**n), d, m)), n + 1)

    a, b = test(zero), test(unit)
    col = cols(k - 1, m, lm + 1, False)
    rows = sorted(
        {(i, j) for _, _, tab in col for i, j, _, _ in tab}
        | {(i, j) for tab in (a, b) for i, j, _, _ in tab}
    )
    ix = {v: i for i, v in enumerate(rows)}
    mat0 = f.fmpq_mat(len(col), len(rows))
    for j, (_, _, tab) in enumerate(col):
        for (i, k, n1, n2), v in tab.items():
            assert not (n1 or n2)
            mat0[j, ix[i, k]] = v
    rr, rank = mat0.rref()
    piv = [next(j for j in range(len(rows)) if rr[i, j]) for i in range(rank)]

    def project(data):
        dense = [ctx.constant(0) for _ in rows]
        for (i, k, na, nb), v in data.items():
            dense[ix[i, k]] += v * U**na * Q**nb
        return [
            dense[j]
            - sum((rr[i, j] * dense[p] for i, p in enumerate(piv) if rr[i, j]), ctx.constant(0))
            for j in range(len(rows))
            if j not in piv
        ]

    val = None
    for a0, b0 in zip(project(a), project(b)):
        if a0 == b0:
            assert not a0
            continue
        value, rem = divmod(-a0, b0 - a0)
        assert not rem and (val is None or value == val)
        val = value
    assert val is not None
    return {key: as_row(F(val))}


@lru_cache(None)
def block(legs, variant="fixed", verbose=False):
    """Return full state of a block, powers and free log data."""
    d, m = map(sum, zip(*[v[:2] for v in legs]))
    single = len(legs) == 1
    read = len(legs) == 3
    tag = legs[0][2] if single else None
    # The two omitted-completion controls multiply one physical leg by
    # 1-q^2 to keep a polynomial ring. They impose a nonzero physical
    # dipole whose neutral-seed dipole vanishes.
    dipole = unit if tag == "G" else -q
    fac = (
        1 - q * q
        if ((d == 3 and variant == "omitD") or (d == 2 and m == 0 and variant == "omitW"))
        else unit
    )
    low_V = -4 * q * u * u * dipole / 5 if variant == "omitD" else zero
    low_W = -4 * q * u * dipole / 3 if variant == "omitW" else zero
    state = {0: bg}
    root = (1 << len(legs)) - 1
    if m < 0:
        assert len(legs) == 1 and (d, m) == (3, -1)
        h0 = block(((3, 1, tag),), variant, verbose)[0]
        val = mirror(h0[:2])
        extend(state, 1, *val, d, m)
        assert no(calc(state, 1, d, m))
        return state[1], {}
    for mask in range(1, root):
        selected = tuple(x for i, x in enumerate(legs) if (1 << i) & mask)
        state[mask] = block(selected, variant, verbose)[0]
    extend(state, root, *empty(), d, m)
    res = calc(state, root, d, m)
    out = empty()
    logres, logfield = empty(), empty()
    log = {}
    for n in range(D + 1):
        k = d - n
        lm = d + n
        slots = (0, 6) if not (k - m) % 2 else (4, 8)
        fixed = {(k, j): {} for j in slots} if k >= m else {}
        if k >= m and single and not slots[0]:
            if k > 0:
                a = solid_c(d, m, k)
                if a:
                    fixed[k, 0 if tag == "G" else 6] = as_row(
                        fac * u**n * ((-2 if tag == "G" else -1) * a)
                    )
            if d == 3 and k == 1:
                fixed[1, 6] = as_row(-4 * u * u * fac * (1 if tag == "V" else 0) / 25 - low_V)
        if m == 0:
            assert d == 2 and single
            if k == 1:
                # The axial slots measure i delta Omega and -i B_ext/2.
                rot = 4 * u * fac * dipole / 3 - q * low_W
                if variant == "no_rot":
                    rot = zero
                fixed[1, 4] = as_row(rot)
                fixed[1, 8] = as_row(-low_W / 2)
            if variant == "free" and k in (-1, -2):
                fixed.update(
                    {(0, 2): {(0, 0): 1}, (0, 6): {(0, 0): 1}}
                    if k == -1
                    else {(1, 4): {(0, 0): 1}, (1, 8): {(0, 0): 1}}
                )
        # In the 31 leg the force constraint fixes the actual mass
        # dipole. Compare to the oblate conversion plus acceleration.
        if m == 1 and d == 3 and k in (1, -1):
            fixed.update(support(res, n, d, m, lm, fixed))
            if k == 1:
                h_tt = -2 * (
                    4 * u * u * fac * (1 if tag == "G" else 0) / 25
                    - 4 * u * u * fac * dipole / 5
                    + q * low_V
                )
                assert fixed[1, 0] == as_row(h_tt), (fixed, h_tt)
        if m == 1 and d == 3 and k == -2 and variant == "free":
            fixed.update({(1, 0): {(0, 0): 1}, (1, 6): {(0, 0): 1}})
        if m == 1 and d == 5 and k == 1:
            fixed.update(support(res, n, d, m, lm, fixed))
        if read and not no(logres):
            seed = solve(level(logres, n), k, m, lm, fixed)[0]
            val = scale(seed, z**n)
            logfield = plus(logfield, val)
            logres = plus(logres, eq(val, d, m))
            res = plus(res, logder(val, d, m))
            assert not level(logres, n)
        row, free, _vals, lg = solve(level(res, n), k, m, lm, fixed, read and k >= m)
        if verbose:
            print(legs, n, k, "free", free, "fixed", fixed, "log", lg, flush=True)
        row = scale(row, z**n)
        out = plus(out, row)
        res = plus(res, eq(row, d, m))
        if lg:
            log[k] = lg
            for key, a in lg.items():
                h0 = generator(key, k, m) if slots[0] == 0 else shape(4 if key == "g" else 8, k, m)
                val = scale(h0, a * z**n)
                logfield = plus(logfield, val)
                logres = plus(logres, eq(val, d, m))
                res = plus(res, logder(val, d, m))
        assert not level(res, n) and not level(logres, n)
    assert no(res) and no(logres)
    extend(state, root, *out, d, m)
    assert no(plus(calc(state, root, d, m), logder(logfield, d, m))) and no(eq(logfield, d, m))
    return state[root], log


def run(label, tags, variant="fixed", verbose=False):
    A = ((2, 2), (2, 2), (3, -1))
    B = ((2, 0), (2, 2), (3, 1))
    inputs = tuple((l, m, t) for (l, m), t in zip(A if label == "A" else B, tags))
    norm = math.prod(math.factorial(n) for n in Counter(inputs).values())
    logs = block(inputs, variant, verbose)[1]
    assert set(logs) <= {3, 4, 5}
    out = {}
    a = e = zero
    for k, kg, ke in ((3, unit, unit), (4, u / 2, u / 4), (5, 16 * u * u / 81, 4 * u * u / 81)):
        c = logs.get(k, {})
        v = -Qrat(1 if k % 2 else k + 1, norm)
        grav = c.get("g", zero) * v / 2
        elec = c.get("A", zero) * v
        a += kg * (grav - q * elec)
        e += ke * (elec - q * grav)
        out[k] = (grav, elec)
    return a, e, out


def terms(x):
    assert not x.b
    return [[int(a), int(b), str(c0)] for (_, _, a, b), c0 in x.p.terms()]


def collect(scenario="fixed"):
    """Solve all distinct monomials at fixed support or in a control."""
    assert scenario in ("fixed", "free", "omitD", "omitW", "no_rot")
    samples = {}
    for label in ("B",) if scenario in ("omitW", "no_rot") else ("A", "B"):
        samples[label] = {}
        for tags in map("".join, itertools.product("GV", repeat=3)):
            if label == "A" and tags.startswith("VG"):
                continue
            a, e, raw = run(label, tags, scenario)
            samples[label][tags] = {
                "g": terms(a),
                "e": terms(e),
                "raw": {str(k): [terms(j) for j in v] for k, v in raw.items()},
            }
    block.cache_clear()
    return samples
