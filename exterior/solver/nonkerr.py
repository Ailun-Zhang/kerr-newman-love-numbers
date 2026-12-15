"""Vary the permanent mass quadrupole of a neutral vacuum body independently.
Take the linear variation at O(J²) about Kerr, equivalently a pure decaying Y20
leg on Schwarzschild together with the Y20 and Y22 external legs. No horizon data.
Determine whether the 02 logarithm depends on a spin-induced quadrupole.
"""

import os

os.environ["USE_Q"] = "0"
os.environ["USE_U"] = "0"
from stationary import *
import bl


def parts(n):
    return [(a, n ^ a) for a in range(n + 1) if (a & n) == a]


bl.part = parts


def solve_any(d, m, src, lo, cond=None, show=False):
    out = empty()
    res = src
    for n in range(5):
        k = d - n
        flags = {} if cond is None else dict(cond.get(k, {}))
        fixed = {name: {(0, 0): f.fmpq(v)} for name, v in flags.items()}
        b = level(res, n)
        v, free, terms, lg = solve(b, k, m, lo, fixed, log=k == -3)
        add = scale(v, z**n)
        out = plus(out, add)
        res = plus(res, eq(add, d, m))
        if lg:
            for mode, tgt in lg.items():
                unit = scale(generator(mode, 2, m), tgt * z**n)
                res = plus(
                    res, scale(plus(eq(unit, d + 1, m), scale(eq(unit, d - 1, m), -1)), f.fmpq(1, 2))
                )
        assert not level(res, n)
        if show:
            print(d, m, k, free, lg, flush=True)
    return out, lg


def solve_trial(opts, show=False):
    tensor = {0: bg}
    for ind in [1, 2, 4, 3, 5, 6, 7]:
        d = sum(v for j, v in ((1, -3), (2, 2), (4, 2)) if j & ind)
        m = 2 if ind & 4 else 0
        l = 2 * ind.bit_count()
        extend(tensor, ind, *empty(), d, m)
        src = calc(tensor, ind, d, m)
        amp = {1: 3, 2: 3, 4: 1}.get(ind)
        f0 = {d: {(2, 0): -amp, (2, 6): 0}} if amp else opts.get(ind, {})
        if ind == 2:
            f0[1] = {(1, 4): 0, (1, 8): 0}
            f0[0] = {(0, 0): 0, (0, 6): 0}
        v, lg = solve_any(d, m, src, l, f0, show)
        if ind != 7:
            extend(tensor, ind, *v, d, m)
            assert not level(calc(tensor, ind, d, m), 4)
    return lg


if __name__ == "__main__":
    print("base", solve_trial({}, True))
    for tag in [
        {6: {4: {(4, 0): 1}}},
        {6: {2: {(2, 0): 1}}},
        {3: {-1: {(0, 0): 1}}},
        {3: {-3: {(2, 0): 1}}},
        {5: {-3: {(2, 0): 1}}},
    ]:
        print(tag, solve_trial(tag))
