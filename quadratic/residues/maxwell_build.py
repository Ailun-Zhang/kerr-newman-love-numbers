"""Discover exact polynomial primitives over four generic parameters.
Proof is the subsequent source-level differential identity, not interpolation.
"""
from maxwell_transport import *
from collections import defaultdict
import time
R = ft.fmpq_mpoly_ctx.get(['la', 'lb', 'mm', 'uu', 'yy'])
La, Lb, Mm, Uu, Yy = R.gens()


def interpolate(kind):
    bounds = (2, 2, 4, 3 if kind.startswith('direct') else 4)
    start = (101, 239, 2, 2)
    sample = {}
    N = 6 if kind.startswith('direct') else 9
    t0 = time.perf_counter()
    for i, point in enumerate(itertools.product(*(range(k + 1) for k in bounds)), 1):
        vs = [k + v for k, v in zip(start, point)]
        ans = solve(kind, *vs, N=N)
        assert ans and len(ans) == 16, (kind, point)
        amp = 1 if kind.startswith('direct') else vs[-1]
        sample[point] = [R.from_dict({(0, 0, 0, 0, k): v * amp for k, v in enumerate(p) if v}) for p in ans.values()]
        if i % 75 == 0:
            print('  interpolating', kind, i, 'nodes', flush=True)
    for axis, n in enumerate(bounds):
        reduced = defaultdict(dict)
        for p, row in sample.items():
            reduced[p[1:]][p[0]] = row
        sample = {}
        x = R.gens()[axis]
        for p, rows in reduced.items():
            tot = [R.constant(0) for _ in range(16)]
            val = [rows[k] for k in range(n + 1)]
            factor = R.constant(1)
            for k in range(n + 1):
                tot = [z + factor * add for z, add in zip(tot, val[0])]
                val = [[l - r for l, r in zip(row1, row2)] for row1, row2 in zip(val[1:], val[:-1])]
                factor = factor * (x - start[axis] - k) / (k + 1)
            sample[p] = tot
    values = sample[()]
    out = [[[list(map(int, key)), str(coeff)] for key, coeff in p.terms()] for p in values]
    print(kind, 'lengths', [len(row) for row in out], flush=True)
    return out
