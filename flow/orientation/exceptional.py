"""Signs of the nonlinear term and transverse test at a common projective root.

Bernstein coefficients are scaled only by positive constants. All signs here
are exact, using integer object arrays and bisection by de Casteljau.
"""

from pathlib import Path
from functools import lru_cache
import collections
import itertools
import math
import sys

import numpy as np
import sympy as s
from orientation import blocks

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "octupole"))
from octupole import forms

q, w, x, G, V = s.symbols("q w x G V")


def cub(g, v):
    f, h = forms(q, x, g, v)
    return g * f, 5 * h


def power_transform(poly, variables, boxes, deg=None):
    p = s.Poly(poly, *variables)
    deg = deg or p.degree_list()
    expo = p.as_dict()
    for i, (l, r) in enumerate(boxes):
        n = deg[i]
        kernel = [
            [
                sum(
                    math.comb(a, b) * l ** (a - b) * r**b * math.comb(n - a, j - b)
                    for b in range(min(a, j) + 1)
                    if 0 <= j - b <= n - a
                )
                for j in range(n + 1)
            ]
            for a in range(n + 1)
        ]
        z = {}
        for ind, val in expo.items():
            for j, c in enumerate(kernel[ind[i]]):
                if not c:
                    continue
                new = ind[:i] + (j,) + ind[i + 1 :]
                z[new] = z.get(new, 0) + c * val
        expo = z
    return deg, expo


def test(poly, variables, boxes, deg=None):
    deg, expo = power_transform(poly, variables, boxes, deg)
    k = math.prod(n + 1 for n in deg)
    values = [expo.get(j, 0) for j in itertools.product(*(range(n + 1) for n in deg))]
    return deg, k, sum(1 for a in values if a <= 0), min(values), values.index(min(values))


r, j = blocks(q, w, x)
(a, b), (c, d) = r
F, H = cub(d, -c)
P = s.expand(d * F - b * H)
a0, c0 = cub(G, 1)
h = s.cancel(a0 / G)
# derivative of g F at nonzero roots
z = s.expand(G * h.diff(G))
k = c0.diff(G)


def jac(mat):
    return s.expand(z * (mat[1][0] * G + mat[1][1]) - k * (mat[0][0] * G + mat[0][1]))


j1, j2 = jac(r), jac(j)


@lru_cache(None)
def mat(n, end):
    # subinterval [0,1/2] or [1/2,1]
    a = np.empty((n + 1, n + 1), dtype=object)
    for i in range(n + 1):
        for j in range(n + 1):
            a[i, j] = (
                (2 ** (n - i) * math.comb(i, j) if j <= i else 0)
                if end == 0
                else (2**i * math.comb(n - i, j - i) if j >= i else 0)
            )
    return a


def start(poly):
    deg, exp = power_transform(poly, (G, x, q, w), ((0, 1), (0, 1), (-1, 1), (-1, 1)))
    c = np.zeros(tuple(n + 1 for n in deg), dtype=object)
    for i, v in exp.items():
        c[i] = int(v) * math.prod(math.factorial(d - k) * math.factorial(k) for k, d in zip(i, deg))
    return c


def split(c, i, b):
    if c.shape[i] == 1:
        return c
    return np.moveaxis(np.tensordot(mat(c.shape[i] - 1, b), c, axes=(1, i)), 0, i)


def check():
    todo = [([start(p) for p in (h, c0, j1, j2)], 0)]
    count = collections.Counter()
    time_max = 0
    while todo:
        data, l = todo.pop()
        for i, layer in enumerate(data):
            if np.min(layer) > 0 or np.max(layer) < 0:
                count[i] += 1
                time_max = max(time_max, l)
                break
        else:
            if l > 64:
                raise ValueError("undecided")
            i = l % 4
            for b in (0, 1):
                todo.append(([split(a, i, b) for a in data], l + 1))
    return count, time_max


def extra():
    # The algebraic number for the pure electric seed is the positive root
    # of 288+100*x-4553*x**2. Use an enclosing interval throughout.
    lo = s.Rational(262, 1000)
    hi = s.Rational(263, 1000)
    phi = 288 + 100 * x - 4553 * x * x
    assert phi.subs(x, lo) > 0 > phi.subs(x, hi)
    delta = s.resultant(h, c0, G)
    assert test(delta, (q, x), ((-1, 1), (lo, hi)))[2] == 0
    dg = a0.diff(G).subs(G, 0)
    for m, term in ((r, j1), (j, j2)):
        det = term.subs(G, 0) + dg * m[1][1]
        assert test(det, (q, w, x), ((-1, 1), (-1, 1), (lo, hi)))[2] == 0

    # Except when q=0 the two other roots have different spins, as
    # shown independently in the pure-octupole root count.
    low, high = s.Rational(384, 1000), s.Rational(385, 1000)
    a = 5880 + 203910 * x - 156240 * x * x
    b = 5 * (960 + 33856 * x - 24216 * x * x)
    c = 62927 * x * x - 13892 * x - 1920
    t = (2991 * x - 296) * 2 * b
    u = (10141 * x - 296) * 5 * a
    for p in (a, b, c, u, a - 25 * c, 100 * t - 7 * u):
        assert test(p, (x,), ((low, high),))[2] == 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    for p, rng in itertools.product(((-1, 0), (0, 1)), repeat=2):
        deg, n, bad, least, _ = test(s.expand(P / 625), [q, w, x], (p, rng, (0, 1)))
        assert deg == (6, 8, 6) and n == 441 and not bad
        assert least * 625 == 2542357949644800000
    counts, depth = check()
    assert counts == {0: 91, 1: 52, 2: 67, 3: 28} and depth == 21
    extra()
    print("PASS nonlinear coefficient, 4 x 441 entries.")
    print("PASS common direction transverse tests, 238 leaves, maximum depth 21.")
