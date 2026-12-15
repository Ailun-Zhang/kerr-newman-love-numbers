"""Independent static normalization using the published quadrupole-octupole action."""

import collections
import functools
import itertools
import json
import math
from pathlib import Path

import sympy as sy

X, Y, Z = vars_xyz = sy.symbols("X Y Z", real=True)
R2 = X**2 + Y**2 + Z**2


def solid(l, m):
    h = abs(m)
    U = X + sy.sign(m) * sy.I * Y
    if l == 2:
        return [Z**2 - R2 / 3, U * Z, U**2][h]
    if l == 3:
        return [Z**3 - 3 * Z * R2 / 5, U * (Z**2 - R2 / 5), U**2 * Z, U**3][h]
    raise ValueError(l)


@functools.lru_cache(None)
def tensor(l, m):
    shape = solid(l, m)
    assert sy.expand(sum(sy.diff(shape, z, 2) for z in vars_xyz)) == 0
    return {
        slot: sy.diff(shape, *(vars_xyz[j] for j in slot))
        for slot in itertools.product(range(3), repeat=l)
    }


@functools.lru_cache(None)
def mu(l, m):
    # The norm of the unit solid follows from the usual angular average of STF products.
    norm = sum(v * tensor(l, -m)[i] for i, v in tensor(l, m).items())
    return sy.factor(norm / (math.factorial(l) * sy.factorial2(2 * l - 1)))


def h(l):
    return sy.Rational(
        4**l * math.factorial(l + 2) * math.factorial(l - 2) * math.factorial(l) ** 2,
        math.factorial(2 * l + 1) * math.factorial(2 * l),
    )


@functools.lru_cache(None)
def action(legs):
    # Eq. (7) of arXiv:2612.01349. Four labeled derivatives, including repeated slots.
    if tuple(l for l, m in legs) != (2, 2, 3, 3):
        raise ValueError(legs)
    t1 = t2 = t3 = 0
    for q1, q2 in itertools.permutations(legs[:2]):
        E, F = tensor(*q1), tensor(*q2)
        for o1, o2 in itertools.permutations(legs[2:]):
            A, B = tensor(*o1), tensor(*o2)
            for i, j, k, l, r in itertools.product(range(3), repeat=5):
                t1 += E[i, j] * F[i, j] * A[k, l, r] * B[k, l, r]
                t2 += E[i, j] * F[j, k] * A[i, l, r] * B[k, l, r]
                t3 += E[i, j] * F[k, l] * A[i, k, r] * B[j, l, r]
    return sy.factor(sy.Rational(16, 1002375) * (18 * t1 - 35 * t2 - 10 * t3))


def applied_alpha(tri, output):
    l, m = output
    terms = tuple(sorted(tri + ((l, -m),)))
    n = math.prod(math.factorial(v) for v in collections.Counter(tri).values())
    return sy.factor(action(terms) / (n * mu(l, m) * h(l)))


def main():
    rows = json.loads((Path(__file__).parent / "static.json").read_text(encoding="utf-8"))
    checked = 0
    for row in rows:
        if row["family"] != "2233":
            continue
        a = applied_alpha(tuple(map(tuple, row["applied"])), tuple(row["measured"]))
        assert a == sy.Rational(row["static"]), (row, a)
        checked += 1
    assert checked == 21
    print("Independent static STF values passed", checked)


if __name__ == "__main__":
    main()
