"""Static, conservative, circular exterior crossed response with zero helical flux.
No assumption of an equilibrium with an absorbing rotating horizon."""

from stationary import *


def mirror(field):
    g, A = field
    sg = (-1, 1, 1, -1)
    return mat(lambda i, j: g[i][j] * sg[i] * sg[j]), [-sg[i] * A[i] for i in I]


def nonzero(t):
    return [v for a in t[0] for v in a if v] + [v for v in t[1] if v]


def derEq(h, k):
    return scale(plus(eq(h, k + 1, 0), scale(eq(h, k - 1, 0), -1)), z ** (4 - k) / 2)


def axial(m, typ="G", second="G"):
    f1 = solve_fields(2, m, spec=typ)[0]
    f2 = mirror(solve_fields(2, m, spec=second)[0])
    assert not nonzero(eq(f2, 2, -m))
    src = cross(f1, f2, m, -m)
    if typ != second:
        src = scale(plus(src, cross(mirror(f1), mirror(f2), -m, m)), f.fmpq(1, 2))
    print(
        "noncircular terms",
        [(i, j) for i in I for j in range(i, 4) if i in (0, 3) and j in (1, 2) and src[0][i][j]],
    )
    res = src
    logres = empty()
    out = empty()
    log = {}
    for n in range(8):
        k = 4 - n
        lm = 4 + n
        if k == -3:
            hl, _, lterms, _ = solve(level(logres, n), k, 0, lm, {(2, 3): {}, (2, 6): {}})
            print("log dressing δg and δA", lterms)
            logres = plus(logres, eq(scale(hl, z**n), 4, 0))
            res = plus(res, derEq(hl, k))
            assert not level(logres, n)
        fixed = {(4, 0): {}, (4, 6): {}} if n == 0 else {}
        sol, free, terms, addlog = solve(level(res, n), k, 0, lm, fixed, k in (-2, -3))
        print("degree", k, "log terms", addlog, flush=True)
        add = scale(sol, z**n)
        res = plus(res, eq(add, 4, 0))
        if addlog:
            lg = empty()
            for symbol, v in addlog.items():
                ld = shape(4 if symbol == "g" else 8, 1, 0) if k == -2 else generator(symbol, 2, 0)
                lg = plus(lg, scale(ld, v))
            res = plus(res, derEq(lg, k))
            logres = plus(logres, eq(scale(lg, z**n), 4, 0))
            log[k] = addlog
        assert not level(res, n) and not level(logres, n)
    return log


if __name__ == "__main__":
    import sys

    axial(int(sys.argv[1]), *sys.argv[2:])
