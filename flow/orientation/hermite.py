"""Hermite trace form of the affine system and its real solution count."""

from pathlib import Path
from functools import lru_cache
import sys, itertools, collections
import flint as f

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "octupole"))
from orientation import blocks, det
from octupole import forms
import sympy as s

f.ctx.threads = 1
Q = f.fmpq
M = f.fmpq_mat


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def shift(a, i, k=1):
    return a[:i] + (a[i] + k,) + a[i + 1 :]


def roots(q, w, x, check=True):
    """q is Q/M, w the seed ratio and x the squared spin fraction.
    Return (even form, odd form, pairs, sign at the origin). Each form
    has (rank, signature) on the real and imaginary combinations of
    conjugate monomials. Requires a nonvanishing leading resultant.
    """
    q, w, x = map(s.Rational, (q, w, x))
    R, I = map(s.Matrix, blocks(q, w, x))
    g, e = s.symbols("g e")
    p, h = forms(q, x, g, e)
    cubics = [
        [Q(str(s.Poly(z, g, e).coeff_monomial(g**a * e ** (3 - a)))) for a in range(4)]
        for z in (g * p, 5 * h)
    ]
    lin = [[Q(str(k)) for k in row] for row in ((R + I).row_join(R - I) / 2).tolist()]
    # The leading equations separate into a binary cubic pair and its
    # conjugate. Each has Hilbert function 1,2,3,2,1. All products of the
    # nine standard monomials and their conjugates form an 81 element basis.
    base = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]
    subs = {}
    for n in range(3, 6):
        mat = []
        for i in range(2):
            for k in range(n - 2):
                coeff = [Q(0)] * (n + 1)
                coeff[k : k + 4] = cubics[i]
                mat.append(coeff)
        N = M(mat)
        d = 2 * (n - 2)
        assert N.rank() == d
        red, _ = N.rref()
        piv = [next(j for j in range(n + 1) if red[i, j]) for i in range(d)]
        free = [j for j in range(n + 1) if j not in piv]
        base.extend((i, n - i) for i in free)
        inv = M([[row[j] for j in piv] for row in mat]).inv()
        for row, j in enumerate(piv):
            ans = collections.defaultdict(lambda: Q(0))
            for a in free:
                ans[(a, n - a, 0, 0)] -= red[row, a]
            for idx in range(d):
                i, k = divmod(idx, n - 2)
                for m, L in enumerate(lin[i]):
                    ans[shift((k, n - 3 - k, 0, 0), m)] -= inv[row, idx] * L
            subs[(j, n - j)] = {k: v for k, v in ans.items() if v}
    assert len(base) == 9
    mons = [a + b for a in base for b in base]
    where = {h: i for i, h in enumerate(mons)}

    # At a fixed degree, eliminate pivot monomials with the leading pair.
    # Their inhomogeneous remainders are two degrees lower.
    @lru_cache(None)
    def normal(a):
        if a in where:
            return {where[a]: Q(1)}
        rev = a[:2] in base
        if rev:
            a = a[2:] + a[:2]
        k = a[:2]
        if sum(k) > 5:
            k = (min(k[0], 5), 5 - min(k[0], 5))
        diff = (a[0] - k[0], a[1] - k[1], a[2], a[3])
        h = collections.defaultdict(lambda: Q(0))
        for mon, c in subs[k].items():
            arg = plus(diff, mon)
            if rev:
                arg = arg[2:] + arg[:2]
            for z, t in normal(arg).items():
                h[z] += c * t
        return {k: v for k, v in h.items() if v}

    mul = []
    for i in range(4):
        L = M(81, 81)
        for b, a in enumerate(mons):
            for j, v in normal(shift(a, i)).items():
                L[j, b] = v
        mul.append(L)
    if check:
        assert all(a * b == b * a for a, b in itertools.combinations(mul, 2))
        eye = M(81, 81)
        for i in range(81):
            eye[i, i] = 1
        for k in (0, 2):
            for i in (0, 1):
                eq = M(81, 81)
                for j, coeff in enumerate(cubics[i]):
                    v = eye
                    for r in range(3):
                        v = v * mul[k + (r >= j)]
                    eq = eq + v * coeff
                for j, coeff in enumerate(lin[i]):
                    eq = eq + mul[(j + k) % 4] * coeff
                assert eq == M(81, 81)
    tr = []
    for a in mons:
        t = Q(0)
        for j, b in enumerate(mons):
            t += normal(plus(a, b)).get(j, Q(0))
        tr.append(t)

    @lru_cache(None)
    def trace(a):
        return sum((tr[j] * c for j, c in normal(a).items()), Q(0))

    def flip(a):
        return a[2:] + a[:2]

    def signature(neg):
        # Conjugation swaps the two pairs. The real basis is m+m*,
        # i(m-m*), with one copy for each orbit and no odd fixed elements.
        # Cross terms of the two subspaces have zero trace. Positive diagonal
        # rescalings do not affect the inertia.
        rows = [a for a in mons if a < flip(a) or (a == flip(a) and not neg)]
        sign = -1 if neg else 1
        mat = M([[trace(plus(a, flip(b))) + sign * trace(plus(a, b)) for a in rows] for b in rows])
        # Scale by a common positive integer and compute the characteristic polynomial.
        A, den = mat.numer_denom()
        assert den > 0
        pol = A.charpoly()
        signs = [1 if v > 0 else -1 for v in pol if v]
        pos = sum(j != k for j, k in zip(signs, signs[1:]))
        nz = pol.degree() - next(j for j, v in enumerate(pol) if v)
        return (nz, 2 * pos - nz)

    a, b = signature(False), signature(True)
    normal.cache_clear()
    trace.cache_clear()
    if a[0] + b[0] != 81 or not R.det() or not I.det():
        raise ValueError("Singular sample. This routine reports only regular counts.")
    return (a, b, (a[1] + b[1] - 1) // 2, 1 if det(R.tolist()) > 0 else -1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    # Here x is s squared. For q=1/3 the physical quadrupole ratio is 5/7.
    cases = [
        ((0, 0, "1/4"), (5, 4, 4, 1)),
        ((0, 0, "81/256"), (11, 0, 5, -1)),
        (("1/3", "1/2", "1/2"), (13, -2, 5, -1)),
        ((0, 0, "9/25"), (21, -6, 7, -1)),
        ((0, 0, "16/25"), (17, 2, 9, -1)),
    ]
    for args, (p, n, number, sgn) in cases:
        result = roots(*args)
        assert result == ((45, p), (36, n), number, sgn), (args, result)
        assert number >= (9 - sgn) // 2
        print("PASS", args, "real solutions", p + n, "nonzero pairs", number)
