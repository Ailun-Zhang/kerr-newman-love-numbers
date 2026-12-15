"""Exact count of the simultaneous (3,3) zeros at every subextremal charge.

The mode weights may be complex. Under the fixed Fourier convention both
real and imaginary parts of the cubic connection vanish at the three nodes.
No numerical grid enters the zero count.
"""

import sympy as sp
from mpmath import mp
from octupole import branches, electric_node, forms, response


def transformed(p, v, x, a=0, b=1):
    """Map the open interval a<x<b to positive v by x=(a+b*v)/(1+v)."""
    n = sp.degree(p, x)
    return sp.expand(sp.cancel((1 + v) ** n * p.subs(x, (a + b * v) / (1 + v))))


def signs(p, v, n):
    p = sp.Poly(p, v)
    assert p.degree() == n
    return tuple(int(sp.sign(p.nth(i))) for i in range(n + 1))


def count():
    q, w, x, t, u, y = sp.symbols("q w x t u y", real=True)
    f, h = forms(q, x, w, 1)
    # B=0 is impossible for a nontrivial zero. The leading coefficient
    # of f as a quadratic in w is strictly positive for 0<=x<=1.
    f2 = sp.expand(f).coeff(w, 2)
    assert sp.expand(f2 - 5880 - x * (203910 - 156240 * x) - 160875 * q * q * x * x) == 0
    assert 203910 > 156240
    # Balanced branch w=0. All other common roots have w nonzero.
    assert sp.resultant(f.subs(w, 0), h.subs(w, 0), x) != 0
    z0 = (50 + 2 * sp.sqrt(328441)) / 4553
    assert sp.simplify(h.subs({x: z0, w: 0})) == 0 and 0 < z0 < sp.Rational(3, 10)
    assert sp.Poly(h.subs(w, 0), x).count_roots(0, 1) == 1

    # Unbalanced branches. The factor 3x-4 never vanishes for a black hole.
    P = sp.cancel(sp.resultant(f, h, w) / (3 * x - 4))
    P = sp.expand(P.subs(q, sp.sqrt(t)))
    assert sp.Poly(P, x, t).degree_list() == (9, 3)
    R = transformed(transformed(P, y, x), u, t)
    c = [R.coeff(y, i) for i in range(10)]
    rows = [signs(v, u, 3) for v in c]
    assert rows == [(-1,) * 4] * 6 + [(1,) * 4, (-1, 1, 1, 1), (-1, -1, -1, 1), (-1,) * 4]
    # c7 and c8 each have one sign change. The order of their roots follows
    # by evaluating at u=1. Hence at most two variations in increasing y.
    assert c[7].subs(u, 1) > 0 and c[8].subs(u, 1) < 0
    Q = 5760 + 731760 * x + 15953872 * x**2 - 58570729 * x**3 + 31249212 * x**4
    assert sp.expand(P.subs(t, 0) + 141960 * (7 + 248 * x) * Q**2) == 0
    lo, hi = sp.Rational(384, 1000), sp.Rational(385, 1000)
    assert Q.subs(x, lo) > 0 > Q.subs(x, hi)
    assert sp.Poly(Q, x).count_roots(0, 1) == 1
    # The value at that root is positive for every 0<t<=1.
    for j in (1, 2, 3):
        assert signs(transformed(P.coeff(t, j), y, x, lo, hi), y, 9) == (1,) * 10
    # P(0), P(1) are negative by c0,c9. There are exactly two distinct
    # interior roots for t>0. Each is simple, excluding conjugate pairs of w.
    # At q=0 solve the two affine equations for w^2.
    constant = f.subs({q: 0, w: 0})
    top = f2.subs(q, 0)
    assert constant.subs(x, lo) < 0 and sp.diff(constant, x).subs(x, lo) < 0
    assert sp.expand((top + constant).subs(x, hi)) > 0
    # f cannot reach w=+-1. Its constant and linear x coefficients are
    # positive, and f(1) has strictly positive minimum at either endpoint w.
    for s in (1, -1):
        fs = sp.Poly(f.subs(w, s), x)
        assert fs.nth(0) == 7800 and fs.nth(1) == 217802 + 2600 * s * q
        end = sp.expand(fs.eval(1))
        assert sp.discriminant(end, q) < 0 and end.subs(q, 0) == 6435
    # At t=0 the two simple w-branches start at opposite real roots.
    # The Jacobian there is nonzero because Q is squarefree and w!=0.
    assert sp.gcd(Q, sp.diff(Q, x)) == 1
    assert (
        sp.expand(sp.resultant(f.subs(q, 0).subs(w**2, u), h.subs(q, 0).subs(w**2, u), u) + 26 * Q) == 0
    )
    print("Three and only three real ratios, also allowing relative phases. All have |g/v|<1.")

    # A pure electric external octupole has w=-q. Isolate the extra
    # cancellation at nonzero charge using t=q^2.
    f0, h0 = [sp.expand(a.subs(w, -q).subs(q, sp.sqrt(t))) for a in (f, h)]
    Z = sp.resultant(f0, h0, x)
    print("Pure electric resultant, up to constant:", sp.factor_list(Z)[1])
    # The unphysical common roots are filtered by the linear subresultant.
    steps = sp.subresultants(f0, h0, x)
    line = steps[-2]
    assert sp.degree(line, x) == 1
    a, c = sp.Poly(line, x).all_coeffs()
    assert sp.gcd(a, Z).is_number
    zexpr = sp.cancel(-c / a)
    # Squarefree real-root isolation and rational bounds for z on each box.
    good = []
    for (l, r), multiplicity in sp.intervals(Z, eps=sp.Rational(1, 10**22), inf=0, sup=1):
        if l >= 1 or r <= 0:
            continue
        assert 0 < l <= r < 1 and multiplicity == 1

        def val(P):
            s = sp.sign(P.subs(t, l))
            assert s and (l == r or sp.Poly(P, t).count_roots(l, r) == 0)
            return s

        if val(a) * val(-c) > 0 and val(a) * val(a + c) > 0:
            good.append((l, r))
    assert len(good) == 1
    l, r = good[0]
    assert sp.Rational(4347, 10**5) < l <= r < sp.Rational(4348, 10**5)
    # Exclude a tangency at that joint zero.
    det = sp.det(sp.Matrix([f0, h0]).jacobian([t, x]))
    numer = sp.cancel(det.subs(x, zexpr)).as_numer_denom()[0]
    assert sp.Poly(numer, t).count_roots(l, r) == 0
    print("Unique pure electric joint zero with q>0 and chi>0, nonzero Jacobian.")


def samples():
    mp.dps = 75
    errors = []
    for i in range(-50, 51):
        q = mp.mpf(i) / 51
        for sign, (w, r, s, chi) in branches(q).items():
            assert abs(r) < 1 and 0 < s < 1 and mp.sign(w) == sign
            measured = response(q, chi, r, 1)
            errors.extend(abs(v) for row in measured.values() for v in row)
    q, chi = electric_node()
    errors.extend(abs(v) for row in response(q, chi, 0, 1).values() for v in row)
    print("Pure electric point (q, chi) =", mp.nstr(q, 27), mp.nstr(chi, 27))
    print("Largest absolute residual at 75 digits =", mp.nstr(max(errors), 5))
    assert max(errors) < mp.mpf("1e-60")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    count()
    samples()
