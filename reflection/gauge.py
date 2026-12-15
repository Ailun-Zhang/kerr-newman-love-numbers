"""Signed reflection of stationary Kerr Hertz modes in the full quotient.

Use python -B reflection/gauge.py from the repository root. The only
nonstandard dependency is python-flint. No numerical sampling is used.
Units, signs and the two polarizations follow bridge/gravity_projectors.py.
"""
from functools import lru_cache
from math import prod
from pathlib import Path
import sys

import flint as ft

ft.ctx.threads = 1
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bridge'))
import gravity_projectors as gp


# Work in the same polynomial ring as the raw gravity quotient. Add the
# reflected factors, the two gauge divisors and the angular normalizations.
C = gp.C
r0, u0, y0, l0, m0, t0, b0 = C.gens()
one = C.constant(1)
factors = (*gp.bases, 2 - r0 + u0*y0, 2 - r0 - u0*y0, m0, u0, l0, l0 - 2)
zeros = (0,) * len(factors)


@lru_cache(None)
def product_of_powers(p):
    return prod((x**n for x, n in zip(factors, p) if n), start=one)


def as_rat(a):
    return a if isinstance(a, Fraction) else Fraction(a)


class Fraction:
    """Rational function with a denominator built from listed factors."""

    def __init__(self, p, e=zeros):
        p = p if isinstance(p, ft.fmpq_mpoly) else C.constant(p)
        if not p:
            self.p, self.e = p, zeros
            return
        exp = list(e)
        for k, base in enumerate(factors):
            while exp[k]:
                quotient, rest = divmod(p, base)
                if rest:
                    break
                p = quotient
                exp[k] -= 1
        self.p, self.e = p, tuple(exp)

    def __bool__(self):
        return bool(self.p)

    def __neg__(self):
        return Fraction(-self.p, self.e)

    def __add__(self, other):
        other = as_rat(other)
        if not self:
            return other
        if not other:
            return self
        e = tuple(map(max, self.e, other.e))

        def scale(w):
            return w.p * product_of_powers(tuple(a-b for a, b in zip(e, w.e)))

        return Fraction(scale(self) + scale(other), e)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-as_rat(other))

    def __rsub__(self, other):
        return as_rat(other) + (-self)

    def __mul__(self, other):
        other = as_rat(other)
        return Fraction(self.p * other.p, tuple(a+b for a, b in zip(self.e, other.e)))

    __rmul__ = __mul__

    def __truediv__(self, k):
        return Fraction(self.p / k, self.e)

    def d(self, i):
        a = Fraction(self.p.derivative(i), self.e)
        for k, n in enumerate(self.e):
            if n and factors[k].derivative(i):
                e = list(self.e)
                e[k] += 1
                a -= Fraction(n * self.p * factors[k].derivative(i), tuple(e))
        return a


def reciprocal(k):
    return Fraction(1, tuple(int(n == k) for n in range(len(factors))))


r, u, y, L, m, T, B = map(Fraction, C.gens())
Z, W, D, A, S = map(Fraction, gp.bases)
rd, rs, rm, ru, rl, rl2 = map(reciprocal, (2, 4, 7, 8, 9, 10))
x = r - 1
q = u*m
indices = range(3)


def drow(f, j, phase):
    """Coefficients of 1,T stand for W0,W0' with W0(x)=U_R(-x)."""
    a = f.d(5)
    assert not a.d(5)
    w2 = (L - j*(j-1) + (2*(j-1)*x + 2*q)*T)*rd
    return f.d(0) + (f-a*T)*T + a*w2 + phase*rd*f


def dy(f):
    """Coefficients of 1,B stand for the scalar harmonic H and J=S H'."""
    a = f.d(6)
    assert not a.d(6)
    return f.d(2) + (f-a*B)*B*rs + a*(m*m*rs-L)


def jets(j):
    """Reflected and past jets with the common phases suppressed."""
    reflected = [Fraction(1)]
    for _ in range(2*j):
        reflected.append(drow(reflected[-1], j, 0))
    v = D*rl*reflected[-1]
    if j == 2:
        v *= D*rl2
    past = [v]
    for _ in range(2*j):
        past.append(drow(past[-1], j, -2*q))
    assert not (D*past[2] + (2*(1-j)*x+2*q)*past[1] - (L-j*(j-1))*v)
    norm = L if j == 1 else L*(L-2)
    assert not (past[-1]*D*(1 if j == 1 else D) - norm)
    return reflected, past


def pull(raw, reflected, jet):
    """Apply the chart map and replace U^(k), J with the chosen jets."""
    f = raw.num
    if reflected:
        # Each radial derivative and J acquire an extra minus. The signs
        # from the harmonic and the azimuthal pi shift give (-1)^ell.
        f = f.compose(2-r0, u0, -y0, l0, m0, -t0, -b0)
        a, b, c, d, e = raw.pow
        exps = (0, 0, c, d, e, a, b) + (0,)*(len(factors)-7)
    else:
        exps = raw.pow + (0,)*(len(factors)-5)
    table = [{} for _ in jet]
    for key, coef in f.terms():
        idx = list(map(int, key))
        n = idx[5]
        idx[5] = 0
        assert idx[6] <= 1
        table[n][tuple(idx)] = coef
    return sum((Fraction(C.from_dict(h), exps)*v for h, v in zip(table, jet) if h),
               Fraction(0))


def quotient(eps):
    """Return (delta gamma, delta X, delta Xbar) of I R + A."""
    dh, alpha = gp.quotient(eps)
    df = gp.field(eps)[0][0]
    # alpha is Z^2 delta(d Ebar)/2. Check every spatial component before
    # fixing the primitive, including the two independent radial coefficients.
    for i in range(1, 4):
        expected = gp.Z*gp.Z*gp.nabla(df, i) if eps == -1 else gp.z
        assert not any(gp.reduce_vacuum(alpha[i] - expected))
    X = gp.Z*gp.Z*df if eps == -1 else gp.z
    Xbar = gp.W*gp.W*df if eps == 1 else gp.z
    print("Gravity, helicity", eps, "Ernst gradient tests passed:", 6)
    jetref, jetpast = jets(2)

    def calc(refl):
        jet = jetref if refl else jetpast

        def apply(v):
            return pull(v, refl, jet)

        sign = -1 if refl else 1
        # Jacobian for (r,y,psi) pulled back to (x,y,w). The two scalars
        # carry the extra minus sign in the signed reflection.
        jac = [[sign, 0, 0], [0, sign, 0], [sign*u*rd, 0, 1]]
        raw = [[apply(dh[i+1][k+1]) for k in indices] for i in indices]
        h = [[sum(jac[a][i]*jac[b][k]*raw[a][b] for a in indices for b in indices)
              for k in indices] for i in indices]
        return h, sign*apply(X), sign*apply(Xbar)

    h1, v1, w1 = calc(True)
    h2, v2, w2 = calc(False)
    h = [[h1[i][k] + h2[i][k] for k in indices] for i in indices]
    return h, v1+v2, w1+w2


def check_gravity(eps):
    h, v, w = quotient(eps)
    bg = [A*rd, A*rs, -D*S]
    Y = [(v+w)/2, (w-v)*ru/2]
    Y.append(-(h[2][2] - Y[0]*bg[2].d(0) - Y[1]*bg[2].d(2))*rd*rs*rm/2)

    def d(f, i):
        # Include the remaining common exp(m w - q I).
        return drow(f, 2, -q) if i == 0 else dy(f) if i == 1 else m*f

    assert not (v - Y[0] + u*Y[1]) and not (w - Y[0] - u*Y[1])
    assert not (Y[0] - eps*u*Y[1])
    # Yx, Yy and S Yw have no 1/m, 1/u or 1/S pole after cancellation.
    for f in (Y[0], Y[1], S*Y[2]):
        assert not any(f.e[k] for k in (3, 4, 7, 8, 10))
    # Y acting on sqrt(S) exp(+-w) should have the corresponding smooth
    # Fourier power. For sign(m) this requires one extra factor of S.
    endpoints = 0
    for signm in (-1, 1):
        for pole in (-1, 1):
            f = -y*Y[1] + signm*S*Y[2]
            assert not f.p.compose(r0, u0, pole*one, l0, m0, t0, -signm*pole*m0)
            endpoints += 1
    print("Gravity, helicity", eps, "axis tests passed:", endpoints)
    rem = []
    for i in indices:
        for k in range(i, 3):
            expr = h[i][k] - bg[i]*d(Y[i], k) - bg[k]*d(Y[k], i)
            if i == k:
                expr -= Y[0]*bg[i].d(0) + Y[1]*bg[i].d(2)
            rem.append(len(expr.p))
    print("Gravity, helicity", eps, "nonzero monomials (xx,xy,xw,yy,yw,ww):", rem)
    assert rem == [0]*6


def check_maxwell(eps):
    wr, va = jets(1)
    # Compare numerators over x-eps*u*y. (-1)^(ell+1) for the past
    # branch gives an extra minus sign relative to the common phase.
    ref = wr[0] + eps*u*(B+eps*m)*rl*wr[1]
    past = va[0] + eps*u*(B-eps*m)*rl*va[1]
    rem = ref - past
    print("Maxwell, helicity", eps, "nonzero potential monomials:", len(rem.p))
    assert not rem


if __name__ == '__main__':
    for eps in (1, -1):
        check_maxwell(eps)
    for eps in (1, -1):
        check_gravity(eps)
    print("PASS signed quotient reflection, arbitrary on-shell jets")
