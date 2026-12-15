"""Exact sign certificates for the distance-path thresholds. No grid fitting."""
import sympy as sp
from loading import polynomials, z, t

if not __debug__:
    raise RuntimeError("Enable Python assertions")

small = sp.Rational(1, 10)
large = sp.Rational(11, 50)
u, v = sp.symbols('u v', positive=True)


def transport(poly, var, aux, lo, hi):
    """Replace var by (lo+hi*aux)/(1+aux), clearing a positive denominator."""
    rows = sp.Poly(poly, var).all_coeffs()[::-1]
    n = len(rows)-1
    return sp.expand(sum(b*(lo+hi*aux)**j*(1+aux)**(n-j) for j, b in enumerate(rows)))


def positive(p, interval=None):
    """All coefficients, including the four endpoint corners, are strictly positive."""
    if interval is not None:
        p = transport(p, z, u, *interval)
    else:
        assert not p.has(z)
    p = transport(p, t, v, 0, 1)
    h = sp.Poly(p, u, v)
    i, j = h.degree_list()
    assert all(h.nth(a, b) > 0 for a in range(i+1) for b in range(j+1)), h


def sign_pattern(p, signs):
    terms = sp.Poly(p, z).all_coeffs()[::-1]
    assert len(terms) == len(signs)
    for val, sign in zip(terms, signs):
        positive(val if sign == '+' else -val)


def check_channel(kind):
    p1, p3, p4, a, b = polynomials(kind)
    positive(a)
    positive(small*b-a)
    positive(b)
    assert not sp.expand(2*p1+p3+p4)
    assert not sp.expand((p3-p1).subs(z, 0))
    sign_pattern(p1, '+------')
    vals = sp.Poly(p1, z).all_coeffs()[::-1]
    positive(-sum(val*a**j*b**(6-j) for j, val in enumerate(vals)))
    # Distance path. Its numerator is affine in rho, so both coefficient
    # signs and the upper bracket hold on the entire rho interval.
    for rho in (sp.Rational(1, 3), sp.Integer(1)):
        f = 7*(1+rho)*p4 + 8*p1
        sign_pattern(f, '--+++++')
        positive(f.subs(z, small))
    # Difference of paths and individual C3. On the middle interval
    # P3/P4 falls strictly and rho rises strictly.
    positive(p3, (0, small))
    positive(sp.cancel((p3-p1)/z), (0, small))
    positive(p3*p4.diff(z)-p3.diff(z)*p4, (small, large))
    positive(-200*p3-p4, (large, 1))
    # For z>=11/50 and x=2 pi sqrt(z/(1-z)) use pi>3, x>3 and
    # 1-rho=2/(1+2 cosh(2x)). A four-term Taylor lower bound suffices.
    assert 36*large > 9*(1-large)
    assert sum(sp.Rational(6**(2*i), sp.factorial(2*i)) for i in range(4)) > 100
    print('PASS exact coefficient signs and root brackets', kind)


def main():
    for kind in 'GV':
        check_channel(kind)
    g1, _, g4, ag, bg = polynomials('G')
    e1, _, e4, ae, be = polynomials('V')
    positive(sp.cancel((bg*ae-ag*be)/(1-t)))
    positive(sp.cancel((g1*e4-e1*g4)/(z*(1-t))), (0, large))
    # Exact equatorial projection of a fixed point source.
    h, yy = sp.symbols('h yy')
    data = {}
    for ell, m in ((2, 2), (6, 2), (6, 6), (3, 1), (3, 3)):
        x = sp.sqrt(1-yy**2)*(h+1/h)/2
        coeff = sp.expand(sp.legendre(ell, x)).coeff(h, m)
        poly = sp.diff(sp.legendre(ell, yy), yy, m)
        monic = poly / sp.Poly(poly, yy).LC()
        data[ell, m] = sp.factor(sp.cancel(coeff/((1-yy**2)**sp.Rational(m, 2)*monic)))
    assert tuple(data.values()) == tuple(map(sp.Rational, ('3/8', '3465/1024', '231/1024', '-15/16', '5/16')))
    assert data[2, 2]**2*data[6, 2]*data[6, 6] == sp.Rational(7203735, 67108864)
    assert data[3, 1]**3*data[3, 3]/3 == -sp.Rational(5625, 65536)
    print('PASS mass-before-electric ordering and point-source projection')


if __name__ == '__main__':
    main()
