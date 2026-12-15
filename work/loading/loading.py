"""Distance weighting of the four physical 2266 tests. Inputs q=Q/M and chi=a/M."""
from fractions import Fraction
import argparse
import mpmath as mp
import sympy as sp

z, t = sp.symbols('z t', real=True)  # z = (a/b)^2, t = q^2
# Lower test on one 22 leg. Rows are ordered by increasing degree in z,
# columns by increasing degree in t. The V channel strips the signed -q.
P1 = {
    'G': (40999992415524016875, (
        (190965600, 555622200, 182290500),
        (-38220143112, 13237788666, 12981859065),
        (-927171208424, 143543157022, 207413471965),
        (-7131664840104, -56782239318, 993362072535),
        (-11549903242680, -394427065230, 1311471990675),
        (-4094365136400, 57504100500, 470724061500))),
    'V': (803921419912235625, (
        (7698600, 10514700),
        (-941275322, 705971491),
        (-22743342284, 11445017197),
        (-179737463724, 58265208687),
        (-292115100420, 83627682435),
        (-103474220850, 33549966450))),
}


def polynomials(channel):
    """Return P1, P3, P4 and the forward root data A, B as exact polynomials."""
    den, table = P1[channel]
    low = sum(v*z**i*t**j for i, row in enumerate(table)
              for j, v in enumerate(row))
    p1 = sp.Rational(2**25, den)*(1+3*z)*low
    if channel == 'G':
        a = 70728 + 205786*t + 67515*t**2
        b = 5852968 + 523864*t - 659120*t**2
        dc = 176891715
    else:
        a = 8554 + 11683*t
        b = 453024 - 116688*t
        dc = 10405395
    # Labeled test derivative (2!) times mu_66 times the forward beta.
    norm = sp.Rational(384*1024**2, 231*1486485*dc)
    prod = sp.prod(1+(sp.Rational(36, k*k)-1)*z for k in range(1, 6))
    p4 = norm*prod*(b*z-a)
    return p1, -2*p1-p4, p4, a, b


def numeric(channel):
    return sp.lambdify((z, t), polynomials(channel), "mpmath")


def evaluate(func, s, charge_squared):
    """Response and scale slopes after stripping M^17 (1-t)^(13/2) (1,-q)."""
    if not abs(s) < 1 or not 0 <= charge_squared < 1:
        raise ValueError("Require |a|<b and |Q|<M")
    p1, p3, p4, _, _ = func(s*s, charge_squared)
    tangent = mp.tanh(2*mp.pi*s/mp.sqrt(1-s*s))
    rho = (1+3*tangent**2)/(3+tangent**2)
    pref = mp.pi*s/(2*tangent) if s else mp.mpf(1)/4
    c1, c3, c4 = -pref*p1, -pref*p3, pref*rho*p4
    ray = (2*c1+c3+c4)/4
    loading = (6*c1+7*c3+7*c4)/20
    return {
        'C1=C2': c1, 'C4': c4, 'distance': loading, 'C3': c3,
        'distance-ray': loading-ray, 'ray': ray, 'reduced loop': c4-(2*c1+c3)/3,
        'scale slope / i': -2*s*p1/5,
    }


def roots(func, charge_squared):
    """Find the five spin magnitudes in s with bisection on proven brackets."""
    _, _, _, a, b = func(mp.mpf(0), charge_squared)
    forward = mp.sqrt(a/b)
    left = mp.sqrt(mp.mpf(1)/10)
    right = mp.sqrt(mp.mpf(11)/50)
    brackets = {
        'C1=C2': (mp.mpf(0), forward), 'distance': (forward, left),
        'C3': (left, right), 'distance-ray': (left, right),
    }

    def solve(key):
        def f(x):
            return evaluate(func, x, charge_squared)[key]

        lo, hi = brackets[key]
        if f(lo)*f(hi) >= 0:
            raise ArithmeticError("Failed sign bracket for " + key)
        return mp.findroot(f, (lo, hi), solver='bisect',
                           tol=mp.power(10, -mp.mp.dps+10), maxsteps=4*mp.mp.dps)
    return [solve('C1=C2'), forward, solve('distance'), solve('C3'), solve('distance-ray')]


def number(s):
    val = Fraction(s)
    return mp.mpf(val.numerator)/val.denominator


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--charge', default='0', help='signed Q/M, decimal or fraction')
    parser.add_argument('--spin', help='optional signed a/M, decimal or fraction')
    args = parser.parse_args()
    mp.mp.dps = 60
    q = number(args.charge)
    if abs(q) >= 1:
        parser.error('Require |Q| < M')
    scale = mp.sqrt(1-q*q)
    chi = number(args.spin) if args.spin is not None else None
    if chi is not None and abs(chi) >= scale:
        parser.error('Require chi^2 + q^2 < 1')
    print('Nonzero roots in |chi| ordered by C1=C2, C4, distance, C3, distance-ray')
    for channel in ('G', 'V'):
        if not q and channel == 'V':
            print('V test vanishes identically at Q=0')
            continue
        func = numeric(channel)
        result = roots(func, q*q)
        print(channel, *[mp.nstr(x*scale, 18) for x in result])
        if chi is not None:
            print('Signed paired values divided by M^17, including the electric test sign')
            multiplier = scale**13*(1 if channel == 'G' else -q)
            for key, value in evaluate(func, chi/scale, q*q).items():
                print(' ', key, mp.nstr(value*multiplier, 18))


if __name__ == '__main__':
    main()
