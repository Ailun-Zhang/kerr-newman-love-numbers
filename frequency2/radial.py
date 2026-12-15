"""An independent ring calculation with both spin weights.

Variables M=1, p=i*m*a, V=i*omega, a2=a^2, H=ln(r/R). Use no choice of
frequency-dependent homogeneous decays. The zeroth-order Kerr solution is
the future-regular polynomial. The real part uses real spin and frequency.
"""

from pathlib import Path
import argparse
import json
import sympy as sy

p, a2, H, V = sy.symbols("p a2 H V")
A, B, C, D = sy.symbols("A B C D")
hminus, hplus = sy.symbols("hminus hplus")


def derivative(k, field):
    """Euler derivative before the common 2 V logarithm was removed."""
    return (k + 2 * V) * field + sy.diff(field, H)


def radial(s):
    """Large-r polynomials through V^2 for ell=2 and s=+2,-2."""
    g = 2 + s
    assert g in (0, 4)
    # Cosine couples l=2 to itself and l=3. Verify the coefficient
    # a^2*lambda_2 of -(a omega)^2 in the radial operator.
    cosine2 = -(p**2) / 9
    coupling = (9 * a2 + p**2) / 63
    lambda2 = a2 - cosine2 - coupling * (1 + sy.Rational(16, 6))
    assert sy.expand(lambda2 - 10 * (9 * a2 + p**2) / 189) == 0

    def same(k, field):
        return (
            derivative(k - g + 5, derivative(k - g, field))
            - 10 * p * V * field / 3
            + lambda2 * V**2 * field
        )

    def below(k, field):
        return -2 * derivative(k - s, derivative(k, field)) + 2 * (p - a2 * V) * derivative(
            k, field
        )

    def twice_below(k, field):
        return a2 * derivative(k - 1, derivative(k, field))

    def above(k, field):
        return -2 * V * derivative(k + 1 - 2 * s, field)

    amplitudes = [0, A, B] if s == -2 else [0, C, D]
    rows = []
    for n in (0, 1, 2):
        out = {}

        def field(k):
            return sum(block.get(k, 0) * V**j for j, block in enumerate(rows + [out]))

        for k in range(g + n, g - 8 + n, -1):
            source = sy.expand(
                -same(k, field(k))
                - below(k + 1, field(k + 1))
                - twice_below(k + 2, field(k + 2))
                - above(k - 1, field(k - 1))
            ).coeff(V, n)
            shift = k - g
            factor = shift * (shift + 5)

            def indicial(poly):
                return factor * poly + (2 * shift + 5) * sy.diff(poly, H) + sy.diff(poly, H, 2)

            poly = sy.S.Zero
            for j in range(int(sy.degree(source, H)) if source else 0, -1, -1):
                m = j if factor else j + 1
                rem = sy.expand(source - indicial(poly)).coeff(H, j)
                poly += rem * H**m / (factor if factor else m * (2 * shift + 5))
            if k == g and n == 0:
                poly += 1
            if k == g - 5:
                poly += amplitudes[n]
            assert sy.expand(source - indicial(poly)) == 0
            out[k] = sy.expand(poly)
        rows.append(out)
    assert rows[1][g] == 0 and rows[2][g] == 214 * H / 105
    return rows


def multiply(a, b, end=6):
    prod = {}
    for i, ai in a.items():
        for j, bj in b.items():
            if i + j <= end:
                prod[i + j] = sy.expand(prod.get(i + j, 0) + ai * bj)
    return prod


def add(a, b):
    return {k: sy.expand(a.get(k, 0) + b.get(k, 0)) for k in set(a) | set(b)}


def inverse(a, end=6):
    out = {0: 1 / a[0]}
    for i in range(1, end + 1):
        out[i] = sy.expand(-sum(a.get(j, 0) * out[i - j] for j in range(1, i + 1)) / a[0])
    return out


def scale(multiplier, a):
    return {k: multiplier * value for k, value in a.items()}


def select(a, j):
    return {k: value.coeff(H, j) for k, value in a.items()}


def point_moment_comparison(minus, plus):
    """Compare the radial normalization with the 2-point amplitude polynomial.

    The two first-order source-to-decay differences -5p/9 are evaluated
    from Cartesian metric perturbations in flat.py.
    """
    m, chi = sy.symbols("m chi", real=True)
    leading = minus[1][-5].coeff(H)
    assert leading == plus[1][-1].coeff(H)
    assert sy.expand(leading - 8 * p * (p**2 + a2 - 1) * (p**2 + 4 * a2 - 4) / 15) == 0
    betas = []
    for raw in (minus[2][-5], plus[2][-1]):
        val = raw.coeff(H) - 5 * p * leading / 9
        # Real frequency squared gives V^2=-omega^2. The potential response
        # is three times the mass quadrupole per unit incident Hessian.
        betas.append(sy.expand(-(val + val.subs(p, -p)) / 6).subs({p: sy.I * m * chi, a2: chi**2}))
    assert sy.expand(betas[0] - betas[1]) == 0
    # Saketh, Zhou and Ivanov (2024), Eqs. (2.13), (4.39), in their
    # normalization. Only the angular polynomials and relative factors are
    # compared here. No finite matching convention is identified.
    szi = (
        32 * (9 + 97 * chi**2 - 6 * chi**4) / 405
        - (4 - m**2) * 16 * (chi**2 + 23) * chi**2 / (6 * 27)
        + (m**2 - 4) * (m**2 - 1) * 64 * chi**4 / (6 * 27)
    )
    assert all(sy.expand((betas[0] - 2 * szi).subs(m, j)) == 0 for j in range(-2, 3))
    print(
        "Two-point angular polynomial, m=0,1,2", [sy.factor(betas[0].subs(m, k)) for k in range(3)]
    )


def check_static(plus, repo):
    """Recover the static Carter-frame modulus and the required decay."""
    z, u, rr = sy.symbols("z u r")
    f = 1 - 2 * z - u**2 * z**2
    f4 = sum(v.subs({p: 2 * u, a2: -(u**2)}) * z ** (4 - k) for k, v in plus[0].items())
    amp = sy.cancel((f + f4 / f) / 2)
    base = sy.cancel(amp * amp.subs(u, -u))
    raw = json.loads((repo / "matching" / "data" / "ring_fields.json").read_text())["static"]
    terms = [sy.sympify(raw[key], locals={"r": rr}).subs(rr, 1 / z) for key in ("base0", "base2")]
    assert sy.cancel(base.subs(u, 0) - terms[0]) == 0
    assert sy.cancel(-sy.diff(base, u, 2).subs(u, 0) / 2 - terms[1]) == 0
    # Inertial BL azimuth. The common phase is absent in the modulus.
    phase = (
        -z
        - z**2
        - (4 + u**2) * z**3 / 3
        - (8 + 4 * u**2) * z**4 / 4
        - (16 + 12 * u**2 + u**4) * z**5 / 5
    )
    # Multiply two truncated series to avoid series expansion of an exponential.
    a0 = sy.series(amp, z, 0, 6).removeO()
    b0 = sum((2 * u * phase) ** j / sy.factorial(j) for j in range(6))
    dec = sy.expand(a0 * b0).coeff(z, 5)
    assert sy.expand(dec - 4 * u * (-4 - 5 * u + 12 * u**2) / 15) == 0
    print("Static Kerr modulus and BL decay", sy.factor(dec))


def ring(minus, plus):
    """X from the two extreme Weyl projections in the equatorial Carter tetrad."""
    f = {0: sy.S.One, 1: sy.Integer(-2), 2: a2}
    finv = inverse(f, 7)
    field = []
    for n in range(3):
        mrow = {-k: value / 2 for k, value in minus[n].items()}
        prow = {4 - k: value / 2 for k, value in plus[n].items()}
        if n:
            # Arbitrary first-order changes in the two complex mode factors.
            # At second order they occur only on the single-log column.
            previous_m = {-k: value / 2 for k, value in minus[n - 1].items()}
            mrow = add(mrow, scale(hminus, previous_m))
            previous_p = {4 - k: value / 2 for k, value in plus[n - 1].items()}
            prow = add(prow, scale(hplus, previous_p))
        field.append(add(multiply(f, mrow), multiply(finv, prow)))
    inv = inverse(field[0])
    linear = multiply(inv, select(field[1], 1))
    ordinary = multiply(inv, select(field[1], 0), 5)
    quadratic = multiply(inv, select(field[2], 1), 5)
    mean = (hminus + hplus) / 2
    b1 = minus[1][-5].coeff(H)
    b2 = sy.expand((minus[2][-5].coeff(H) + minus[2][-5].coeff(H).subs(p, -p)) / 2)
    assert sy.expand(linear[6] - 5 * b1) == 0
    assert sy.expand(ordinary[0] - mean - sy.Rational(2, 3) + p) == 0
    assert sy.expand(quadratic[4] - b1) == 0
    assert sy.expand(quadratic[5] - b2 - b1 * (mean + sy.Rational(234, 35) - p)) == 0
    log = add(quadratic, scale(-1, multiply(linear, ordinary, 5)))
    assert sy.expand(log[5] - b2 - sy.Rational(107, 105) * b1) == 0
    assert log[0] == sy.Rational(214, 105) and all(log[k] == 0 for k in range(1, 5))
    assert all(log[5].coeff(var) == 0 for var in (A, B, C, D, hminus, hplus))
    weighted = multiply({0: 1, 1: -4, 2: 4}, log)[5]
    chi = sy.Symbol("chi", real=True)
    sub = {p: 2 * sy.I * chi, a2: chi**2}
    coeff1 = sy.expand((sy.I * linear[5]).subs(sub)).as_real_imag()[0]
    coeff2 = sy.expand((-weighted).subs(sub)).as_real_imag()[0]
    assert sy.expand(coeff1 + 64 * chi * (1 + 3 * chi**2) / 15) == 0
    assert sy.expand(coeff2 - 64 * (9 + 107 * chi**2 + 24 * chi**4) / 135) == 0
    print("Real ring pure quadrupole", sy.factor(coeff1), sy.factor(coeff2))


def main():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--repository", type=Path, default=Path(__file__).resolve().parents[1])
    minus, plus = radial(-2), radial(2)
    point_moment_comparison(minus, plus)
    check_static(plus, arg.parse_args().repository)
    ring(minus, plus)
    print("PASS both frequency recursions, static ring, angular response and dynamic ring")


if __name__ == "__main__":
    main()
