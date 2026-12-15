"""Independent arbitrary-precision checks of the near-extremal and extremal resonant field.
No endpoint is inferred from sampling. All logarithms use the principal germ on x>0.
"""

from mpmath import mp

mp.dps = 83
junit = mp.j
fac = mp.factorial


def gauss(nu, s, p, d, x):
    N = (
        (2 * d) ** (nu - s)
        * mp.gamma(nu + s + 1)
        * mp.gamma(nu + 1 + p / d)
        / (mp.gamma(2 * nu + 1) * mp.gamma(s + 1 + p / d))
    )
    return N * mp.hyp2f1(s - nu, nu + s + 1, s + 1 + p / d, (d - x) / (2 * d))


def outerjet(nu, s, p, d, k):
    b = mp.gamma(nu + s + 1 + k) / (mp.gamma(2 * nu + 1) * fac(k))
    q = mp.fprod(nu - s - v for v in range(k))
    if d == 0:
        return b * q * (2 * p) ** (nu - s - k)
    return b * q * (2 * d) ** (nu - s - k) * mp.gamma(nu + 1 + p / d) / mp.gamma(s + 1 + k + p / d)


def exacttail(l, s, p, d, k):
    n = l - s
    assert k > n
    return (
        (-1) ** (k - n - 1)
        * fac(n)
        * fac(k - n - 1)
        * fac(k + l + s)
        / (fac(k) * fac(2 * l) * 2 ** (k - n) * mp.fprod(p + h * d for h in range(l + 1, k + s + 1)))
    )


def finite(l, s, p, d):
    return (
        (-1) ** (l - s + 1)
        * (2 * d) ** (l - s)
        * fac(l - s)
        / fac(2 * l)
        * mp.gamma(l + 1 + p / d)
        * mp.gamma(s - p / d)
    )


def laplace(nu, s, p, x):
    return mp.quad(
        lambda t: mp.exp(-t) * t ** (nu + s) * (2 * p + x * t) ** (nu - s), [0, 1, mp.inf]
    ) / mp.gamma(2 * nu + 1)


def tricomi(nu, s, p, x):
    n = nu - s
    v = 2 * p / x
    return (
        (2 * p) ** n
        * mp.gamma(nu + s + 1)
        / mp.gamma(2 * nu + 1)
        * v ** (nu + s + 1)
        * mp.hyperu(nu + s + 1, 2 * nu + 2, v)
    )


def rel(a, b):
    return abs(a - b) / (1 + abs(a) + abs(b))


def main():
    checks = {key: [] for key in ("integer", "jets", "inner", "integral", "limit", "infinity")}
    for l, m, s in [(2, 2, 2), (3, -1, 1), (5, -5, 2), (6, 6, 1), (6, -6, 2)]:
        p = junit * m * mp.mpf("0.9")
        for d in (mp.mpf("0.73"), mp.mpf("0.44"), mp.mpf("0.03125"), mp.mpf("0")):
            for k in (l - s + 1, l - s + 2, 13, 37, 90):
                ref = mp.diff(lambda nu: outerjet(nu, s, p, d, k), l, method="step", addprec=45)
                checks["jets"].append(rel(exacttail(l, s, p, d, k), ref))
            for x in (mp.mpf("1.3"), mp.mpf("2.5")):
                pol = mp.fsum(outerjet(l, s, p, d, k) * (x - d) ** k for k in range(l - s + 1))
                direct = gauss(l, s, p, d, x) if d else tricomi(l, s, p, x)
                checks["integer"].append(rel(pol, direct))
            if d and d > mp.mpf("0.4"):
                # Approach the inner horizon from between the two horizons.
                # Form the order derivative in high precision, including its branch phase.
                with mp.workdps(144):
                    w = mp.mpf("1e-75")
                    amp = mp.diff(lambda nu: gauss(nu, s, p, d, 2 * d * w - d), l, addprec=150) * w ** (
                        s - p / d
                    )
                    checks["inner"].append(abs(amp / finite(l, s, p, d) - 1))
        nu = l + mp.mpf("0.172")
        for x in (mp.mpf("1.6"), mp.mpf("-0.71")):
            # For x<0 use the opposite imaginary sign of the Tricomi argument,
            # while the prefactor uses the fixed branch of 2p.
            checks["integral"].append(rel(laplace(nu, s, p, x), tricomi(nu, s, p, x)))
        x = mp.mpf("1.6")
        # The centered regular branch has an O(d^2) confluence at a fixed x>0.
        small = mp.mpf("1e-26")
        checks["limit"].append(rel(gauss(nu, s, p, small, x), tricomi(nu, s, p, x)))
        q = (
            (2 * p) ** (2 * nu + 1)
            * mp.gamma(-2 * nu - 1)
            * mp.gamma(nu + s + 1)
            / (mp.gamma(2 * nu + 1) * mp.gamma(s - nu))
        )
        # Exact exterior decomposition, evaluated at finite nonexceptional degree.
        a = x ** (nu - s) * mp.hyp1f1(s - nu, -2 * nu, 2 * p / x)
        b = x ** (-nu - s - 1) * mp.hyp1f1(nu + s + 1, 2 * nu + 2, 2 * p / x)
        checks["infinity"].append(rel(tricomi(nu, s, p, x), a + q * b))
    for tag, rr in checks.items():
        print(f"{tag:12s} {len(rr):4d}  max error {mp.nstr(max(rr), 6)}", flush=True)
    assert max(max(r) for r in checks.values()) < mp.mpf("1e-44")


if __name__ == "__main__":
    main()
