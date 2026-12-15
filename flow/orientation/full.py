"""Full cubic coefficient at (3,3) for the real uniaxial experiment."""

from pathlib import Path
import sys
import argparse

from mpmath import mp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "octupole"))
import octupole
from orientation import response as mixed, num, blocks, seed_parameters, node


def response(q, chi, rho2=0, g=1, e=0, E=1):
    """M=1. Quadrupole E r^2 P2(n.X/r), n along x. Complex solid (3,1) amplitudes g,e.

    The three harmonic products are 22,22,3(-1), 20,22,31 and 31,31,31.
    The returned pairs refer to physical mass and electric moments.
    """
    q, chi, E = num(q), num(chi), num(E)
    g, e = mp.mpc(g), mp.mpc(e)
    mix = mixed(q, chi, rho2, g, e)
    pure = octupole.response(q, chi, g, e)
    return {
        k: tuple((3 * E / 8) ** 2 * a + b for a, b in zip(mix[k], pure[j]))
        for k, j in [("growth", "alpha"), ("beta", "beta"), ("k_res", "k_res")]
    }


def reduced(q, w, x, z):
    """Real map on the two complex seed inputs, overall nonzero scalar removed."""
    a, b = blocks(q, w, x)
    g, e = z
    f, h = octupole.forms(q, x, g, e)
    return [
        sum(r * v.real + 1j * j * v.imag for r, j, v in zip(ra, rb, z)) + p
        for ra, rb, p in zip(a, b, (g * f, 5 * h))
    ]


def pure_gravity(chi, z):
    """Reduced vacuum map with z=M*G31/E. Nonzero roots and winding sectors."""
    y = num(chi) ** 2
    if y >= 1:
        raise ValueError("Require |chi| < 1.")
    z = mp.mpc(z)
    p = 56 - 179 * y
    h = 28 + 707 * y
    k = mp.mpf(896) / 325 * (1 - 3 * y / 4) * (1 + 248 * y / 7)
    return p * z.real + 1j * h * z.imag + k * z**3, p, h, k


def radii(chi):
    """Return the two possible positive radii, None for an absent real pair."""
    _, p, h, k = pure_gravity(chi, 0)
    return (mp.sqrt(-p / k) if p < 0 else None, mp.sqrt(h / k))


def winding(chi, radius):
    """Orientation of the full output as arg(G31) goes round the unit circle."""
    r = num(radius)
    if r <= 0:
        raise ValueError("The input radius must be positive.")
    _, p, h, k = pure_gravity(chi, 0)
    z = k * r * r
    if mp.almosteq(z, -p) or mp.almosteq(z, h):
        return None
    return -1 if z < -p else (3 if z > h else 1)


def real_branch(q, rho2, chi):
    """Near the rank loss, return the positive mass seed branch in physical units.

    The expansion about the critical spin supplies the Newton initial value.
    Only the nearby branch, where this method converges, is intended.
    """
    q, b, am, w = seed_parameters(q, rho2)
    x = (num(chi) / b) ** 2
    crit = node(q, rho2)[0] ** 2
    delta = x - crit
    if not (0 < delta and x < 1):
        raise ValueError("Select a spin slightly above the critical spin.")
    R, _ = blocks(q, w, x)
    ((a, h), (c, d)) = R
    ratio = -c / d
    f, l = octupole.forms(q, x, 1, ratio)
    g0 = mp.sqrt(-(a + h * ratio) / (f - 5 * l * h / d))
    g, e = mp.findroot(
        lambda u, v: tuple(mp.re(r) for r in reduced(q, w, x, [u, v])), (g0, g0 * ratio)
    )
    if not mp.almosteq(mp.im(g), 0) or mp.re(g) <= g0 / 2:
        raise ArithmeticError("Left the small-branch regime, move closer to threshold.")
    fac = am * (mp.mpf(3) / 8) / (b**2 * mp.sqrt(mp.mpf(12) / 1625))
    return fac * (g + q * e), fac * (e + q * g)


def checks():
    mp.dps = 70
    tol = mp.mpf("1.e-48")
    for chi in (num("0"), num("1/3"), num("3/5"), num("9/10"), -num("7/10")):
        t = 3 * mp.pi * chi / mp.tanh(3 * mp.pi * chi / mp.sqrt(1 - chi**2)) if chi else 1
        t *= (1 + 8 * chi**2) * (1 + 5 * chi**2 / 4)
        re, im = radii(chi)
        zs = [mp.mpc("0.22", "-0.61"), 1j * im, -1j * im]
        if re is not None:
            zs.extend([re, -re])
        for i, z in enumerate(zs):
            E = num("3/4")
            ans = response(0, chi, 0, E * z, 0, E)
            value = pure_gravity(chi, z)[0]
            assert abs(ans["growth"][0] - 2 * E**3 * value / 495) < tol
            assert abs(ans["k_res"][0] - 16 * E**3 * t * value / 51975) < tol
            if i:
                assert max(abs(v) for row in ans.values() for v in row) < tol
        radii_test = [(im + (re or 0)) / 2, 2 * im] + ([re / 2] if re else [])
        for r in radii_test:

            def val(k):
                return pure_gravity(chi, r * mp.expj(2 * mp.pi * k / 128))[0]

            phase = sum(mp.arg(val(i + 1) / val(i)) for i in range(128))
            assert abs(phase / (2 * mp.pi) - winding(chi, r)) < tol
    for charge, ratio in [("0", "0"), ("1/3", "5/7"), ("9/10", "-1"), ("-4/5", "-1/2")]:
        q, b, am, w = seed_parameters(charge, ratio)
        s, chi, G, V = node(q, ratio)
        y = chi + b * mp.mpf("1.e-4")
        g, e = real_branch(q, ratio, y)
        ans = response(q, y, ratio, g, e)
        assert max(abs(v) for row in ans.values() for v in row) < tol
        assert abs(g) + abs(e) > mp.mpf("1.e-5")
        g, e = mp.mpc(1, 2), mp.mpc(-2, 1)
        E = num("1/2")
        G22 = 3 * E / 8
        lam = mp.sqrt(num("12/1625")) * b / (am * G22)
        d = lam / b
        z = d * (g - q * e), d * (e - q * g)
        p, h = reduced(q, w, s * s, z)
        n = 8 * b**4 * (am * G22) ** 2 / (31185 * lam * b)
        raw = response(q, chi, ratio, g, e, E)["growth"]
        assert max(abs(raw[0] - n * (p + q * h)), abs(raw[1] - n * (h + q * p))) < tol
    print("PASS full cubic map, mixed and pure limits, winding, and four small real branches")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--spin", default="3/5")
    parser.add_argument("--radius", default="1/4")
    parser.add_argument("--charge", default="0")
    parser.add_argument("--ratio2", default="0")
    args = parser.parse_args()
    if args.check:
        checks()
    else:
        mp.dps = 60
        chi = num(args.spin)
        q = num(args.charge)
        if not q and not num(args.ratio2):
            print("Pure Kerr. Real and imaginary cancellation radii:", mp.nstr(radii(chi), 16))
            print("Winding at radius", args.radius, ":", winding(chi, args.radius))
        s, critical, _, _ = node(q, args.ratio2)
        test = critical + (mp.sqrt(1 - q * q) - critical) / 1000
        g, e = real_branch(q, args.ratio2, test)
        print("Kerr-Newman threshold chi:", mp.nstr(critical, 16))
        print(
            "One nonzero cancellation above it (chi, mass, electric) for E=1:",
            mp.nstr((test, g, e), 16),
        )
        print("Independent decay logs:", mp.nstr(response(q, test, args.ratio2, g, e)["beta"], 5))
