"""Centers, signed moments, and a deliberate logarithmic offset.

Run next to kerr_metric.py. The independent test solves all ten Ricci rows
for four powers r^lambda of a displacement generator. Differentiation at
lambda=0 tests the corresponding ln r translation.
"""

from functools import lru_cache

from geom import (
    A,
    D,
    F,
    I,
    W,
    bg,
    c,
    calc,
    ctx,
    der,
    empty,
    eq,
    extend,
    g,
    h,
    plus,
    s,
    scale,
    sig,
    sp,
    sym,
    unit,
    z,
    zero,
)
from indicial import Ylm
from kerr_metric import H, Qrat, incident, mode, u
from sources import no


def radial(U0, n, m, ell):
    """Coefficient of the monic scalar harmonic at radial grade n."""
    if n < 0:
        return zero
    assert n <= D, (n, D)
    r = U0.norm()
    base = abs(m)
    # Divide out the full regular angular factor using the signed convention.
    power = r.b + min(0, m)
    poly = ctx.from_dict(
        {(0, int(b), int(i), 0): val for (a, b, i, _), val in r.p.terms() if a == n}
    )
    if power >= 0:
        poly *= sp(power)
    else:
        poly, rem = divmod(poly, sp(-power))
        assert not rem
    for k in range(poly.degrees()[1], ell - base - 1, -1):
        co = ctx.from_dict({(0, 0, int(i), 0): val for (_, b, i, _), val in poly.terms() if b == k})
        if k == ell - base:
            return F(co)
        poly -= Ylm(k + base, base).p * co
    return zero


def Ufield(hh):
    # geom.py uses signature +---.
    return -hh[0][0][0] / 2


@lru_cache(None)
def translation(m):
    """Leading Cartesian e_x + i m e_y translation, with oblate corrections."""
    assert abs(m) == 1
    h1 = H(1, m)
    root, term = unit, unit
    for i in range(1, D // 2 + 1):
        term = term * (-u * u * z * z) * Qrat(3 - 2 * i, 2 * i)
        root += term
    assert not (root * root - h)
    return (zero, h1 * root / sig, -c * h1 * root / sig, -m * h1 / (root * s))


def lie(hh, d, weight, m, lam, tilt=False):
    """Lie derivative by r^lambda times a translation or transverse tilt."""
    v1 = H(1, m)
    V = (zero, zero, m * v1, -der(v1, 0, 2, m)) if tilt else translation(m)
    lam += int(tilt)
    b = hh[0]

    def comp(i, j):
        return sum(
            (
                V[k] * der(b[i][j], d + W[i] + W[j], k, weight)
                + b[i][k] * der(V[k], lam - W[k], j, m)
                + b[k][j] * der(V[k], lam - W[k], i, m)
                for k in I
            ),
            zero,
        )

    return sym(comp), [zero] * 4


def centered(hh, d, m):
    field = Ufield(hh)
    assert abs(m) == 1
    r1 = radial(field, d + 2, m, 1)
    r3 = radial(field, d + 4, m, 3)
    return r3 - 6 * u * u * r1


def check_readout():
    for m in (1, -1):
        t0 = lie((g, A), 0, 0, m, 0)
        assert not (radial(Ufield(t0), 1, m, 1) + 1)
        assert not (radial(Ufield(t0), 3, m, 3) + 6 * u * u)
        assert not centered(t0, -1, m)
        e3 = mode(3, m, False, True)
        b2 = mode(2, m, True, True)
        assert not (centered(e3, -4, m) - 1)
        assert not (centered(b2, -3, m) + 10 * u / 3)
        # One independently variable coefficient on each homogeneous field.
        sample = plus(plus(scale(e3, z**3), scale(b2, z**2 * u**2)), scale(t0, unit + u))
        assert not (centered(sample, -1, m) - (1 - 10 * u**3 / 3))
        print(
            "4D readout m",
            m,
            "centered e3,b2,shift",
            centered(e3, -4, m),
            centered(b2, -3, m),
            centered(t0, -1, m),
            flush=True,
        )


def translate_test(d, w1, m, ell):
    """The selected first-order leg remains after a pair is translated."""
    field = incident(d, w1)
    out = w1 + m
    assert abs(out) <= ell
    for lam in (-1, 0, 1, 2):
        h1 = lie((g, A), 0, 0, m, lam)
        h3 = lie(field, d, w1, m, lam)
        block = {0: bg}
        extend(block, 1, *h1, lam - 1, m)
        assert no(calc(block, 1, lam - 1, m))
        extend(block, 2, *field, d, w1)
        extend(block, 3, *h3, d + lam - 1, out)
        assert no(calc(block, 3, d + lam - 1, out)), (d, w1, m, lam)
        if not lam:
            # Omitting the transformation of the first-order field leaves a
            # nonzero coefficient of ln r in the cubic equation.
            extend(block, 3, *empty(), d - 1, out)
            residue = calc(block, 3, d - 1, out)
            assert not no(residue)
            added = Ufield(h3)
            growth = radial(added, d - 1 - ell, out, ell)
            bare = radial(added, d + ell, out, ell)
            if abs(out) == 1:
                bare = centered(h3, d - 1, out)
            print(
                "Pair m",
                m,
                "remaining",
                (d, w1),
                "raw offset of growth and decay",
                growth,
                bare,
                flush=True,
            )
            if d == 2:
                dec = mode(2, w1, False, True)
                mixed = lie(dec, -3, w1, m, 0)
                assert not growth
                assert not (radial(Ufield(mixed), 0, out, ell) + 5 * m)
            else:
                assert not (growth - (6 if w1 == -3 else Qrat(-2, 5)))


def spin_restored(hh, d, m):
    """Keep the direction of the spin fixed when measuring a 21 mass decay."""
    assert abs(m) == 1
    B = hh[0][0]
    # Curl of X_A is -2Y at l=1; h_tA has an extra r.
    curl = der(B[3], 0, 2, m) - m * B[2]
    spin_dip = -radial(curl, d + 2, m, 1) / 2
    quad = radial(Ufield(hh), d + 3, m, 2)
    return quad + u * spin_dip


def tilt_readout():
    for m in (1, -1):
        R = lie((g, A), 0, 0, m, 0, tilt=True)
        assert no(eq(R, 0, m))
        assert not (radial(Ufield(R), 3, m, 2) - 2 * m * u * u)
        assert not spin_restored(R, 0, m)
        e2 = mode(2, m, False, True)
        assert not (spin_restored(e2, -3, m) - 1)
        b2 = mode(2, 2 * m, True, True)
        assert not (radial(Ufield(b2), 1, 2 * m, 3) + 10 * u / 3)
    print("Kerr axis and m=2 octupole readouts passed")
