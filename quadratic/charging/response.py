"""Static branch amplitudes and the inertial logarithm of a paired Kerr–Newman mode.

The two potentials are U=(1+g_tt)/2 and V=-A_t in signature (-+++).
Input and output are ordered (gravity, Maxwell). Keep the complete linear basis
change if a specified physical tide includes lower multipoles.
"""
from math import factorial
import sympy as sp


def angular_velocity(mass, spin, charge, g0, e0, magnetic=0):
    """Angular drift of the stationary axes, with spin denoting a=J/M."""
    return 2 * spin * (g0 - charge * e0 / mass) - charge * magnetic / mass


def paired_response(ell, m, mass, spin, charge, g0=0, e0=0, magnetic=0):
    """Return (rotation, K_abs, K_log), using the same scalar harmonic on both branches.

    Requirements: integer ell >= 2, |m| <= ell, mass > 0, a real subextremal
    black hole, an infinitesimal anchor, and Fourier phase exp(i m phi-i omega t).
    Choose exact inputs, for instance sp.Rational(1, 3), to preserve exact output.
    Symbolic parameters remain subject to these restrictions.
    """
    if not isinstance(ell, int) or not isinstance(m, int) or ell < 2 or abs(m) > ell:
        raise ValueError("Use a paired mode with integer ell >= 2 and |m| <= ell.")
    mass, spin, charge = map(sp.sympify, (mass, spin, charge))
    b2 = mass**2 - charge**2
    d2 = b2 - spin**2
    if any(x.is_real is False for x in (mass, spin, charge)):
        raise ValueError("The physical black-hole parameters must be real.")
    if mass.is_positive is False or d2.is_positive is False:
        raise ValueError("The positive-mass subextremal branch is required.")
    p = sp.Rational(ell - 1, ell + 2)
    boost = sp.Matrix([[mass, charge], [charge, mass]]) / sp.sqrt(b2)
    h = boost * sp.diag(1, -p) * boost.inv()
    factor = sp.Rational(
        4**ell * factorial(ell + 2) * factorial(ell - 2) * factorial(ell)**2,
        factorial(2 * ell + 1) * factorial(2 * ell),
    )
    product = sp.prod(d2 + (spin * m / j)**2 for j in range(1, ell + 1))
    response = (-sp.I * spin * m * factor * product * h).applyfunc(sp.factor)
    omega = sp.factor(angular_velocity(mass, spin, charge, g0, e0, magnetic))
    return omega, response, (4 * sp.I * mass * m * omega * response).applyfunc(sp.factor)


def check_basis():
    """Radiative derivatives differ for the growing and decaying branches."""
    q, x = sp.symbols("q x", real=True)
    y = x + 3  # x=ell-1 and y=ell+2
    L = sp.sqrt(x * y)
    boost = sp.Matrix([[1, q], [q, 1]]) / sp.sqrt(1 - q*q)
    eta = sp.diag(1, -1)
    assert (boost.T * eta * boost - eta).applyfunc(sp.factor).is_zero_matrix
    seed = sp.diag(1, -x/y)
    h = boost * seed * boost.inv()
    assert (eta * h - h.T * eta).applyfunc(sp.factor).is_zero_matrix
    d_in = sp.Matrix([[L, 0], [x, 3/q]])
    d_out = sp.Matrix([[L, 0], [-y, 3/q]])
    target = seed + (2*x + 3)*q*q / (3*(1-q*q)) * sp.Matrix([[1, -L/y], [-L/y, x/y]])
    assert (d_out*h*d_in.inv() - target).applyfunc(sp.simplify).is_zero_matrix


def check_frame():
    """Derive rotation at a prescribed physical magnetic field by eliminating the seed field."""
    q, a, g0, e0, field = sp.symbols("q a g0 e0 B", real=True)
    c = 1 / sp.sqrt(1-q*q)
    s = q*c
    omega_seed = 2*a*(c*g0-s*e0)
    b_seed = (field+s*omega_seed)/c
    omega = c*omega_seed-s*b_seed
    assert sp.factor(omega-angular_velocity(1, a, q, g0, e0, field)) == 0
    assert sp.factor(-s*omega_seed+c*b_seed-field) == 0


def check_magnetic_clock():
    """Fix physical area, angular momentum and electric charge at first order in B."""
    mass, a, q, r = sp.symbols("M a Q r", real=True)
    horizon = r*r-2*mass*r+a*a+q*q
    area = r*r + a*a  # area divided by 4 pi
    dm, da, dq = -a*q, q*(a*a+q*q)/mass, -2*mass*a
    dr = -a*da/r
    kappa = (r-mass)/area
    omega = a/area
    domega = (da-2*q*r)/area
    dkappa = (dr-dm)/area
    residuals = [
        2*r*dr+2*a*da, a*dm+mass*da-q**3, dq+2*mass*a,
        (r-mass)*dr-r*dm+a*da+q*dq,
        domega+q*r**2/(mass*area), dkappa/kappa-a*q/mass,
        domega-omega*dkappa/kappa+q/mass,
    ]
    for residual in residuals:
        assert sp.rem(sp.cancel(residual).as_numer_denom()[0], horizon, r) == 0


def check():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    check_basis()
    check_frame()
    check_magnetic_clock()
    a, q = sp.Rational(1, 2), sp.Rational(1, 3)
    omega, static, log = paired_response(2, 2, 1, a, q, g0=1)
    expected = sp.Matrix([[8732, -3540], [3540, -3068]]) / 1215
    assert omega == 1 and log == expected
    assert paired_response(2, -2, 1, a, q, g0=1)[2] == log
    assert paired_response(2, 2, 1, a, q, magnetic=1)[2] == -q*log
    assert paired_response(2, 0, 1, a, q, g0=1)[2] == sp.zeros(2)
    for ell in (2, 3, 5):
        shifted = paired_response(ell, ell, 1, a, q, g0=q, e0=1)
        assert shifted[0] == 0 and shifted[2] == sp.zeros(2)
        neutral = paired_response(ell, ell, 1, a, 0, g0=1)
        assert neutral[1][0, 1] == neutral[1][1, 0] == 0
    print("Charge, frame and clock identities passed.")
    print("ell=m=2, M=1, a=1/2, Q=1/3, g0=1. K_log =", log)


if __name__ == "__main__":
    check()
    from ingoing import test_backgrounds
    test_backgrounds()
