"""Positive point sources with a fixed equatorial quadrupole.

Use python -B real_sources.py for the checks. Pass --angle in radians to
print one eight-source arrangement. Source masses and radii are in m and D.
The directions are Cartesian and the spatial normal is +z. Requires mpmath.
"""

import argparse
from itertools import product
from mpmath import mp

mp.dps = 70
axes = range(3)
ex, ey, ez = [mp.eye(3)[:, i] for i in axes]


def direction(angle):
    return mp.cos(angle) * ex + mp.sin(angle) * ey


def pair(mass, radius, axis):
    return [(mass, radius, axis), (mass, radius, -axis)]


def four(angle):
    vectors = [direction(angle + side * mp.pi / 6) for side in (-1, 1)]
    return [(mp.mpf(1), 1, v) for v in vectors] + [(mp.mpf(4), 2, -v) for v in vectors]


def six(use_poles=True):
    if use_poles:
        return four(0) + pair(mp.mpf(3) / 8, 1, ez)
    return four(0) + pair(mp.mpf(3) / 2, 1, ex)


def scan(angle):
    d = 2 - mp.exp(-2j * angle)
    psi = -mp.arg(d) / 2
    radius = 1 / mp.sqrt(abs(d))
    return (
        four(angle)
        + pair(3 * radius / 4, radius, direction(psi))
        + pair(3 * radius / 8, radius, ez)
    )


def derivatives(rows):
    """Constant, gradient, Hessian and STF third derivative of positive U."""
    c = sum(m / d for m, d, n in rows)
    g = sum((m * n / d**2 for m, d, n in rows), mp.zeros(3, 1))
    e = sum((m * (3 * n * n.T - mp.eye(3)) / d**3 for m, d, n in rows), mp.zeros(3))
    third = {}
    for i, j, k in product(axes, repeat=3):
        third[i, j, k] = sum(
            3
            * m
            / d**4
            * (5 * n[i] * n[j] * n[k] - n[i] * (j == k) - n[j] * (k == i) - n[k] * (i == j))
            for m, d, n in rows
        )
    return c, g, e, third


def complex_gradient(rows, a):
    value = mp.matrix([0j, 0j, 0j])
    for mass, radius, unit in rows:
        pos = radius * unit - mp.j * a * ez
        # Analytic continuation uses the bilinear dot product, no conjugation.
        value += mass * pos / mp.fdot(pos, pos) ** mp.mpf("1.5")
    return value


def run():
    errors = []
    sets = [
        (six(False), 0, (mp.mpf(39) / 4, -mp.mpf(15) / 4, -6)),
        (six(), 0, (3, -mp.mpf(3) / 2, -mp.mpf(3) / 2)),
    ]
    for k in range(32):
        phi = k * mp.pi / 16
        sets.append((scan(phi), phi, (6, -3, -3)))
    for rows, angle, eigen in sets:
        if any(m <= 0 or d <= 0 for m, d, _ in rows):
            raise RuntimeError("A source is not positive.")
        c, g, e, o = derivatives(rows)
        if len(rows) == 8:
            errors.append(abs(c - mp.mpf(33) / 4))
        errors.extend([mp.norm(g), mp.norm(e - mp.diag(eigen))])
        # Test the complete cubic polynomial against the target at four
        # independent directions, and test the m=3 Fourier component directly.
        for point in ((1, 2, -3), (2, 1, 0), (0, 1, 2), (-1, -1, -1)):
            x = mp.matrix(point)
            measured = (
                sum(o[i, j, k] * x[i] * x[j] * x[k] for i, j, k in product(axes, repeat=3)) / 6
            )
            expected = (-45 * mp.sqrt(3) / 32) * mp.fdot(direction(angle), x)
            expected *= x[2] ** 2 - mp.fdot(x, x) / 5
            errors.append(abs(measured - expected))
        for degree in (3, 5, 7, 9, 11):
            weight = sum(m * (v[0] - mp.j * v[1]) ** 3 / d ** (degree + 1) for m, d, v in rows)
            errors.append(abs(weight))
        t = mp.mpf("0.08")
        acceleration = complex_gradient(rows, t).apply(mp.re)
        exact = mp.sqrt(3) * ((1 - t**2) ** (-mp.mpf("1.5")) - (1 - t**2 / 4) ** (-mp.mpf("1.5")))
        errors.append(mp.norm(acceleration - exact * direction(angle)))
    if max(errors) > mp.mpf("1e-60"):
        raise RuntimeError("Source verification failed.")
    print(
        "PASS",
        len(sets),
        "arrangements,",
        len(errors),
        "checks, max error",
        mp.nstr(max(errors), 5),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--angle", help="scan angle in radians")
    args = parser.parse_args()
    if args.angle is None:
        run()
    else:
        print("mass/m, radius/D, n_x, n_y, n_z")
        for m, d, n in scan(mp.mpf(args.angle)):
            print(", ".join(mp.nstr(x, 16) for x in (m, d, *n)))
