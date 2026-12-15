"""Cartesian checks of the two extreme curvature normalizations.

M=0 is used only to extract first powers of spin at a fixed asymptotic
grade. The fields here are harmonic-gauge vacuum perturbations off the
origin. V=i*omega and a is the real Kerr spin length. Only first order
in V, a, and the product a*V is retained. The calculation uses the
meridian and unit radius after all Cartesian derivatives.
"""

from functools import lru_cache
from itertools import product
import sympy as sy

a, V = sy.symbols("a V")
X, Y, Z = sy.symbols("X Y Z")
R2 = X**2 + Y**2 + Z**2
xyz = [X, Y, Z]
i = sy.I
x, z = sy.symbols("x z", real=True)


def metric(kind, m):
    h = sy.zeros(4)
    if kind == "B":
        # Static magnetic potential Phi=tau/2.
        phi = {
            2: (X + i * Y) ** 2 * Z,
            1: (X + i * Y) * (Z**2 - R2 / 5),
            0: Z * (Z**2 - 3 * R2 / 5),
        }[m]
        vec = sy.Matrix([sy.diff(phi, b) for b in xyz]).cross(sy.Matrix(xyz)) / 2
        for j in range(3):
            h[0, j + 1] = h[j + 1, 0] = vec[j]
    else:
        k = 2 if kind == "source" else -3
        u = (
            R2 ** sy.Rational(k - 2, 2)
            * {2: (X + i * Y) ** 2, 1: Z * (X + i * Y), 0: 3 * Z**2 - R2}[m]
        )
        h = sy.eye(4) * 2 * u
        for j in range(3):
            h[0, j + 1] = h[j + 1, 0] = (
                -sy.Rational(4 * (2 * k + 1), (k + 1) * (2 * k + 3))
                * V
                * (xyz[j] * u - R2 * sy.diff(u, xyz[j]) / (2 * k + 1))
            )
    return h


def curvature(kind, m):
    h = metric(kind, m)

    def derivative(field, j):
        return -V * field if j == 0 else sy.diff(field, xyz[j - 1])

    @lru_cache(None)
    def d(j, k, r, t):
        d2 = derivative(derivative(h[j, k], r), t)
        d2 = sy.expand(d2.subs(R2, 1).subs({Y: 0, X: x, Z: z}))
        return d2.coeff(V, 0) + (d2.coeff(V, 1) * V if kind != "B" else 0)

    @lru_cache(None)
    def cur(j, k, r, t):
        term = (d(j, t, r, k) + d(k, r, t, j) - d(j, r, t, k) - d(k, t, r, j)) / 2
        return sy.expand(term)

    for j, k in product(range(4), repeat=2):
        ric = sum(cur(r, j, r, k) for r in range(1, 4)) - cur(0, j, 0, k)
        assert sy.rem(ric, x**2 + z**2 - 1, x) == 0
    return cur


def projection(kind, m, s):
    # In flat space the two Kinnersley null pairs are the radially outgoing
    # and ingoing pair after a tangential boost. Absorb constant tetrad factors
    # in the angular normalization. The phases use the same EF-to-BL change
    # as the radial solver. The angular spin phase gives -2 i a z in both.
    sg = s // 2
    n = sy.Matrix([1, sg * x, a * x, sg * z])
    y = sy.Matrix([sg * i * a * x, z, sg * i, -x])
    phase = (1 + (V if kind != "B" else 0)) * (1 + i * a * (m - 2 * z))
    cur = curvature(kind, m)
    ids = [(j, k) for j in range(4) for k in range(j + 1, 4)]
    wedge = {(j, k): sy.expand(n[j] * y[k] - y[j] * n[k]) for j, k in ids}
    value = 0
    for (j, k), (r, t) in product(ids, ids):
        w = sy.expand(wedge[j, k] * wedge[r, t])
        value += (w.coeff(a, 0) + a * w.coeff(a, 1)) * cur(j, k, r, t)
    value = sy.Poly(sy.expand(value * phase), a, V)
    poly = [
        sy.factor(sy.rem(value.coeff_monomial(v), x**2 + z**2 - 1, x)) for v in (1, a, V, a * V)
    ]
    shape = {2: -4 * (z - sg) ** 2, 1: 4 * x * (z - sg), 0: 12 * (z - 1) * (z + 1)}[m]

    def inner(product):
        return sy.integrate(sy.rem(product * shape, x**2 + z**2 - 1, x), (z, -1, 1))

    den = inner(shape)
    return [sy.cancel(t / den) for t in map(inner, poly)], [sy.cancel(t / shape) for t in poly]


def main():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    for s in (-2, 2):
        for m in (2, 1, 0):
            inc, _ = projection("source", m, s)
            dec, _ = projection("decay", m, s)
            mag, raw = projection("B", m, s)
            assert inc[0] == dec[0] == 1 and mag[0] == 0
            assert inc[3] == i * m * (1 if s < 0 else 7) / 9
            assert dec[3] == i * m * (2 if s < 0 else 4) / 3
            assert inc[3] - dec[3] == -5 * i * m / 9
            # s dot grad(Phi) relative to the electric potential shape.
            conversion = {2: 1, 1: sy.Rational(8, 5), 0: sy.Rational(3, 5)}[m]
            assert mag[1] / conversion == sy.Rational(2, 3)
            if m == 2:
                assert raw[0].subs(z, 0) == i * s
                assert raw[1].subs(z, 0) == -2 - 2 * s
            print(
                "spin weight",
                s,
                "m",
                m,
                "a*V source/decay",
                inc[3],
                dec[3],
                "magnetic conversion",
                mag[1] / conversion,
                flush=True,
            )
    print("PASS Cartesian metric and angular normalizations")


if __name__ == "__main__":
    main()
