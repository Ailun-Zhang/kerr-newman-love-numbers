"""Independent orbital tests via Cartesian Newtonian fields on Kepler conics.

Requires mpmath. Use python -B conics.py. The electric octupole is the
derivative at the responding body. B2 = R_v E2, with v from body to companion.
All quantities use G=c=1. The powers of M and spin multiplying the action
cancel in these comparisons.
"""

import mpmath as mp

mp.mp.dps = 70
R = range(3)
T = mp.mpf(7)
m = mp.mpf(3)
lam = T / m
p = mp.mpf(128)
eye = mp.eye(3)
zaxis = mp.matrix([0, 0, 1])
xaxis = mp.matrix([1, 0, 0])
yaxis = mp.matrix([0, 1, 0])
generic = mp.matrix([1, -4, 8]) / 9
nt = mp.matrix([-3 * lam / 2, 3 * lam / 2, -mp.mpf(14) / 3, 14, 2, 1])


def skew(vec):
    a, b, c = vec
    return mp.matrix([[0, -c, b], [c, 0, -a], [-b, a, 0]])


def rotate(vec, tensor):
    generator = skew(vec)
    return generator * tensor - tensor * generator


def tr(a):
    return sum(a[i, i] for i in R)


def scalar(u, tensor, v):
    return mp.fdot(u, tensor * v)


def fields(f, ecc, spin):
    c, s = mp.cos(f), mp.sin(f)
    n = mp.matrix([c, s, 0])
    r = p / (1 + ecc * c)
    v = mp.sqrt(T / p) * mp.matrix([-s, ecc + c, 0])
    acc = -T * n / r**2
    e = m / r**3
    dt = r**2 / mp.sqrt(T * p)
    E = e * (3 * n * n.T - eye)

    # Contract one index of the third spatial derivative of m/|x-rn|.
    def grad(w):
        return (3 * e / r) * (mp.fdot(n, w) * (5 * n * n.T - eye) - n * w.T - w * n.T)

    Edot = -grad(v)
    Bdot = rotate(acc, E) + rotate(v, Edot)
    sE3 = grad(spin)
    # Rotate all three indices and contract with the spin axis.
    sB3 = (mp.mpf(2) / 3) * (rotate(v, sE3) - grad(skew(v) * spin))
    tr3 = tr(E**3)
    com = scalar(spin, E, spin) * tr(E**2) / 2
    H0 = tr(Edot**2)
    Hs = scalar(spin, Edot**2, spin)
    HA = tr(rotate(spin, Edot) * sB3)
    HB = tr(rotate(spin, Bdot) * sE3)
    return mp.matrix([tr3 - com, tr3 + 3 * com, H0, Hs, HA, HB]) * dt


def integrate(ecc, spin, nodes):
    return sum((wt * fields(f, ecc, spin) for f, wt in nodes), mp.zeros(6, 1))


def bound_nodes():
    # Smooth finite Fourier polynomial with maximum order below 32.
    df = mp.pi / 16
    return [(df * i, df) for i in range(32)]


def open_nodes(ecc, rule):
    cutoff = mp.acos(-1 / ecc)
    nodes, weights = rule
    return [(cutoff * n, cutoff * w) for n, w in zip(nodes, weights)]


def checks():
    errs = []
    rule = mp.gauss_quadrature(80, "legendre")
    for ecc in map(mp.mpf, ("0", "0.41", "0.93", "1", "1.4", "3.5")):
        nodes = bound_nodes() if ecc < 1 else open_nodes(ecc, rule)
        z = integrate(ecc, zaxis, nodes)
        test = integrate(ecc, generic, nodes)
        aligned = mp.matrix([-2 * lam, 0, 1, -20, 0, 0])
        e1 = abs(mp.fdot(z, aligned)) / mp.norm(z)
        e2 = abs(mp.fdot(test, nt)) / mp.norm(test)
        errs.extend((e1, e2))
        print("ecc", mp.nstr(ecc, 3), "normalized residuals", mp.nstr(e1, 4), mp.nstr(e2, 4))
    avgs = []
    rs = []
    for ecc in map(mp.mpf, ("0", "0.37", "0.81")):
        nodes = bound_nodes()
        body = sum((integrate(ecc, s, nodes) for s in (xaxis, yaxis, zaxis)), mp.zeros(6, 1)) / 3
        z2 = ecc**2
        j = 1 + 21 * z2 / 2 + 105 * z2**2 / 8 + 35 * z2**3 / 16
        k = z2 / 2 + 15 * z2**2 / 8 + 15 * z2**3 / 16 + 5 * z2**4 / 128
        avgs.append(body / (2 * mp.pi * m**3 * j / (mp.sqrt(T) * p ** mp.mpf("7.5"))))
        rs.append(1 + 10 * k / j)
    for i, j in ((0, 1), (0, 2), (1, 2)):
        pred = (rs[j] * avgs[i] - rs[i] * avgs[j]) / (rs[j] - rs[i])
        residual = mp.norm(pred - mp.matrix([6, 6, 0, 0, 0, 0]))
        print("trace projection", i, j, "residual", mp.nstr(residual, 4))
        errs.append(residual)
    if max(errs) >= mp.mpf("1e-52"):
        raise RuntimeError(mp.nstr(max(errs), 6))
    print("PASS", len(errs), "tests at", mp.mp.dps, "digits")


if __name__ == "__main__":
    checks()
