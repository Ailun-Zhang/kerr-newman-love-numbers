"""Independent decays on charged solutions. Set the mass normalization b=1."""

from pathlib import Path
import os, sys, time
from contextlib import redirect_stdout
import io

os.environ["DEPTH"] = "11"
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "series"))
import coupled_verify as c
import electro as el
from balance import constraints

Q = c.Q
u, z = c.u, c.z


def zero_low(M, Qc):
    def correction(res, n, d, m, k):
        # Polar dipole. Keep the extra physical electric support zero
        # by changing only the physical gravitational applied dipole.
        if k == 0 or k == -1:
            rhs = c.sym(lambda i, j: -res[0][i][j].at(n))
            p, r = constraints(rhs, k, m)
            assert not r and not p.dL()
            if k == -1:
                assert not p
                return c.bare()
            v = -p / (12 * M) * c.H(1, m) * z ** (d - 1)
            return c.bare()[0], v, v, c.zero, c.zero
        assert k == -2
        residual = [c.decode(v.at(n), m).get(1, c.zero) for v in res[1:]]
        p, r, e, t = residual
        assert not (p - r or t - e or p.dL() or e.dL())
        assert not e * M - p * Qc, ("charge center", n, residual)
        # A translation shifts both background monopoles at once.
        a = p / (3 * M)
        Y = c.H(1, m)
        s = c.s
        V = [a * Y * z ** (d + 1), a * s * Y.dy() * z ** (d + 1), -a * m * Y * z ** (d + 1) / s]
        W = [V[i] * c.h0[i][i] for i in range(3)]
        h = c.sym(lambda i, j: (W[j] if i == 0 else c.zero) + (W[i] if j == 0 else c.zero))
        return h, c.zero, c.zero, c.zero, c.zero

    return correction


def incident(l, m, M, Qc, rho):
    q = Qc / M
    a, b = M - Qc * rho, M * rho - Qc
    pair = c.pair_add(c.scale_all(c.solid(l, m, "E"), a), c.scale_all(c.solid(l, m, "V"), b))
    if (l, m) == (2, 0):
        extra = c.scale_all(c.solid(1, 0, "W"), Q(4, 3) * q * u * a * z)
        pair = c.pair_add(pair, extra)
    if l == 3:
        extra = c.scale_all(c.solid(1, m, "V"), Q(4, 5) * q * u**2 * a * z**2)
        pair = c.pair_add(pair, extra)
    v = c.boost(pair, M, Qc)
    if (l, m) == (2, 0):
        assert not c.decode((v[3] - v[4]).at(1) / 2, m).get(1, c.zero)
        assert not c.decode((v[1] - v[2]).at(1) / 2, m).get(1, c.zero) + Q(4, 3) * u * (1 - q * rho)
    if l == 3:
        assert not c.decode((v[3] + v[4]).at(2) / 2, m).get(1, c.zero) - Q(4, 25) * rho * u**2
        assert (
            not c.decode((v[1] + v[2]).at(2) / 2, m).get(1, c.zero)
            - Q(4, 25) * u**2
            + Q(4, 5) * u**2 * (1 - q * rho)
        )
    return v


def experiment(M, Qc, rho, axial):
    legs = (
        ((2, 0, "E"), (2, 2, "E"), (3, 1, "E"))
        if axial
        else ((2, 2, "E"), (2, 2, "E"), (3, -1, "E"))
    )
    use = {arg: incident(*arg[:2], M, Qc, rho) for arg in set(legs)}
    base = el.low_grade
    try:
        with c.charged(M, Qc):
            el.low_grade = zero_low(M, Qc)
            sol = c.solution(legs, incoming=lambda *k: use[k])
    finally:
        el.low_grade = base
    d = 7
    with redirect_stdout(io.StringIO()):
        inc, beta = c.matches(c.scale_all(c.logpart(sol), 1 if axial else Q(1, 2)), d, 3, M, Qc)
    assert beta
    return beta


def predicted(M, Qc, rho, which):
    q = Qc / M
    w = (rho - q) / (1 - rho * q)
    x = -(u**2)
    fac = (M - Qc * rho) ** 3 * Q(8, 31185)
    if which == "real":
        p = 8 * (1285 * w**2 * x + 272 * w**2 - 2506 * x + 784)
        h = -5 * (
            924 * q * w**2 * x
            - 2442 * q * x
            - 1691 * w**3 * x
            - 364 * w**3
            + 2219 * w * x
            - 1352 * w
        )
    else:
        p = -2 * (3960 * q * w * x - 91 * w**2 * x - 470 * w**2 + 24808 * x - 784)
        h = (
            -5940 * q * w**2 * x
            - 3960 * q * x
            + 2185 * w**3 * x
            + 752 * w**3
            - 46900 * w * x
            + 1888 * w
        )
    first = -2 * c.K(3, 3, 2) * p * fac
    second = -2 * c.K(3, 3, 1) * h * fac
    return [M * first + Qc * second, Qc * first + M * second]


def go(M, Qc, rho):
    assert M * M - Qc * Qc == 1
    start = time.monotonic()
    print("test", Qc / M, rho, flush=True)
    a = experiment(M, Qc, rho, False)
    assert not any(v - y for v, y in zip(a, predicted(M, Qc, rho, "one")))
    print("PASS A", round(time.monotonic() - start, 2), flush=True)
    b = experiment(M, Qc, rho, True)
    assert not any(v - 2 * w - y for v, w, y in zip(a, b, predicted(M, Qc, rho, "real")))
    print("PASS B", round(time.monotonic() - start, 2), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    for i, j, k, g, e in [
        (5, 3, 4, 4, -1),
        (17, -8, 15, 3, 1),
        (13, 5, 12, 1, 0),
        (1, 0, 1, 3, 2),
        (101, 20, 99, 5, 1),
    ]:
        go(Q(i, k), Q(j, k), Q(e, g))
