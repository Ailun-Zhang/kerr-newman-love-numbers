"""Three solid Maxwell 31 waves on neutral Kerr, solved in four dimensions.

The quadratic metric is sourced by the complete stress tensor. The Maxwell
density includes both inverse metrics and the volume element. A second
calculation measures the applied logarithm before retarded subtraction.
"""

from pathlib import Path
import os, sys, json, itertools

if not __debug__:
    raise SystemExit("Run without -O.")
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "cubic" / "calculation"))
os.environ["CUBIC_ORDER"] = "19"
import curvature as q
import maxwell_modes as mx
from fields import (
    Q,
    F,
    R,
    Z,
    U,
    H,
    DD,
    mat,
    ii,
    one,
    zero,
    nil,
    addmat,
    scaleg,
    proj,
    perturb,
    full_field,
    basekn,
    smodes,
)
from neutral import Family, expr, mapr, rawEM, solve_L
from charging import Physical, empty
from physical import solve_physical, logmat, coeff0, modes, flat

N = q.N
DIRECT = 13


def seed(l, m, odd=False):
    if odd:
        p = mx.electric(l, m, 1)
        n = mx.electric(l, m, -1)
        f = mx.compact(mx.mat(lambda i, j: p[i][j] - n[i][j]))
    else:
        f = mx.electric(l, m)
    mx.check_maxwell(f, m)
    return f


def flat_applied(f, L):
    return mx.F(
        mx.C.from_dict({(a, n, z): v for (a, n, z), v in f.p.terms() if a + n + f.a == L}), f.a, f.b
    ).norm()


def potentials(f, l, m):
    E = f[0][3] / m
    B = -mx.Sig * mx.mul(mx.mul(mx.gi, f), mx.gi)[1][2] / m
    e = flat_applied(E, l)
    b = flat_applied(B, l)
    return e, b


def combine(c=Q(-8, 15), e=Q(8, 25)):
    T = seed(3, 1)
    B = seed(2, 1, True)
    P = seed(1, 1)
    g = mx.compact(mx.mat(lambda i, j: T[i][j] + c * mx.u * B[i][j] + e * mx.u**2 * P[i][j]))
    mx.check_maxwell(g, 1)
    v, w = potentials(g, 3, 1)
    z, t, u, r = mx.y, mx.t, mx.u, mx.r
    X = (r + u) * t
    Zc = r * z
    if c == Q(-8, 15) and e == Q(8, 25):
        assert not (v - X * (Zc**2 - (r * r - u * u * mx.s) / 5))
        assert not w
    return g


def field_array(g, m, N, radial_weight=None, l=3):
    result = [mat() for _ in range(N + 1)]
    for i, j in itertools.product(ii, repeat=2):
        p = g[i][j]
        if not p:
            continue
        assert (p.b - m) % 2 == 0
        degree = l - 1 + (i >= 2) + (j >= 2)
        for (a, k, z), v in p.p.terms():
            n = int(k + p.a)
            d = degree - n
            assert d >= a, (i, j, a, k, z, p)
            b = d if radial_weight else int(a)
            if b <= N:
                result[b][i][j] += F(Z**z * v * (U**a if radial_weight else 1), n, (p.b - m) // 2)
    return result


def EMproject(J, l, m):
    def test(sig):
        h = mx.harmon(l, m)
        s = (sig * m * h - mx.s * h.dy()) / mx.t
        out = q.F(s.p, s.a, s.b)
        f = rawEM(J, m, sig)
        return (q.integral(f * out) / q.integral(out * out).p[0, 0, 0]).norm()

    plus = test(1)
    minus = test(-1)
    assert not (plus - (-1) ** (l + 9) * minus)
    # Flip back from A_v to V, including the sign of the specified incident F.
    return expr(-plus)


def clipped(S, lowest):
    return [{int(n): str(v) for n, v in row.items() if n >= lowest} for row in S]


def projected_source():
    """A whole-exterior Laurent representative of the quadratic Einstein field."""
    arr = field_array(combine(), 1, N)
    s = Family((0, 0, 0, 0))
    s.legs = [(3, 1), (0, 0)]
    RR = []
    JJ = []
    for a in range(N + 1):
        if a >= 3:
            assert not s.residual((a, 0, 0), basekn(a))
        if a:
            s.volume((a, 0, 0))
            s.setem((a, 0, 0), mat())
        R, J = full_field(s, (a, 1, 0), mat(), arr[a])
        assert empty(R) and not any(J)
        s.lower((a, 2, 0))
        R, J = full_field(s, (a, 3, 0), mat(), mat())
        assert empty(R)
        JJ.append([mapr(-v, 3, a) for v in J])
    for a in range(N + 1):
        R, J = full_field(s, (a, 2, 0), mat(), mat())
        assert not any(J)
        RR.append([[mapr(v, 2, a) for v in row] for row in R])
    rr = q.compact(q.plus(*RR))
    q.checkdiv(rr, 2)
    pair = {}
    for l in range(2, 13):

        def projection(sign):
            h = mx.harmon(l, 2)

            def eth(f0, j):
                return -mx.t * f0.dy() + (j * mx.y + sign * 2) * f0 / mx.t

            ang = eth(eth(h, 0), -1) / (l * (l - 1))
            p = q.F(ang.p, ang.a, ang.b)
            return (q.integral(q.source(rr, 2, sign) * p) / q.integral(p * p).p[0, 0, 0]).norm()

        p = projection(1)
        assert not (p - (-1) ** l * projection(-1))
        pair[l] = clipped(expr(p)[: l + 8], -l - 3)
    J = [sum((row[i] for row in JJ), q.Z).norm() for i in ii]
    assert not sum(q.deriv(v, i, 3) for i, v in enumerate(J))
    cubic = {}
    for l in range(3, 10):
        S = EMproject(J, l, 3)
        R, T, A = solve_L(S, 3, l, 1)
        cubic[l] = clipped(S[: l + 11], -l - 2)
        if l == 3:
            ordinary = {j: str(v[-5]) for j, v in enumerate(R) if -5 in v}
    return dict(quadratic=pair, cubic=cubic, ordinary=ordinary)


def coeff(a, m, l, k):
    return coeff0(smodes(a, m).get(l, nil), k)


def poly(a):
    d = {}
    for (r, z, w, u), v in a.terms():
        assert not (r or z or w)
        d[int(u)] = str(v)
    return d


def positive_wave(l, m, odd):
    # Normalize the odd wave to unit i Im Phi, so that axial and polar readings share one code.
    f = seed(l, m, odd)
    if odd:
        f = mx.compact(mx.neg(f))
    return f


def linear(l, m, odd):
    f = positive_wave(l, m, odd)
    arr = field_array(f, m, DIRECT, l=l, radial_weight=True)
    s = Physical(Q(1), Q(0), Q(1), [(l, m), (0, 0)], DIRECT)
    out = []
    for n, F0 in enumerate(arr):
        k = (n, 1, 0)
        R, J = full_field(s, k, mat(), F0)
        assert empty(R) and not any(J)
        out.append((F0, s.max[k]))
    A = (-out[0][1][1][2] if odd else out[0][0][0][3]) / m
    assert coeff(A, m, l, l) == one, (l, m, odd, coeff(A, m, l, l))
    return out


def solid(l, m):
    # Cartesian solid harmonic in X+ = (r+u)sqrt(D) e^y, Z=rz and R²=r²−u²D.
    # The common e^{my}D^{m/2} is removed.
    d = l - m
    return sum(
        (
            v * (R + U) ** m * (R * Z) ** k * (R**2 - U**2 * DD) ** ((d - k) // 2)
            for (_, k, *_), v in H(l, m).terms()
        ),
        zero,
    )


def flat_part(field, l, m):
    d = zero
    for n0 in range(l + 1):
        h = field[n0]
        if not h:
            continue
        for (r, z, w, u), v in h.expand(full=True).items():
            if u == n0 and r == l - n0:
                assert not w
                d += v * R**r * Z**z * U**u
    return d


def dictionary(l, m, mode):
    v = flat_part([X[0][0][3] / m for X in mode], l, m)
    w = flat_part([-X[1][1][2] / m for X in mode], l, m)
    vals = {}
    for j in range(l, m - 1, -1):
        pol = solid(j, m)
        cv = v[j, j - m, 0, l - j]
        cw = w[j, j - m, 0, l - j]
        v -= pol * U ** (l - j) * cv
        w -= pol * U ** (l - j) * cw
        vals[j] = (U ** (l - j) * cv, U ** (l - j) * cw)
    assert not v and not w, (l, m, v, w)
    return vals


def direct():
    x = field_array(combine(), 1, DIRECT, radial_weight=True)
    s = Physical(Q(1), Q(0), Q(1), [(3, 1), (0, 0)], DIRECT)
    logf = []
    logj = []
    for grade in range(DIRECT + 1):
        k = (grade, 1, 0)
        R1, J1 = full_field(s, k, mat(), x[grade])
        assert empty(R1) and not any(J1)
        k = (grade, 2, 0)
        solve_physical(s, k)
        assert empty(s.em[k])
        k = (grade, 3, 0)
        solve_physical(s, k)
        assert empty(s.g[k])
        logf.append(logmat(s.em[k]))
        logj.append(logmat(s.max[k]))
    m = 3
    alpha = {}
    mix = {}
    alpha_solid = {}
    for grade in range(DIRECT + 1):
        l = 9 - grade
        if l >= m:
            odd = (9 - l) % 2
            probe = (-logj[grade][1][2] if odd else logf[grade][0][3]) / m
            a = coeff(probe, m, l, l)
            if a:
                alpha[l] = poly(a)
                t = linear(l, m, odd)
                d = dictionary(l, m, t)
                mix[l] = {k: [poly(X), poly(Y)] for k, (X, Y) in d.items()}
                for k, (v, w) in d.items():
                    assert not (v and w)
                    alpha_solid[k] = alpha_solid.get(k, zero) + a * (v + w)
                for n in range(grade, DIRECT + 1):
                    logf[n] = addmat(logf[n], scaleg(t[n - grade][0], -a))
                    logj[n] = addmat(logj[n], scaleg(t[n - grade][1], -a))
        if grade < 13:
            assert empty(logf[grade]) and empty(logj[grade]), ("lower residue", grade)
    beta = coeff(logf[13][0][3] / 3, 3, 3, -4)
    out = dict(
        alpha=alpha,
        alpha_solid={j: poly(p) for j, p in alpha_solid.items()},
        mix=mix,
        beta=poly(beta),
    )
    return out


def incident_basis():
    # Odd is the unrescaled helicity difference F_plus - F_minus.
    result = {}
    for l, odd in ((3, False), (2, True), (1, False)):
        raw = seed(l, 1, odd)
        V, B = potentials(raw, l, 1)
        x = mx.t * (mx.r + mx.u)
        if l == 3:
            assert not (
                V - x * ((mx.r * mx.y) ** 2 - (mx.r**2 - mx.u**2 * mx.s) / 5 - Q(4, 75) * mx.u**2)
            )
            assert not (B + Q(8, 15) * mx.u * mx.r * mx.y * x)
        if l == 2:
            assert not (V - mx.u * x / 2) and not (B + x * mx.r * mx.y)
        if l == 1:
            assert not (V - x) and not B
    return {"E31": "1", "B21": "-8/15", "E11": "8/25"}


def hom(s, n, L, power):
    k = (n, 0, 1)
    deg = power - n
    g0 = mat()
    if n == 0:
        a = [nil] * 6
        a[4 if L % 2 else 0] = F(1, deg + (L % 2))
        g0 = perturb(L, 2, a)
    R, J = full_field(s, k, g0, mat())
    assert not any(J)
    g = g0
    for l, (row, vec) in modes(R, J, 2, deg).items():
        assert not vec
        c = flat(l, l % 2, row, deg)
        assert all(not v or v.p.degrees()[2] == 0 for v in c)
        g = addmat(g, perturb(l, 2, c))
    R, J = full_field(s, k, g, mat())
    assert empty(R) and not any(J)


def mo(v, m):
    if not v:
        return q.Z
    assert v.p.degrees()[2] == 0
    return q.F(q.C.from_dict({(u, k, z): a for (k, z, w, u), a in v.p.terms()}), v.a, m + 2 * v.b)


def insertions():
    """Free homogeneous metric modes at second order, with no horizon input."""
    x = field_array(combine(), 1, DIRECT, True)
    s = Physical(Q(1), Q(0), Q(1), [(3, 1), (6, 2)], DIRECT)
    for n in range(DIRECT + 1):
        R, J = full_field(s, (n, 1, 0), mat(), x[n])
        assert empty(R) and not any(J)
    result = []
    for side in ("grow", "decay"):
        for l in range(2, 7):
            power = l if side == "grow" else -l - 1
            L = power + 3
            rows = []
            for n in range(L + 5):
                hom(s, n, l, power)
                R, J = full_field(s, (n, 1, 1), mat(), mat())
                assert empty(R)
                rows.append([mo(-v, 3) for v in J])
            current = [sum((row[i] for row in rows), q.Z).norm() for i in ii]
            S = EMproject(current, 3, 3)
            result.append(dict(branch=side, degree=l, source=clipped(S[: L + 5], -5)))
    return result


if __name__ == "__main__":
    path = Path("electromagnetic.json")
    if path.exists():
        raise FileExistsError(path)
    incident = incident_basis()
    data = projected_source()
    data["input"] = incident
    data["metric"] = direct()
    data["additions"] = insertions()
    print(
        "Maxwell 33 measured growth and decay:",
        data["metric"]["alpha"][3],
        data["metric"]["beta"],
        flush=True,
    )
    serial = json.loads(json.dumps(data, default=str))
    path.write_text(
        json.dumps(serial, sort_keys=True, indent=1) + "\n", encoding="utf-8", newline="\n"
    )
