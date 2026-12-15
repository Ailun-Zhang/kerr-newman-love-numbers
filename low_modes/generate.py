"""Stationary Kerr vacuum modes with m=1. Build fields from the ingoing Hertz polynomial.
Combine both Hertz helicities before the nonlinear solves.
The code uses u=i a, unit mass, z=cos(theta), y=i phi_in, W=log r.
"""

from pathlib import Path
from functools import lru_cache
import sys, os, itertools, json

sys.dont_write_bytecode = True
if not __debug__:
    raise SystemExit("Run Python without -O.")
os.environ["CUBIC_ORDER"] = "15"
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "cubic" / "calculation"))
from fields import (
    Multi,
    Q,
    mat,
    addmat,
    perturb,
    ii,
    F,
    zero,
    U,
    H,
    Z,
    nil,
    W,
    D,
    Di,
    r,
    ri,
    lapse,
    smodes,
    vcoeff,
    lie,
    kerr1,
    base,
    scaleg,
    lift,
    gradient,
    R as Rvar,
)
from charging import I0, metric, empty
from physical import modes, flat, fix, logmat, coeff0
import curvature as q
from neutral import expr

N = q.N


def polynomial(l, m):
    """Monic ingoing Hertz mode, expanded in powers of r-1."""
    n = l + 2
    p = [q.Z] * (n + 2)
    p[n] = q.O
    for j in range(n - 1, -1, -1):
        p[j] = (
            (j + 2) * (j + 1) * (1 + q.u * q.u) * p[j + 2] - 2 * q.u * m * (j + 1) * p[j + 1]
        ) / ((j - n) * (j + n - 3))
    return sum((v * (q.r - 1) ** j for j, v in enumerate(p) if v), q.Z)


def ef_hertz(F0, m, sign):
    # Eq. (32) Keidl et al. (2010), with Psi=F0/Delta^2.
    k = q.K(sign, m)
    si, r, u, y = q.si, q.r, q.u, q.y
    db = k.db
    al, bb, pi, rho, rb = k.alpha, k.bb, k.pi, k.rho, k.rb
    n, b = k.n_down, k.b_down
    p1 = db(F0) + (-4 * al + pi) * F0
    p2 = -(F0.dr() + 3 * rho * F0) * si / 2
    hnn = db(p1) + (-3 * al - bb + 5 * pi) * p1
    hmm = (-p2.dr() + (2 * rho + rb) * p2) * si / 2
    hnm = db(p2) + (-3 * al + bb + 5 * pi + k.tb) * p2 + (-p1.dr() + 2 * (rho - rb) * p1) * si / 2
    return q.compact(
        q.mat(
            lambda i, j: (r - sign * u * y) ** 4
            / 2
            * (n[i] * n[j] * hnn + b[i] * b[j] * hmm - (n[i] * b[j] + n[j] * b[i]) * hnm / 2)
        )
    )


def angular_seed(l, m):
    p = H(l, abs(m))
    return sum((q.y**z * v for (_, z, *_), v in p.terms()), q.Z) * q.t ** abs(m)


@lru_cache(None)
def org_metric(l, m, odd=False):
    Y = angular_seed(l, m)
    T = polynomial(l, m)
    legs = []
    for sig in (1, -1):

        def op(x, s):
            return -q.t * x.dy() + (s * q.y - sig * m) * x / q.t

        legs.append(ef_hertz(T * op(op(Y, 0), -1), m, sig))
    h = q.compact(q.plus(*legs))
    v = h[0][0]
    assert v.b == abs(m), (v, l, m)
    norm = Q(2) / v.p[0, l - v.a, l - abs(m)]
    if odd:
        h = q.compact(q.plus(legs[0], q.mat(lambda i, j: -legs[1][i][j])))
    h = q.compact(q.mat(lambda i, j: h[i][j] * norm))
    assert not any(h[1])
    assert not sum(q.gi[i][j] * h[i][j] for i in ii for j in ii)
    # Plus signature g_vv perturbation = +2 delta log N times the leading growing mode.
    return h


@lru_cache(None)
def waves(l, m, graded=False, odd=False):
    h = org_metric(l, m, odd)
    H0 = [mat() for _ in range(N + 1)]
    for i, j in itertools.product(ii, repeat=2):
        y = h[i][j]
        if not y:
            continue
        assert (y.b - m) % 2 == 0
        degree = l + (i >= 2) + (j >= 2)
        # The field solver uses signature -+++, hence the overall minus sign.
        tables = [{} for _ in H0]
        for (a, b, c), v in y.p.terms():
            radial = int(b + y.a)
            j0 = degree - radial if graded else int(a)
            assert degree - radial >= a, (l, m, i, j, a, radial, degree)
            if j0 > N:
                continue
            tables[j0][radial, c, 0, int(a) if graded else 0] = -v
        for k, p in enumerate(tables):
            if not p:
                continue
            off = min(r for r, z, w, u in p)
            pol = sum((v * Rvar ** (r - off) * Z**z * U**u for (r, z, w, u), v in p.items()), zero)
            H0[k][i][j] = F(pol, off, (y.b - m) // 2).simple()
    if not odd:
        seen = smodes(H0[0][0][0], m)[l]
        assert seen.p[l - seen.a, 0, 0, 0] == -2
    return tuple(H0)


def sumsource(rr, signed):
    return [[feed(v, signed) for v in row] for row in rr]


def feed(y, m):
    if not y:
        return q.Z
    assert y.p.degrees()[2] == 0
    return q.F(q.C.from_dict({(u, k, z): v for (k, z, w, u), v in y.p.terms()}), y.a, m + 2 * y.b)


class Far(Multi):
    background_inverse = I0

    def __init__(self, legs):
        self.legs = legs
        self.o = (0,) * (len(legs) + 1)
        self.g, self.u, self.c1, self.c2, self.ct = {}, {}, {}, {}, {}

    def pair(self, k):
        m = self.m(k)
        deg = self.n(k) - k[0]
        g = mat()
        for l, (r0, j0) in sorted(modes(self.put(k, mat()), [nil] * 4, m, deg).items()):
            assert not j0
            a = flat(l, (l + self.n(k)) % 2, r0, deg)
            assert not any(v and v.p.degrees()[2] for v in a)
            g = addmat(g, perturb(l, m, a))
        assert not self.residual(k, g)


def angular(l, m, sign):
    t = angular_seed(l, m)

    def eth(f, s):
        return -q.t * f.dy() + (s * q.y + sign * m) * f / q.t

    return eth(eth(t, 0), -1) / (l * (l - 1))


def project(rows, degree, m, ell_values, bound=None):
    """Two helicities and a finite radial cut for each requested output."""
    r0 = q.compact(q.plus(*rows))
    z1, z2 = q.source(r0, m, 1), q.source(r0, m, -1)
    d = {}
    if bound is None:
        bound = degree
    for l in ell_values:
        a, b = angular(l, m, 1), angular(l, m, -1)
        p = (q.integral(a * z1) / q.integral(a * a).p[0, 0, 0]).norm()
        v = (q.integral(b * z2) / q.integral(b * b).p[0, 0, 0]).norm()
        assert not (p - (-1) ** (l + degree) * v)
        h = expr(p)
        assert bound + l + 1 <= N
        d[str(l)] = [
            {k: str(x) for k, x in row.items() if k >= -l - 3} for row in h[: max(0, bound + l + 2)]
        ]
        assert all(a + n <= bound - 2 for a, r1 in enumerate(d[str(l)]) for n in r1)
    return d


def flat_component(g, n):
    if not g:
        return nil
    return F(
        sum((v * Rvar**j * U**k * Z**z for (j, z, w, k), v in g.p.terms() if n == k), zero),
        g.a,
        g.b,
    ).simple()


def extract(l, m, odd=False):
    h = waves(l, m, graded=True, odd=odd)
    a, b, c = [
        sum((flat_component(h[n][0][j], n) for n in range(N + 1)), nil).simple() for j in (0, 2, 3)
    ]
    mass = -a / 2
    # Leading flat twist: i Im xi = Sigma (dk)^{rz}/(2m).
    f = (
        (F(Rvar**2 - U**2) * (-a.diff(2, m) + b.diff(1, m)) + F(U) * (m * b - c.diff(2, m)))
        * D
        / (2 * m)
    )
    f = (f * F(1, -2)).simple()
    tw = (
        f * sum((F(U ** (2 * i) * Z ** (2 * i), -2 * i) for i in range(N // 2 + 1)), nil)
    ).simple()

    def cut(g):
        return F(
            sum((v * Rvar**j * Z**z * U**n for (j, z, w, n), v in g.p.terms() if n <= l), zero),
            g.a,
            g.b,
        ).simple()

    mass, tw = cut(mass), cut(tw)
    if (l, m) == (2, 1):
        h0 = F(Rvar * (Rvar + U) * Z)
    if (l, m) == (2, 2):
        h0 = F((Rvar + U) ** 2)
    if (l, m) == (3, 1):
        h0 = F((Rvar + U) * (Rvar**2 * (Z**2 - Q(1, 5)) + U**2 * (1 - Z**2) * Q(1, 5)))
    return mass, tw, h0


def pure31(graded=True):
    H = waves(3, 1, graded=graded)
    B = waves(2, 1, graded=graded, odd=True)
    factor = Q(16, 15) * (U if graded else 1)
    return tuple(H[0] if n == 0 else addmat(H[n], scaleg(B[n - 1], factor)) for n in range(N + 1))


def external():
    P = F(Rvar + U)
    T = P * F(Rvar * Z)
    mass21, tw21, t0 = extract(2, 1)
    mass22, tw22, z0 = extract(2, 2)
    mass31, tw31, o0 = extract(3, 1)
    bm, bt, _ = extract(2, 1, True)
    assert not (mass21 - t0) and not (mass22 - z0)
    assert not (tw21 - P * U) and not tw22
    assert not (mass31 - o0 - P * (Q(4, 15) * U**2))
    assert not (tw31 - T * (Q(16, 15) * U))
    assert not (bm + P * U) and not (bt + T)
    assert not (mass31 + bm * (Q(16, 15) * U) - o0 + P * (Q(4, 5) * U**2))
    assert not (tw31 + bt * (Q(16, 15) * U))


def fix_sch(h, m):
    tr = D * h[2][2] - Di * h[3][3]
    zz = h[2][2] - Di * tr / 2
    zy = h[2][3]
    yy = h[3][3] + D * tr / 2
    dz = (D * zz).diff(2, m) - m * Di * zy - 2 * zz * Z
    dy = (D * zy).diff(2, m) - m * Di * yy
    b, c = [
        lift({l: v * ri * ri / (l * (l + 1) - 2) for l, v in u.items()}, m)
        for u in vcoeff(dz, dy, m)
    ]
    wz, wy = gradient(b, c, m)
    t = lift(vcoeff(h[0][2], h[0][3], m)[0], m)
    rr = lift(vcoeff(h[1][2], h[1][3], m)[0], m)
    Xv = (-rr - r * r * b.diff(1, m)).simple()
    Xr = (-t + lapse * Xv).simple()
    X = [Xv, Xr, (D * wz).simple(), (-Di * wy).simple()]
    g = addmat(h, lie(base, X, m))
    assert not g[2][3] and not (D * g[2][2] + Di * g[3][3])
    for i in (0, 1):
        assert not vcoeff(g[i][2], g[i][3], m)[0]
    return g, X


def gauge_check():
    """Retain the axial dipole. Removing it would introduce a log at second order."""
    h = waves(2, 1)
    _, g0 = fix_sch(h[0], 1)
    h1, _ = fix_sch(addmat(h[1], lie(kerr1(), g0, 1)), 1)
    a = vcoeff(h1[0][2], h1[0][3], 1)[1][1]
    b = vcoeff(h1[1][2], h1[1][3], 1)[1][1]
    assert not (a - r * r + 2 * r - ri * Q(4, 5))
    assert not (b + r * r / 5 - r * Q(2, 5) - Q(2, 5))
    lam = r / 5 - F(W) * Q(2, 5) + ri * Q(2, 5)
    assert not (lam.diff(1, 0) + b * ri * ri)
    # The dipole generator acting on a different m=1 field must differentiate
    # its Fourier phase and its implicit sqrt(1-z^2) factor.
    Xz = F(Q(-2, 5))
    Xy = Xz * F(Z) * Di
    for l in (2, 3):
        field, _ = fix_sch(waves(l, 1)[0], 1)
        term = field[0][0]
        A = smodes(Xz * term.diff(2, 1) + Xy * term.diff(3, 1), 2)
        assert set(A) == {l}
        expect = F(Q(4 * (l - 1), 5) * (Rvar - 2) ** 2 * (Rvar - 1) ** (l - 2))
        assert not (A[l] - expect)


def reference(l, m, need):
    h = waves(l, m, graded=True)
    acc = []
    vec = []
    for n in range(need + 1):
        k = h[n]
        for j, x in enumerate(vec):
            k = addmat(k, lie(metric(n - j, Q(1), Q(0), Q(1))[0], x, m))
        hr, x = fix(k, m)
        acc.append(hr)
        vec.append(x)
    return acc


def metric3(s, n):
    key = (n, 2, 1)
    m = s.m(key)
    d = 7 - n
    src = modes(s.put(key, mat()), [nil] * 4, m, d)
    g = mat()
    for l, (row, _) in sorted(src.items()):
        v = flat(l, (7 + l) % 2, row, d)
        assert all(not b or b.p.degrees()[2] <= 1 for b in v)
        g = addmat(g, perturb(l, m, v))
    err = s.residual(key, g)
    assert not err, (n, list(err))
    return logmat(g)


def poly(p):
    out = {}
    for (a, b, c, j), v in p.terms():
        assert not a and not b and not c
        out[int(j)] = str(v)
    return out


def metric_readout(s, mp):
    """Read the applied wave, subtract its complete retarded continuation, then read the decay."""
    m = 2 * mp + 1
    start = 7 - m
    decay = 8 + m
    reference_wave = reference(m, m, 13 - start)
    result = {}
    for n in range(14):
        log_tensor = metric3(s, n)
        if n < start:
            assert empty(log_tensor)
            continue
        if n == start:
            alpha = coeff0(smodes(-log_tensor[0][0] / 2, m)[m], m)
            result["growth"] = poly(alpha)
        diff = addmat(log_tensor, scaleg(reference_wave[n - start], -alpha))
        if n < decay:
            assert empty(diff)
        if n == decay:
            beta = coeff0(smodes(-diff[0][0] / 2, m)[m], -m - 1)
            result["decay"] = poly(beta)
        if n == 13 and m == 3:
            raw = coeff0(smodes(-diff[0][0] / 2, m)[5], -6)
            assert raw == 7 * U**2 * beta
            result["raw53"] = poly(raw)
            result["solid53"] = poly(raw + Q(7, 2) * U**2 * beta)
    return result


def experiment(mp, correct):
    """No gauge change is made on the incident waves. The pair fields use RW angular gauge."""
    m = 2 * mp + 1
    x = waves(2, mp, True)
    y = pure31() if correct else waves(3, 1, True)
    s = Far([(2, mp), (3, 1)])
    cubic = []
    for n in range(N + 1):
        assert not s.residual((n, 0, 0), metric(n, Q(1), Q(0), Q(1))[0])
        assert not s.residual((n, 1, 0), x[n])
        assert not s.residual((n, 0, 1), y[n])
        s.pair((n, 2, 0))
        s.pair((n, 1, 1))
        cubic.append(sumsource(s.put((n, 2, 1), mat()), m))
    out = {"mp": mp, "corrected": correct, "cubic": project(cubic, 7, m, range(m, 8))}
    if correct:
        out["metric"] = metric_readout(s, mp)
    # Reset each pair after the cubic tensors have been read. This constructs
    # its raw second-order source using only the incident waves.
    for (p0, p1), label, degree, az in [((1, 1), "cross", 5, mp + 1), ((2, 0), "same", 4, 2 * mp)]:
        if label == "same" and correct:
            continue
        pair = [sumsource(s.put((n, p0, p1), mat()), az) for n in range(N + 1)]
        out[label] = project(pair, degree, az, range(az, N - degree))
    return out


def homogeneous(s, n, m, power, L, parity):
    k = (n, 0, 1)
    deg = power - n
    g0 = mat()
    if n == 0:
        odd = (L + parity) % 2
        basis = [nil] * 6
        basis[4 if odd else 0] = F(1, deg + odd)
        g0 = perturb(L, m, basis)
    R = s.put(k, g0)
    g = g0
    for l, (src, _) in sorted(modes(R, [nil] * 4, m, deg).items()):
        c = flat(l, (l + parity) % 2, src, deg)
        assert all(not x or x.p.degrees()[2] == 0 for x in c)
        g = addmat(g, perturb(l, m, c))
    assert not s.residual(k, g), (k, m, power, L)


def additions(t, m, M, correct):
    """Independent homogeneous insertions at the intermediate azimuth M."""
    partner = pure31() if t == 3 and correct else waves(t, m, True)
    s = Far([(t, m), (7 - t, M)])
    for n in range(14):
        assert not s.residual((n, 0, 0), metric(n, Q(1), Q(0), Q(1))[0])
        assert not s.residual((n, 1, 0), partner[n])
    out = []
    az = m + M
    for kind in ("decay", "grow"):
        for J in range(M, t + 6 if kind == "decay" else 8 - t):
            power = J if kind == "grow" else -J - 1
            bound = t + power
            rows = []
            for n in range(bound + 7):
                homogeneous(s, n, M, power, J, 7 - t)
                rows.append(sumsource(s.put((n, 1, 1), mat()), az))
            out.append(
                dict(
                    remaining=[t, m],
                    pair=[J, M],
                    branch=kind,
                    corrected=correct,
                    source=project(rows, 7, az, range(az, 6), bound),
                )
            )
    return out


def save(filename, data):
    path = Path(filename)
    if path.exists():
        raise FileExistsError(path)
    serial = json.loads(json.dumps(data))
    path.write_text(
        json.dumps(serial, sort_keys=True, indent=1) + "\n", encoding="utf-8", newline="\n"
    )


def main():
    external()
    gauge_check()
    print("Solid incident moments and angular dipole identities passed.", flush=True)
    cases = []
    for mp in (1, 2):
        for correct in (False, True):
            cases.append(experiment(mp, correct))
            print("Inputs", mp, "corrected", correct, "passed.", flush=True)
    save("modes.json", cases)
    rows = []
    for z in [
        (3, 1, 2, True),
        (2, 1, 2, False),
        (3, 1, 4, True),
        (2, 2, 3, False),
        (3, 1, 2, False),
        (3, 1, 4, False),
    ]:
        rows.extend(additions(*z))
    save("additions.json", rows)
    print("Lower homogeneous insertions finished.", flush=True)


if __name__ == "__main__":
    main()
