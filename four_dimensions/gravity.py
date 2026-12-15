"""Pure gravitational solid 22,22,62 incidence in vacuum Kerr.

The sectoral response uses 17 radial deficits. The spin is an indeterminate.
The source projection and the direct metric readout use the same linear waves.
"""

from pathlib import Path
import importlib.util, os, sys, json
from functools import lru_cache

if not __debug__:
    raise SystemExit("Run without -O.")
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "cubic" / "calculation"))
os.environ["CUBIC_ORDER"] = "17"
# Initialize the curvature algebra at the required order before loading the Hertz routines.
import curvature as q
from fields import (
    F,
    Q,
    U,
    Z,
    H,
    R as Rvar,
    perturb,
    DD,
    D,
    nil,
    zero,
    one,
    mat,
    scaleg,
    addmat,
    vcoeff,
    smodes,
)
from physical import logmat, coeff0, modes, flat
from charging import metric, empty
from neutral import expr

spec = importlib.util.spec_from_file_location("kerr_hertz", ROOT / "low_modes" / "generate.py")
low = importlib.util.module_from_spec(spec)
spec.loader.exec_module(low)
N = q.N
assert low.N == 17
Far = low.Far
waves = low.waves


def solid(l, m):
    d = l - m
    return sum(
        (
            v * (Rvar + U) ** m * (Rvar * Z) ** k * (Rvar**2 - U**2 * DD) ** ((d - k) // 2)
            for (_, k, *_), v in H(l, m).terms()
        ),
        zero,
    )


def pmap(p):
    d = {}
    for (i, z, w, u), v in p.terms():
        assert not (i or z or w)
        d[int(u)] = str(v)
    return d


def flat_original(l, m, odd):
    h = waves(l, m, graded=True, odd=odd)
    a, b, c = [
        sum((low.flat_component(h[n][0][j], n) for n in range(N + 1)), nil).simple()
        for j in (0, 2, 3)
    ]
    mass = -a / 2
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
        return sum(
            (v * Rvar ** (j + g.a) * Z**z * U**u for (j, z, w, u), v in g.p.terms() if u <= l), zero
        )

    assert not mass.b and not tw.b
    return cut(mass), cut(tw)


@lru_cache(None)
def dictionary(l, m, odd=False):
    a, b = flat_original(l, m, odd)
    out = {}
    for j in range(l, m - 1, -1):
        ca = a[j, j - m, 0, l - j]
        cb = b[j, j - m, 0, l - j]
        assert not (ca and cb)
        p = solid(j, m) * U ** (l - j)
        a -= p * ca
        b -= p * cb
        if ca or cb:
            out[j] = ca + cb
    assert not a and not b, (l, m, a, b)
    return out


def orthogonal(l, m):
    corrections = {}
    residual = {l: Q(1)}
    for j in range(l, m - 1, -1):
        d = dictionary(j, m, (l - j) % 2 == 1)
        c = residual.get(j, 0) / d[j]
        for k, v in d.items():
            residual[k] = residual.get(k, 0) - c * v
        if c:
            corrections[j] = c
    assert not any(residual.values())
    return corrections


def incident(l, m, correction):
    c = orthogonal(l, m) if correction else {l: Q(1)}
    result = [mat() for _ in range(N + 1)]
    for j, v in c.items():
        current = waves(j, m, graded=True, odd=(l - j) % 2 == 1)
        for k in range(l - j, N + 1):
            result[k] = addmat(result[k], scaleg(current[k - l + j], U ** (l - j) * v))
    return result


def source(rows):
    """Only l=6 reaches the second radial exponent in the retained range.
    For higher harmonics we keep all grades up to the first indicial power.
    """
    S = q.compact(q.plus(*rows))
    pos, neg = q.source(S, 6, 1), q.source(S, 6, -1)

    def projection(raw, ell, sg):
        t = low.angular(ell, 6, sg)
        return (q.integral(raw * t) / q.integral(t * t).p[0, 0, 0]).norm()

    result = {}
    for l in range(6, 11):
        a = projection(pos, l, 1)
        assert not (a - (-1) ** l * projection(neg, l, -1))
        bottom = -9 if l == 6 else l - 2
        result[l] = [
            {int(k): str(v) for k, v in row.items() if k >= bottom} for row in expr(a)[: 9 - bottom]
        ]
        assert all(n + j <= 8 for j, row in enumerate(result[l]) for n in row)
    return result


def additions():
    """Vary every free gravitational pair wave capable of reaching the 66 decay."""
    entries = []
    for t in (2, 6):
        partner = incident(t, 2, True)
        s = Far([(t, 2), (10 - t, 4)])
        for n in range(N + 1):
            assert not s.residual((n, 0, 0), metric(n, Q(1), Q(0), Q(1))[0])
            assert not s.residual((n, 1, 0), partner[n])
        for kind in ("grow", "decay"):
            for L in range(4, 11 - t if kind == "grow" else t + 7):
                power = L if kind == "grow" else -L - 1
                bound = t + power
                rows = []
                for j in range(bound + 8):
                    low.homogeneous(s, j, 4, power, L, 10 - t)
                    rows.append(low.sumsource(s.put((j, 1, 1), mat()), 6))
                z = low.project(rows, 10, 6, [6], bound)["6"]
                entries.append(dict(probe=t, branch=kind, degree=L, source=z))
    assert len(entries) == 20
    return entries


def apply(s, a):
    k = (a, 2, 1)
    deg = 10 - a
    m = 6
    src = modes(s.put(k, mat()), [nil] * 4, m, deg)
    g = mat()
    for l, (row, _) in sorted(src.items()):
        c = flat(l, l % 2, row, deg)
        assert all(not v or v.p.degrees()[2] <= 1 for v in c)
        g = addmat(g, perturb(l, m, c))
    assert not s.residual(k, g)
    return logmat(g)


def observe(log, l, m, odd, order):
    angular = vcoeff(log[0][2], log[0][3], m)[1] if odd else smodes(-log[0][0] / 2, m)
    return coeff0(angular.get(l, nil), order + odd)


def measurement():
    """Compute the nonlinear Ricci source, then solve the cubic metric independently."""
    s = Far([(2, 2), (6, 2)])
    X = incident(2, 2, True)
    Y = incident(6, 2, True)
    rows = []
    for n in range(N + 1):
        assert not s.residual((n, 0, 0), metric(n, Q(1), Q(0), Q(1))[0])
        assert not s.residual((n, 1, 0), X[n]) and not s.residual((n, 0, 1), Y[n])
        s.pair((n, 2, 0))
        s.pair((n, 1, 1))
        rows.append(low.sumsource(s.put((n, 2, 1), mat()), 6))
    projected = source(rows)
    logs = [apply(s, n) for n in range(N + 1)]
    refs = {}
    applied = {}
    basis = {}
    for n in range(N + 1):
        l = 10 - n
        if l >= 6:
            odd = l % 2
            observed = observe(logs[n], l, 6, odd, l)
            if observed:
                ref = low.reference(l, 6, N - n) if not odd else odd_reference(l, N - n)
                ratio = observe(ref[0], l, 6, odd, l)
                assert ratio and ratio.is_constant()
                a = observed / ratio[0, 0, 0, 0]
                refs[l] = pmap(a)
                D0 = dictionary(l, 6, bool(odd))
                basis[l] = {j: str(x) for j, x in D0.items()}
                for h, c in D0.items():
                    applied[h] = applied.get(h, zero) + c * a * U ** (l - h)
                for b in range(n, N + 1):
                    logs[b] = addmat(logs[b], scaleg(ref[b - n], -a))
        if n < N:
            assert empty(logs[n]), ("reference mismatch", n)
    measured = observe(logs[N], 6, 6, 0, -7)
    return dict(
        source=projected,
        incident={j: str(v) for j, v in orthogonal(6, 2).items()},
        input_basis={
            l: {j: str(x) for j, x in dictionary(l, 2, bool(l % 2)).items()} for l in range(2, 7)
        },
        output_basis=basis,
        applied=refs,
        solid={k: pmap(v) for k, v in applied.items()},
        beta=pmap(measured),
    )


def odd_reference(l, need):
    m = 6
    h = waves(l, m, graded=True, odd=True)
    acc = []
    vec = []
    for n in range(need + 1):
        k = h[n]
        for j, x in enumerate(vec):
            k = addmat(k, low.lie(metric(n - j, Q(1), Q(0), Q(1))[0], x, m))
        hr, x = low.fix(k, m)
        acc.append(hr)
        vec.append(x)
    return acc


if __name__ == "__main__":
    data = measurement()
    print(
        "Gravitational 66 measured growth and decay:", data["applied"][6], data["beta"], flush=True
    )
    data["additions"] = additions()
    low.save("gravity.json", data)
