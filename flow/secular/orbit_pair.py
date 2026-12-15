"""Local axisymmetric pair. No continuation after a torque obstruction."""

import argparse
import itertools
import os
import sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("enable assertions")


def initialize(path, depth):
    os.environ["DEPTH"] = str(depth)
    path = Path(path) if path else Path(__file__).resolve().parent.parent / "series"
    sys.path.insert(0, str(path))
    global q
    import solids as q

    assert q.D >= 5


def monopole_metric(required, k):
    """Axisymmetric indicial inverse in the orbit metric, areal monopole gauge."""
    assert k >= 4 - q.D
    S = q.s
    rr = q.decode(required[0][0], 0)
    divergence = q.decode((S * required[0][1]).dy(), 0)
    curl = q.decode(required[0][2].dy(), 0)
    trace = q.decode(S * required[1][1] - required[2][2] / S, 0)
    H = trace.get(0, q.zero) / (k + 2) if k != -2 else rr.get(0, q.zero) / k
    H -= H.dL() / (k + 2 if k != -2 else k)
    assert (
        not rr.get(0, q.zero) - k * H - H.dL() and not trace.get(0, q.zero) - (k + 2) * H - H.dL()
    ), ("monopole", k, rr, trace)
    K = P = q.zero
    for l in sorted((set(rr) | set(divergence) | set(curl) | set(trace)) - {0}):
        lam = l * (l + 1)
        V = -2 * divergence.get(l, q.zero) / lam
        if l == 1:
            assert (
                not V
                and not curl.get(1, q.zero)
                and not rr.get(1, q.zero)
                and not trace.get(1, q.zero)
            )
            continue
        P += q.H(l, 0) * (-2 * curl.get(l, q.zero) / (lam * (lam - 2)))
        h = 2 * (rr.get(l, q.zero) - (k + 1) * V - V.dL()) / (lam - 2)
        t = (h - V) / k if k else (trace.get(l, q.zero) - (lam + 4) * h / 2 - h.dL()) / (lam - 2)
        t -= t.dL() / k if k else -3 * t.dL() / (lam - 2)
        H += q.H(l, 0) * h
        K += q.H(l, 0) * t
    assert not (H.dL().dL() or K.dL().dL() or P.dL().dL())
    result = q.diag(H, K / S, -K * S)
    result[0][2] = result[2][0] = (S * P.dy()).norm()
    return result


def check_through(r, n):
    for h in [*itertools.chain.from_iterable(r[0]), *r[1:]]:
        assert not h.p % q.Z ** (n + 1), (n, h)


def prefix(source, d, m, through, free=None, rotation=None):
    """The field is correct only through n=through. Other terms are placeholders."""
    val = q.bare()
    residual = source
    for n in range(through + 1):
        k = d - n
        rhs = q.sym(lambda i, j, n=n, residual=residual: -residual[0][i][j].at(n))
        metric = monopole_metric(rhs, k) if not m else q.solve_metric(rhs, k, m)
        if k == 0 and rotation is not None:
            assert not m
            metric[0][2] = metric[2][0] = metric[0][2] - rotation * q.s
        data = (free or {}).get(k, ({}, {}, {}, {}))
        cols = tuple(q.solve_q(-v.at(n), k, m, col)[0] for v, col in zip(residual[1:], data))
        row = q.scale_all((metric,) + cols, q.z**n)
        val = q.pair_add(val, row)
        residual = q.pair_add(residual, q.field_eq(dict(q.ebg), 1, row, d, m))
        check_through(residual, n)
    return val, residual


def circular(first, free=None, rotation=None, circular_only=False):
    B = q.Orbit(((2, first, "E"), (2, -first, "E")))
    B.hist = dict(q.ebg)
    for mask, m in ((1, first), (2, -first)):
        q.verify(q.field_eq(B.hist, mask, q.solid(2, m, "E"), 2, m))
    source = q.field_eq(B.hist, 3, q.bare(), 4, 0)
    if circular_only:
        for i in range(2):
            source[0][i][2] = source[0][2][i] = q.zero
    val, _res = prefix(source, 4, 0, q.D, free, rotation)

    return val


def spinonly(pair, coefficient):
    C = coefficient
    h = q.sym(lambda i, j: pair[0][i][j].dL())
    a, b = (v.dL() for v in pair[1:3])
    assert not any(v.dL() for v in [*itertools.chain.from_iterable(h), a, b])
    z, y, u = q.z, q.y, q.u
    ar = -(a * (1 + z * u * y) ** 2).start(1)
    br = -(b * (1 - z * u * y) ** 2).start(1)
    X = (ar + br) / 2
    import balance

    Y = balance.divu((ar - br).start(1) / 2 - C * y * z**4)
    H = q.h0

    for i in range(3):
        for j in range(i, 3):
            p = q.w[i] + q.w[j]
            lie = X * H[i][j].dx(p) + Y * H[i][j].dy()
            for k, v in enumerate([X, Y]):
                lie += H[k][j] * q.der(v, 5 - q.w[k], i, 0) + H[i][k] * q.der(v, 5 - q.w[k], j, 0)
            spin = q.F(H[i][j].p.derivative(2), H[i][j].b) * C * z**4
            v = (h[i][j] - lie - spin).norm()
            assert not v.p % q.Z ** (q.D - 1), (i, j, v)

    return X, Y


def experiment(first, free=None, verbose=False, rotation=None, rank=3):
    assert rank in (2, 3)
    tri = ((2, first, "E"), (2, -first, "E"), (rank, rank, "E"))
    h = q.Orbit(tri)
    h.hist = dict(q.ebg)
    for i in sorted(range(1, 8), key=int.bit_count):
        d, m = h.powers[i], h.ms[i]
        if i.bit_count() == 1:
            val = q.solid(*tri[i.bit_length() - 1])
        else:
            source = q.field_eq(h.hist, i, q.bare(), d, m)
            if not m:
                assert not m and d == 4
                val, rs = prefix(source, d, m, 4, free, rotation)
                curl = q.decode(-rs[0][0][2].at(5).dy(), 0).get(1, q.zero)
                if verbose:
                    print("required mixed-Ricci curl, k=-1", curl)
            elif i == 7:
                val, _ = prefix(source, d, m, 4)
            else:
                val, _ = q.solve0(source, d, m)
        check_through(q.field_eq(h.hist, i, val, d, m), 4 if not m or i == 7 else q.D)
        h.fields[i] = val
        if i != 7:
            assert not any(a.dL() for a in [*itertools.chain.from_iterable(val[0]), *val[1:]])
    out = q.logpart(h)
    div = 2 if not first or rank == 2 else 1
    results = []
    for l in range(rank, rank + 5):
        A = []
        for sg, adv in itertools.product((-1, 1), repeat=2):
            w = q.project_all(out, rank + 4, l, rank, "E", sg, adv)
            assert not q.ode(w, rank + 4, l, rank, adv).p % q.Z**5
            A.append(q.co(w, rank + 4, l) / div)
        assert not A[0] - A[1] and not A[2] - A[3] and not A[0] - (-1) ** (l - rank) * A[2]
        if verbose:
            print("alpha", l, A[0], flush=True)
        results.append(A[0])
    return results, curl / (1 if first else 2)


def run_series(path, deep):
    initialize(path, 13 if deep else 7)
    u = q.u
    if deep:
        spin_rate = -q.Q(512, 45) * u * (1 - 3 * u * u)
        for first in (0, 2):
            pair = circular(first, circular_only=bool(first))
            value = 2 * spin_rate if first else q.zero
            assert not pair[1].dL().at(6) + value * q.y
            spinonly(pair, value)
        print("PASS circular sector through grade 13, metric displacement through grade 11")
        return
    for m in (0, 2):
        alpha, C = experiment(m)
        expected = (
            (896 + 155072 * u * u) / 1485 + q.Q(256, 105) * u**3
            if m
            else (1568 + 6032 * u * u) / 1485 - q.Q(128, 35) * u**3
        )
        assert not alpha[0] - expected
        assert not C - (q.Q(1024, 15) * u * (1 - 3 * u * u) if m else q.zero)
        vals, test = experiment(m, rotation=u)
        assert not test - C and not vals[0] - alpha[0] - 3 * u / (1 if m else 2)
        assert all(not x - y for x, y in zip(vals[1:], alpha[1:]))
        for ell in range(5):
            slot = ({ell: q.one}, {ell: (-1) ** ell * q.one}, {}, {})
            vals, test = experiment(m, {ell: slot})
            assert not test - C and all(not x - y for x, y in zip(vals, alpha))
    print("PASS paired growth, torque and six frame controls in the octupole")
    for m in (0, 2):
        alpha, C = experiment(m, rank=2)
        expected = (
            q.Q(512, 9) * u**2 + q.Q(512, 315) * u**3
            if m
            else q.Q(512, 81) * u**2 - q.Q(256, 105) * u**3
        )
        assert not alpha[0] - expected and not any(alpha[1:])
        assert not C - (q.Q(1024, 15) * u * (1 - 3 * u * u) if m else q.zero)
        vals, test = experiment(m, rotation=u, rank=2)
        assert not test - C and not vals[0] - alpha[0] - (2 if m else 1) * u
        assert not any(vals[1:])
    print("PASS both quadrupole probes and the angular shift")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--series", help="path to flow/series")
    parser.add_argument("--deep", action="store_true")
    args = parser.parse_args()
    run_series(args.series, args.deep)
