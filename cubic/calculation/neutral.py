"""Neutral input fields and two m=6 master sources in the ingoing frame.
Both helicities are projected independently. N is the spin cutoff.
"""

import time, itertools
from functools import lru_cache
from fields import (
    Electrometric,
    Multi,
    Q,
    add,
    addmat,
    basekn,
    field,
    full_field,
    ii,
    mat,
    maxproj,
    maxsolve,
    perturb,
    proj,
    r,
    solve,
)
import curvature as q


def mapr(v, m, j):
    if not v:
        return q.Z
    assert not any(v.p.degrees()[2:]), v
    return q.F(q.C.from_dict({(j, i, z): a for (i, z, *_), a in v.p.terms()}), v.a, 2 * v.b + m)


def project(F, m, l, sign=1):
    # Spin-2 harmonic at l=m=6, with the monic convention.
    assert l == m == 6
    test = q.t**4 * (1 + sign * q.y) ** 2
    nr = q.integral(test * test)
    return (q.integral(F * test) / nr.p[0, 0, 0]).norm()


def expr(F):
    s = [{} for _ in range(q.N + 1)]
    assert not F or F.b == 0
    for (j, n, z), v in F.p.terms():
        assert not z
        s[int(j)][int(n + F.a)] = v
    return s


def series_product(R, q):
    out = [{} for _ in R]
    for j, a in enumerate(q):
        for i, F in enumerate(R[: len(R) - j]):
            for n, x in F.items():
                add(out[i + j], n, x * a)
    return out


def rawEM(j, m, sign=1):
    # Written with the density current J=−div(√g F^nl) and the positive electric harmonic.
    t, D, r, u, y = q.t, q.s, q.r, q.u, q.y
    v, rad, z, w = j
    a = (v + u * D * w) / (r + sign * u * y)
    b = z + sign * D * w
    return (
        (D * (a.dy() + sign * u * a.dr()) - sign * m * a - (r - sign * u * y) * b.dr() - 2 * b) / t
    ).norm()


def projectEM(F, m, sign=1):
    t = q.t
    # For unit seed Av ~ r^m D^(m/2) e^{my}, use the harmonic
    # (sign*m Y − D dY/dz)/sqrt(D), valid for l=m>0.
    H = t**m
    test = (sign * m * H - q.s * H.dy()) / t
    nr = q.integral(test * test)
    return (q.integral(F * test) / nr.p[0, 0, 0]).norm()


def allproj(s, k, check=True):
    m = s.m(k)
    assert m == 6
    RR = []
    JJ = []
    for a in range(q.N + 1):
        b = (a,) + k[1:]
        R, J = full_field(s, b, mat(), mat())
        RR.append([[mapr(v, m, a) for v in row] for row in R])
        JJ.append([mapr(-v, m, a) for v in J])
    R = q.compact(q.plus(*RR))
    J = [sum((row[i] for row in JJ), q.Z).norm() for i in ii]
    if check:
        q.checkdiv(R, m)
        assert not sum(q.deriv(v, i, m) for i, v in enumerate(J))
    sg = project(q.source(R, m, 1), m, 6)
    se = projectEM(rawEM(J, m, 1), m)
    assert not (sg - project(q.source(R, m, -1), m, 6, -1))
    # For the signed electric harmonic the azimuthal parity is included in the harmonics.
    assert not (se - projectEM(rawEM(J, m, -1), m, -1))
    return expr(sg), expr(se)


class Family(Electrometric):
    def __init__(self, amps):
        Multi.__init__(self, [(2, 2), (4, 2)])
        self.vol = {self.o: r * r}
        self.em = {}
        self.em1 = {}
        self.em2 = {}
        self.max = {}
        self.T0 = {}
        self.trace = {}
        self.stress = {}
        self.pot = {}
        self.amps = amps
        self.setem(self.o, mat())

    def lower(self, k, report=False):
        m = self.m(k)
        dim = self.n(k)
        j = k[0]
        linear = j == 0 and sum(k[1:]) == 1
        leading = (self.amps[:2] if k[1] else self.amps[2:]) if linear else (0, 0)
        R, J = full_field(self, k, mat(), mat())
        rhs = proj(R, m)
        je = maxproj(J, m)
        union = set(rhs) | set(je) | ({dim} if linear else set())
        h = mat()
        em = mat()
        gdata = self.modes[k] = {}
        edata = self.pot[k] = {}
        lo = -max(6, 3 * j + 2)
        hi = dim + j + 2
        for l in sorted(union):
            odd = (l + self.parity(k)) % 2
            data = []
            if l in rhs or leading[0] and l == dim:
                fixed = {(4 if odd else 0, l + odd, 0): -2 * leading[0] if l == dim else 0}
                out = solve(l, odd, rhs.get(l, {}), lo, hi, 0, fixed)
                assert out and not out[1], ("gravitational", k, l)
                c = gdata[l] = out[0]
                h = addmat(h, perturb(l, m, c))
                data.extend((i >= 4, x) for i, x in enumerate(c))
            if l in je or leading[1] and l == dim:
                c = maxsolve(l, odd, je.get(l, {}), lo, hi, 0, leading[1] if l == dim else 0)
                assert c is not None, ("electromagnetic", k, l)
                edata[l] = c
                em = addmat(em, field(l, m, c))
                data.extend((i >= 2, x) for i, x in enumerate(c))
            for ang, y in data:
                if y:
                    assert not any(y.p.degrees()[2:])
                    assert y.a + y.p.degrees()[0] + j <= dim + int(ang), (k, l, ang, y)
        checkR, checkJ = full_field(self, k, h, em)
        assert not any(any(row) for row in checkR), (k, "Einstein")
        assert not any(checkJ), (k, "Maxwell")
        for i, p, t in itertools.combinations(ii, 3):
            assert not (em[i][p].diff(t, m) + em[p][t].diff(i, m) + em[t][i].diff(p, m))

    def run(self, report=False):
        st = time.perf_counter()
        for j in range(q.N + 1):
            if j >= 3:
                assert not self.residual((j, 0, 0), basekn(j))
            if j:
                self.volume((j, 0, 0))
                self.setem((j, 0, 0), mat())
            for n in ((1, 0), (0, 1), (2, 0), (1, 1)):
                self.lower((j,) + n)
            if report:
                print("lower", self.amps, j, round(time.perf_counter() - st, 3), flush=True)
        return self


def solve_L(S, m, l, spin):
    """Resolve each source into the Laurent range and the monic applied branch."""
    d = spin
    top = l - d
    bot = -l - d - 1

    def act(row):
        out = [{} for _ in S]
        for j, pol in enumerate(row):
            for k, x in pol.items():
                add(out[j], k, (k - top) * (k - bot) * x)
                add(out[j], k - 1, -2 * k * (k + d) * x)
                if j + 1 < len(S):
                    add(out[j + 1], k - 1, 2 * m * k * x)
                if j + 2 < len(S):
                    add(out[j + 2], k - 2, -k * (k - 1) * x)
        return out

    a = [Q(0) for _ in S]
    W = [{} for _ in S]
    R = [{} for _ in S]
    for j, sector in itertools.product(range(len(S)), (0, 1)):
        v = R if sector else W
        rhs = S[j].copy() if sector else {}
        for n, c in act(v)[j].items():
            add(rhs, n, -c)
        if sector:
            for n, c in series_product(W, a)[j].items():
                add(rhs, n, -c)
        for n in range(max(top, max(rhs, default=0)), -1, -1):
            if n == top:
                if sector:
                    a[j] = rhs.get(n, 0)
                    for i, c in W[0].items():
                        add(rhs, i, -a[j] * c)
                    assert not rhs.get(n, 0)
                    continue
                assert not rhs.get(n, 0)
                c = int(j == 0)
            else:
                c = rhs.pop(n, 0) * Q(1, (n - top) * (n - bot))
            add(v[j], n, c)
            add(rhs, n - 1, 2 * n * (n + d) * c)
        for n in range(min(-d - 1, min(rhs, default=0) + 1), -d):
            c = rhs.pop(n - 1, 0) * Q(-1, 2 * n * (n + d))
            add(v[j], n, c)
            add(rhs, n, -(n - top) * (n - bot) * c)
        for n in range(-1, -d - 1, -1):
            c = rhs.pop(n, 0) * Q(1, (n - top) * (n - bot))
            add(v[j], n, c)
            add(rhs, n - 1, 2 * n * (n + d) * c)
        if rhs:
            raise RuntimeError("Laurent obstruction", l, spin, j, sector, rhs)
    assert not any(act(W))
    chk = act(R)
    for a1, b1 in zip(chk, series_product(W, a)):
        for n, c in b1.items():
            add(a1, n, c)
    assert chk == S
    return R, W, [x * Q(1, 2 * l + 1) for x in a]


def driver(v, report=False):
    t = Family(v).run(report)
    Sg, Se = allproj(t, (q.N, 2, 1))
    out = {"input": list(v)}
    for S, spin, key in ((Sg, 2, "G"), (Se, 1, "E")):
        assert all(k + n <= 8 - spin for n, row in enumerate(S) for k in row)
        R, U, A = solve_L(S, 6, 6, spin)
        assert not any(A[1:])
        out[key] = dict(source=S, laurent=R, regular=U, alpha=A)
    return out
