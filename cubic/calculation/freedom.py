"""All admissible homogeneous pair fields and lower linear multipoles."""

from fields import (
    F,
    Q,
    addmat,
    basekn,
    col,
    f,
    field,
    full_field,
    mat,
    maxop,
    maxproj,
    nil,
    pairs,
    perturb,
    proj,
    scaleg,
)
from neutral import Family, allproj, q, solve_L
import itertools

RW = (2, 2, 2, 0, 1, 1, 1, 1)


def grade(k):
    return k[1] + RW[k[0]]


def far_mode(l, odd, rhs, lo, hi, amplitude, seedn=None):
    # Projected rows have equivalent metric exponent n + RW[row].
    z = (4, 5) if odd else (0, 1, 2, 3)
    cols = {(j, n + odd): col(l, j, n + odd, 0) for j in z for n in range(lo, hi + 1)}
    matcols = []
    for (j, n), v in cols.items():
        a = {k: b for k, b in v.items() if grade(k) >= lo}
        if j == z[0] and n in (l + odd, -l - 1 + odd):
            a["G" if n == l + odd else "D"] = 1
        matcols.append(a)
    target = {k: -b for k, b in rhs.items() if grade(k) >= lo}
    if amplitude:
        target["D" if seedn is None or seedn < 0 else "G"] = amplitude
    eq = {k: i for i, k in enumerate(set(target).union(*(set(a) for a in matcols)))}
    M = f.fmpq_mat(len(eq), len(cols) + 1)
    for j, column in enumerate(matcols + [target]):
        for k, v in column.items():
            M[eq[k], j] = v
    T, rank = M.rref()
    assert rank == len(cols), (l, odd, rank, len(cols), lo, hi, amplitude)
    c = [nil] * 6
    for i, (j, n) in enumerate(cols):
        assert T[i, i] == 1, (l, n, i, T[i, i])
        c[j] += F(T[i, len(cols)], n)
    return [w.simple() for w in c]


def residual_jet(ric, lo):
    for i, j in pairs:
        # Vacuum R_{ab}'s r exponent is n−2 per field with each angular index adding 1.
        cut = lo - 2 + (i >= 2) + (j >= 2)
        z = ric[i][j]
        if not z:
            continue
        assert z.a + z.p.degrees()[0] < cut, (i, j, z.a, z.p.degrees(), cut)


def decaying(s, a, J, lpartner, growing=False):
    lo = -lpartner - 7
    hi = (J if growing else -J - 1) - a
    key = (a, 0, 1)
    h = mat()
    if hi < lo:
        residual_jet(s.put(key, h), lo)
        return
    rhs = proj(s.put(key, h), 4)
    for l in sorted(set(rhs) | ({J} if a == 0 else set())):
        current = {k: v for k, v in rhs.get(l, {}).items() if grade(k) >= lo}
        if a > 0 and not current:
            continue
        assert all(grade(k) <= hi for k in current)
        odd = l % 2
        c = far_mode(l, odd, current, lo, hi, int(l == J and a == 0), hi)
        h = addmat(h, perturb(l, 4, c))
    residual_jet(s.put(key, h), lo)


def emjet(l, odd, rhs, lo, hi, drive, seed):
    weights = (0, 0, 1, 1)
    vars = (2,) if odd else (0, 1)
    cols = {}
    for j in vars:
        for a in range(lo, hi + 1):
            n = a + odd
            d = {
                (i, n + k, 0): v
                for i, k, A, B, C in maxop(l, j)
                if n + k + weights[i] >= lo and (v := A + B * n + C * n * n)
            }
            if j == vars[0] and a in (-l - 1, l):
                d["grow" if a == l else "decay"] = 1
            cols[j, n] = d
    target = {k: -v for k, v in rhs.items() if k[1] + weights[k[0]] >= lo}
    if drive:
        target["grow" if seed else "decay"] = 1
    rows = {k: j for j, k in enumerate(set(target).union(*(set(c) for c in cols.values())))}
    A = f.fmpq_mat(len(rows), len(cols) + 1)
    for j, c in enumerate([*cols.values(), target]):
        for k, v in c.items():
            A[rows[k], j] = v
    T, rank = A.rref()
    assert rank == len(cols), (l, lo, hi, rank, len(cols))
    c = [nil] * 3
    for i, (j, n) in enumerate(cols):
        assert T[i, i] == 1, (l, i, lo, hi)
        c[j] += F(T[i, len(cols)], n)
    return c


def verify_jet(J, lo):
    for j, v in enumerate(J):
        if not v:
            continue
        assert v.a + v.p.degrees()[0] + (j >= 2) < lo, (j, v.a, v.p.degrees(), lo)


def emmode(s, a, l, lp, growing):
    k = (a, 0, 1)
    lo = -lp - 7
    hi = (l if growing else -l - 1) - a
    assert not s.residual(k, mat())
    s.volume(k)
    src = s.setem(k, mat())
    if hi < lo:
        verify_jet(src, lo)
        return
    data = maxproj(src, 4)
    h = mat()
    for u in sorted(set(data) | ({l} if a == 0 else set())):
        cur = {j: v for j, v in data.get(u, {}).items() if j[1] + (j[0] >= 2) >= lo}
        if a and not cur:
            continue
        assert all(j[1] + (j[0] >= 2) <= hi for j in cur)
        coeff = emjet(u, u % 2, cur, lo, hi, int(a == 0 and l == u), growing)
        h = addmat(h, field(u, 4, coeff))
    verify_jet(s.setem(k, h), lo)


def probetemplate(lp, probe):
    s = Family((int(probe == "G"), int(probe == "E"), 0, 0))
    s.legs = [(lp, 2), (4, 4)]
    for a in range(q.N + 1):
        if a >= 3:
            assert not s.residual((a, 0, 0), basekn(a))
        if a:
            s.volume((a, 0, 0))
            s.setem((a, 0, 0), mat())
        s.lower((a, 1, 0))
    return s


def term(s, L, lp, insert, growing):
    s.legs[1] = (L, 4)
    for a in range(q.N + 1):
        if insert == "G":
            decaying(s, a, L, lp, growing)
            k = a, 0, 1
            s.volume(k)
            assert not any(s.setem(k, mat()))
        else:
            emmode(s, a, L, lp, growing)
    return allproj(s, (q.N, 1, 1), check=False)


def stairs(spin, S, m=6, l=6):
    F = [{} for _ in S]
    top = l - spin
    bot = -l - spin - 1
    ob = []
    for j, y in enumerate(S):
        for n in range(max(top, max(y, default=top)), bot - 1, -1):
            b = y.get(n, 0) + 2 * (n + 1) * (n + 1 + spin) * F[j].get(n + 1, 0)
            if j:
                b -= 2 * m * (n + 1) * F[j - 1].get(n + 1, 0)
            if j >= 2:
                b += (n + 1) * (n + 2) * F[j - 2].get(n + 2, 0)
            if n in (top, bot):
                assert not b, (n, j, b)
                ob.append(b)
            else:
                F[j][n] = b * Q(1, (n - top) * (n - bot))
    return ob


def sweep(growing=False):
    assert q.N == (15 if growing else 6)
    out = {}
    for lp, probe in itertools.product((2, 4), "GE"):
        s = probetemplate(lp, probe)
        pool = range(4, lp + 7) if not growing else range(4, 9 - lp)
        for l, kind in itertools.product(pool, "GE"):
            g, e = term(s, l, lp, kind, growing)
            X, Y, d = (g, e, 2) if probe == kind else (e, g, 1)
            assert not any(Y)
            H = (l if growing else -l - 1) + lp - d
            assert all(j + n <= H for j, r in enumerate(X) for n in r if n >= -6 - d - 1)
            obs = stairs(d, X)
            row = [{n: x for n, x in v.items() if n >= -6 - d - 1} for v in X]
            key = f"{probe}{lp}_{kind}{l}"
            out[key] = dict(source=row, spin=d, leading=H)
    return out


class Leakage(Family):
    def __init__(self, v, L):
        super().__init__(v)
        self.legs = [(2, 2), (L, 2)]
        self.L = L

    def parity(self, k):
        return 0

    def lower(self, k, report=False):
        # A copied wave is exactly identical when the two species ratios agree.
        if self.L == 2 and self.amps[:2] == self.amps[2:] and (k[1:] == (0, 1) or k[1:] == (1, 1)):
            old = (k[0], 1, 0) if k[1:] == (0, 1) else (k[0], 2, 0)
            mult = 1 if k[1:] == (0, 1) else 2
            R, J = full_field(self, k, scaleg(self.g[old], mult), scaleg(self.em[old], mult))
            assert not any(any(v) for v in R) and not any(J)
        else:
            super().lower(k, report)


def check(L, v):
    q0 = Leakage(v, L).run()
    Sg, Se = allproj(q0, (q.N, 2, 1))
    for pol, spin in ((Sg, 2), (Se, 1)):
        assert all(j + n <= 4 + L - spin for j, row in enumerate(pol) for n in row)
        R, W, a = solve_L(pol, 6, 6, spin)
        assert not any(a), (L, v, a)
    return {"degree": L, "amp": list(v), "G": Sg, "E": Se}
