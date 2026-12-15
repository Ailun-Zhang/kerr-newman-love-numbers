"""Fully coupled charged Einstein-Maxwell solution by radial deficit.
The coefficient ring retains all powers of u=i a at each grade.
"""

from fields import (
    D,
    Di,
    F,
    U,
    W,
    Z,
    addmat,
    col,
    f,
    field,
    full_field,
    gradient,
    lie,
    lift,
    mat,
    maxop,
    nil,
    pairs,
    perturb,
    proj,
    r,
    ri,
    smodes,
    vcoeff,
    zero,
)
from charging import G0, key, lk


def strip(f):
    return f.simple().expand(full=True)


def modes(R, J, m, deg):
    out = {}
    for l, z in proj(R, m, full=True).items():
        a = out.setdefault(l, [{}, {}])[0]
        for (j, n, w, v), x in z.items():
            assert n == deg - (2, 2, 2, 0, 1, 1, 1, 1)[j], (l, j, n, deg)
            a[j, w, v] = x
    parts = [smodes(J[0], m), smodes(J[1], m), *vcoeff(Di * J[2], -D * J[3], m)]
    for j, P0 in enumerate(parts):
        for l, h in P0.items():
            a = out.setdefault(l, [{}, {}])[1]
            for (n, z, w, v), x in strip(h).items():
                assert z == 0
                assert n == deg - int(j >= 2)
                a[j, w, v] = x
    return out


def flat(l, odd, rhs, deg, em=False):
    """Solve the flat diagonal in the length grading, at every power of spin."""
    if not rhs:
        return [nil] * (3 if em else 6)
    vset = (2,) if em and odd else (0, 1) if em else (4, 5) if odd else (0, 1, 2, 3)
    roots = deg in (l, -l - 1)
    logmax = max(w for j, w, v in rhs) + int(roots)
    active = sorted(set(v for j, w, v in rhs))
    columns = {}
    for j in vset:
        n = deg + int(odd)
        for w in range(logmax + 1):
            if roots and w == 0 and j == vset[0]:
                continue
            if not em:
                values = {
                    (i, h): t
                    for (i, k, h), t in col(l, j, n, w).items()
                    if k == deg - (2, 2, 2, 0, 1, 1, 1, 1)[i]
                }
            else:
                values = {}
                for i, k, A, B, C in maxop(l, j):
                    if n + k != deg - int(i >= 2):
                        continue
                    for h, t in enumerate(
                        (A + B * n + C * n * n, (B + 2 * C * n) * w, C * w * (w - 1))
                    ):
                        if t:
                            values[i, w - h] = t
            columns[j, n, w] = values
    eq = {
        k: j
        for j, k in enumerate(
            set((i, w) for i, w, v in rhs).union(*(set(c) for c in columns.values()))
        )
    }
    M = f.fmpq_mat(len(eq), len(columns) + len(active))
    for j, c in enumerate(columns.values()):
        for k, x in c.items():
            M[eq[k], j] = x
    for (i, w, v), x in rhs.items():
        M[eq[i, w], len(columns) + active.index(v)] = -x
    T, rank = M.rref()
    assert rank == len(columns), (deg, l, odd, em, len(columns), rank)
    res = [nil] * (3 if em else 6)
    for i, (j, n, w) in enumerate(columns):
        assert T[i, i] == 1, (deg, l, i, j, n, w)
        val = sum((U**v * T[i, len(columns) + z] for z, v in enumerate(active)), zero)
        if val:
            res[j] += F(val * W**w, n)
    return [v.simple() for v in res]


def solve_physical(s, k):
    n = k[0]
    m = s.m(k)
    deg = s.n(k) - n
    R, J = full_field(s, k, mat(), mat())
    src = modes(R, J, m, deg)
    h = mat()
    A = mat()
    for l, (r0, j0) in sorted(src.items()):
        odd = (l + s.n(k)) % 2
        a = flat(l, odd, r0, deg)
        t = flat(l, odd, j0, deg, True)
        if sum(k[1:]) < 3:
            for v in a + t:
                assert not v or v.p.degrees()[2] == 0, ("lower log", k, l, v)
        else:
            for v in a + t:
                assert not v or v.p.degrees()[2] <= 1, ("double log", k, l, v)
        h = addmat(h, perturb(l, m, a))
        A = addmat(A, field(l, m, t))
    R, J = full_field(s, k, h, A)
    err = [(i, j, R[i][j]) for i, j in pairs if R[i][j]]
    assert not err and not any(J), (k, err[:1], J[0])


def fix(h, m):
    """Recover the same Regge-Wheeler gauge for the incident reference."""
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
    Xr = (-t + Xv).simple()
    X = [Xv, Xr, (D * wz).simple(), (-Di * wy).simple()]
    g = addmat(h, lie(G0, X, m))
    assert not g[2][3] and not (D * g[2][2] + Di * g[3][3])
    for i in (0, 1):
        assert not vcoeff(g[i][2], g[i][3], m)[0]
    return g, X


def restored(s):
    X = []
    m = s.m(lk(0))
    out = []
    for i in range(s.N + 1):
        h = s.g[lk(i)]
        em = s.em[lk(i)]
        for j in range(i):
            h = addmat(h, lie(s.g[key(i - j)], X[j], m))
            em = addmat(em, lie(s.em[key(i - j)], X[j], m))
        gh, f0 = fix(h, m)
        X.append(f0)
        out.append((gh, em))
    return out


def logmat(h):
    return [[F(t.p.derivative(2), t.a, t.b).simple() for t in row] for row in h]


def take(s, n):
    g, j = s.g[(n, 2, 1)], s.em[(n, 2, 1)]
    dg, de = logmat(g), logmat(j)
    return dg, de


def coeff0(y, n):
    p = y.simple()
    assert not p.b
    z = zero
    for (i, j, w, v), x in p.p.terms():
        assert i + p.a == n and not any([j, w]), (i, j, w, v, n, p)
        z += x * U**v
    return z


def observed(h, em, n):
    a = smodes(-h[0][0] / 2, 6).get(6, nil)
    b = smodes(-em[0][3] / 6, 6).get(6, nil)
    return coeff0(a, n), coeff0(b, n)
