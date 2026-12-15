"""Independent all-spin check. Full stationary exterior Einstein-Maxwell equations.
Use BL coordinates, tensor harmonics of a round sphere only as a basis,
and Regge-Wheeler angular gauge, with an inertial polar axis.
At each level the algebraic map is the flat-space Frobenius indicial matrix.
No Hertz or curvature equations and no charging transformation are used."""

from blx import *
from fractions import Fraction
import time


@lru_cache(None)
def Ylm(l, m):
    assert m in (0, LL) and l >= m
    n = l - m
    a = [f.fmpq(0)] * (n + 3)
    a[n] = f.fmpq(1)
    for j in range(n - 2, -1, -2):
        a[j] = -a[j + 2] * (j + 1) * (j + 2) / ((n - j) * (n + j + 2 * m + 1))
    return sum((c**j * x for j, x in enumerate(a) if x), zero)


def shape(k, l, m):
    Y = Ylm(l, m)
    P = [m * Y / s, s * Y.dy() - m * c * Y]
    g, A = empty()
    if k in (0, 1, 2):
        i, j = ((0, 0), (0, 1), (1, 1))[k]
        g[i][j] = g[j][i] = Y
    elif k == 3:
        g[2][2] = Y / s
        g[3][3] = -Y * s
    elif k in (4, 5):
        for i in (0, 1):
            g[2 + i][k - 4] = g[k - 4][2 + i] = P[i]
    elif k in (6, 7):
        A[k - 6] = Y
    else:
        A[2:4] = P
    return g, A


def generator(kind, l, m):
    a = shape(0, l, m)
    if kind == "A":
        return shape(6, l, m)
    return plus(plus(a, shape(2, l, m)), shape(3, l, m))


def basis(m, ellmax):
    for l in range(m, ellmax + 1):
        if m == 0:
            js = [4, 8] if l % 2 else ([0, 2, 3, 6] if l else [0, 2, 6])
        else:
            js = [4, 5, 8] if (l - m) % 2 else [0, 1, 2, 3, 6, 7]
        for j in js:
            yield (l, j), shape(j, l, m)


def level(field, n, check=True):
    out = {}
    for slot, p0 in [(4 * i + j, field[0][i][j]) for i in I for j in range(i, 4)] + [
        (16 + i, field[1][i]) for i in I
    ]:
        if not p0:
            continue
        q = p0.norm()
        assert q.b >= -4, (q.b, slot)
        a = q.p * sp(q.b + 4)
        for (j, k, ns, nq), v in a.terms():
            if check and j < n:
                raise ArithmeticError(("residual", slot, j, k, ns, nq, v))
            if j == n:
                out[slot, int(k), int(ns), int(nq)] = v
    return out


@lru_cache(None)
def cols(k, m, ellmax, log):
    rec = []
    for (l, j), u0 in basis(m, ellmax):
        col = level(eq(u0, k, m), 0)
        rec.append(((l, j), u0, col))
    if log:
        for symbol in ("g", "A"):
            t = shape(4 if symbol == "g" else 8, 1, 0) if k == -2 else generator(symbol, LL, m)
            assert not level(eq(t, k, m), 0)
            # d/dk of the indicial map, an exact derivative of a quadratic.
            col = level(scale(plus(eq(t, k + 1, m), scale(eq(t, k - 1, m), -1)), f.fmpq(1, 2)), 0)
            rec.append((((1 if k == -2 else LL), symbol), t, col))
    return rec


def solve(src, k, m, ellmax, fixed=None, log=False):
    fixed = fixed or {}
    vv = cols(k, m, ellmax, log)
    nms = [w[0] for w in vv]
    powers = sorted(
        {(0, 0)} | set((a, b) for _, _, a, b in src) | {(a, b) for w in fixed.values() for a, b in w}
    )
    loc = {v: j for j, v in enumerate(powers)}
    rw = sorted({(i, j) for _, h0, col in vv for i, j, a, b in col} | {(i, j) for i, j, a, b in src})
    rd = {v: j for j, v in enumerate(rw)}
    n = len(vv)
    ss = f.fmpq_mat(len(rw) + len(fixed), n + len(powers))
    for t, (_, h0, col) in enumerate(vv):
        for (i, j, a, b), v in col.items():
            assert not (a or b)
            ss[rd[i, j], t] = v
    for (i, j, a, b), v in src.items():
        ss[rd[i, j], n + loc[a, b]] = -v
    for j, (key, op) in enumerate(fixed.items()):
        ss[len(rw) + j, nms.index(key)] = 1
        for p, val in op.items():
            ss[len(rw) + j, n + loc[p]] = val
    rr, rnk = ss.rref()
    sol = empty()
    pivs = []
    logterms = {}
    terms = {}
    for j in range(rnk):
        piv = next(i for i in range(n + len(powers)) if rr[j, i])
        if piv >= n:
            raise ValueError(("inconsistency", k, m, ellmax, powers[piv - n], log, len(src)))
        pivs.append(piv)
        name, u0, co = vv[piv]
        fac = F(
            ctx.from_dict(
                {(0, 0, a, b): rr[j, n + i] for i, (a, b) in enumerate(powers) if rr[j, n + i]}
            )
        )
        if not fac:
            continue
        if isinstance(name[1], str):
            logterms[name[1]] = fac
        else:
            terms[name] = fac
            sol = plus(sol, scale(u0, fac))
    return sol, [v for i, v in enumerate(nms) if i not in pivs], terms, logterms


def solve_fields(d, m, src=None, spec="G", rotation=None, verbose=0, add_free=None, trace_input=None):
    res = empty() if src is None else src
    out = empty()
    rec = {}
    log = None
    for n in range(D + 1):
        k = d - n
        fixed = {}
        if not n:
            L = 1 if m else 3
            fixed[(d, 0)] = {(0, 0): f.fmpq(-L if d < LL + 2 and spec == "G" else 0)}
            fixed[(d, 6)] = {(0, 0): f.fmpq(-L if d < LL + 2 and spec == "E" else 0, 2)}
        if d == 2 and m == 0 and k == 1:  # no rotating frame or uniform magnetic field
            fixed[1, 4] = rotation or {}
            fixed[1, 8] = {}
        if d == 2 and m == 0 and k == 0:  # no applied time scaling or field gauge
            fixed[0, 0] = {}
            fixed[0, 6] = {}
        # Highest angular degree allowed conservatively by spin count.
        # Include possible decaying homogeneous degrees at every order.
        lm = max(d + n, 4)
        if add_free and k in add_free:
            kk = add_free[k]
            fixed[kk] = {(0, 0): f.fmpq(1)}
        if trace_input is not None and n == D:
            trace_input.append(res)
        rhs = level(res, n)
        sol, free, terms, log = solve(rhs, k, m, lm, fixed, d == LL + 2 and k == -LL - 1)
        if verbose:
            print("order", k, "cols", len(terms), "free", free, "log", log, flush=True)
        if verbose > 1:
            print(terms, flush=True)
        add = scale(sol, z**n)
        out = plus(out, add)
        res = plus(res, eq(add, d, m))
        if not log:
            assert not level(res, n)
        rec[k] = (free, terms)
    if not log:
        rs = eq(out, d, m)
        if src:
            rs = plus(rs, src)
        assert not any([v for row in rs[0] for v in row] + rs[1])
    return out, rec, log


def xcross(f1, f2):
    dic = {0: bg}
    extend(dic, 1, *f1, 2, 0)
    extend(dic, 2, *f2, LL, LL)
    extend(dic, 3, *empty(), LL + 2, LL)
    return calc(dic, 3, LL + 2, LL)


def law(l):
    # Prediction for a monic grav. source U=(1/2)Z_l r^l sin(theta)^l
    import math

    cs = f.fmpq(
        4**l * math.factorial(l + 2) * math.factorial(l - 2),
        math.factorial(2 * l + 1) * math.factorial(2 * l),
    )
    mult = unit
    for j in range(1, l + 1):
        mult *= j**2 * (1 + u**2 - q**2) - u**2 * l**2
    mult = F(mult.p // (1 - Q**2))
    r0 = f.fmpq(l - 1, l + 2)
    z = 8 * l * l * u**2 * cs * mult
    return {"g": z * (1 + r0 * q * q), "A": z * (1 + r0) * q / 2}


if __name__ == "__main__":
    a, _, _ = solve_fields(2, 0, spec="G")
    b, _, _ = solve_fields(LL, LL, spec="G")
    S = xcross(a, b)
    z2, rec, lg = solve_fields(LL + 2, LL, S, verbose=1)
    tar = law(LL)
    for key, expr in tar.items():
        dif = (
            lg.get(key, zero)
            - F(expr.p.subs({"u": spin.p.coefficient(0), "q": charge.p.coefficient(0)}))
            if spin.p.is_constant() and charge.p.is_constant()
            else lg.get(key, zero) - expr
        )
        print(LL, key, "actual", lg.get(key, zero), "target", expr, "difference", dif, flush=True)
