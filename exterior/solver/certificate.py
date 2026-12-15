"""Short scalar proof and full residual certificate for the 02 logarithm.
All components in polynomial variables ia/M, Q/M; radius measured in M.
Independent source-channel test with no use of frame or frequency shifts.
The probe leg never has m=0. No assumption of a static real m,-m backreaction.
"""

from check import *


def maps(f):
    return [v for row in f[0] for v in row] + list(f[1])


def scalar_project(field):
    # y_22=1-c^2 ; ∫ y_22² dc=16/15.
    a = field.norm()
    assert a.b >= 0
    pol = a.p * S ** (a.b + 1)
    ret = zero
    for (n, j, v, h), coeff in pol.terms():
        assert n == 7
        if j % 2 == 0:
            ret += F(ctx.term(15 * coeff / (8 * (int(j) + 1)), (0, 0, int(v), int(h))))
    return ret


def lev(z0):
    value = z0.p * sp(z0.b + 4)
    return [[list(map(int, expo)), str(val)] for expo, val in value.terms()]


def serial(f):
    return [lev(j.norm()) for j in maps(f)]


def lintest(m, k):
    f1, rec, z = solve_fields(2, m, spec=k)
    assert not z
    return f1


def nonlin(a, b, di):
    f1, f2 = di[0, a], di[2, b]
    T = cross(f1, f2, 0, 2)
    rec = []
    non, history, lg = solve_fields(4, 2, T, trace_input=rec)
    raw_g = scalar_project(rec[0][0][0][0])
    raw_f = scalar_project(rec[0][1][0])
    beta = expected(a, b)
    assert not raw_g * 2 / 5 - beta["g"] and not raw_f / 5 + beta["A"]
    assert not compare(lg, beta)
    logpart = plus(*(scale(generator(k, 2, 2), coef * z**7) for k, coef in lg.items()))
    assert not any(maps(eq(logpart, 4, 2)))
    res = plus(T, eq(non, 4, 2))
    deriv = scale(plus(eq(logpart, 5, 2), scale(eq(logpart, 3, 2), -1)), f.fmpq(1, 2))
    assert not any(maps(plus(res, deriv)))
    print(a, b, "projected Ricci", raw_g, "current", raw_f, "OK", flush=True)
    return dict(
        metric=serial(non), log=serial(logpart), beta=form(beta), ricci=str(raw_g), maxwell=str(raw_f)
    )


if __name__ == "__main__":
    assert spin.p == U and charge.p == Q
    di = {(m, k): lintest(m, k) for m in (0, 2) for k in ("G", "E")}
    obj = {
        "linear": {str(m) + a: serial(val) for (m, a), val in di.items()},
        "quadratic": {a + b: nonlin(a, b, di) for a in ("G", "E") for b in ("G", "E")},
    }
    with open("bl_fields.json", "w") as stream:
        json.dump(obj, stream, separators=(",", ":"))
