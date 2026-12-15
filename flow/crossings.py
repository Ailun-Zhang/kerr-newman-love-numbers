"""Independent cyclic polarizations with *physical* incoming columns.
b=1. Q and M are dimensional, M²−Q²=1. Compare both output species when Q!=0.
"""

import sys
import os
from pathlib import Path

sys.dont_write_bytecode = True
os.environ["DEPTH"] = "12"
sys.path.insert(0, str(Path(__file__).resolve().parent / "series"))
from solids import *
from coupled_verify import predict


def incidence(mass, charge):
    @lru_cache(None)
    def driver(l, m, b):
        assert abs(m) >= 2
        g, e = (mass, -charge) if b == "E" else (-charge, mass)
        return pair_add(scale_all(solid(l, m, "E"), g), scale_all(solid(l, m, "V"), e))

    return driver


def project(field, d, ell, m):
    out = []
    for kind in ("E", "V"):
        a, b = [project_all(field, d, ell, m, kind, k) for k in (-1, 1)]
        for p in (a, b):
            test_ode(p, d, ell, m, kind)
        t, v = co(a, d, ell), co(b, d, ell)
        out.extend([(t + v) / 2, (t - v) / 2])
    return out


def paired(modes, driver):
    l, m, kind = modes[0]
    inp = driver(l, m, kind)
    h = solution(modes[1:], incoming=driver)
    field = logpart(h)
    value = zero
    for ell in range(abs(m), l + 1):
        t = project(inp, l, ell, m)
        A = project(field, h.powers[7], ell, -m)
        wt = 2 * ml(ell, m)
        for j, (i, k) in enumerate(zip(t, A)):
            sign = (1, -1, -1, 1)[j]
            value += sign * wt * K(ell, m, 2 if j < 2 else 1) * i * k
    return value


def run(mass, charge, kind, driver):
    triple = ((2, 2, "E"), (2, 2, "E"), (6, 2, "E"), (6, -6, kind))
    terms = {}
    for i in (3, 0, 2):
        case = (triple[i],) + triple[:i] + triple[i + 1 :]
        terms[i] = paired(case, driver)
        print("test", triple[i], "spin degree", terms[i].p.degrees()[2], flush=True)
    rem = terms[3] + 2 * terms[0] + terms[2]
    assert not rem, rem
    signed = 2 * ml(6, -6) * (1 if kind == "E" else -1)
    target = predict(mass, charge)[0 if kind == "E" else 1] * signed
    assert not (terms[3] - target), terms[3] - target
    print(
        "Ordered and crossed physical coefficients agree at Q/M",
        charge / mass,
        "target",
        kind,
        flush=True,
    )


if __name__ == "__main__":
    assert __debug__
    for mass, charge in [(Q(1), Q(0)), (Q(5, 4), Q(3, 4))]:
        driver = incidence(mass, charge)
        for field in ("E", "V") if charge else ("E",):
            run(mass, charge, field, driver)
