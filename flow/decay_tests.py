"""Full decay checks for transverse stationary outputs or intermediate pairs.

The selected ring has nonnegative powers of u=i*a/b. All modes use solid
amplitudes and the log-free lower frame of transverse/FRAME.md. Repeated
legs are labeled. The first negative power is read before testing the
predicted relation. This test solves only neutral-seed equations.
"""

from pathlib import Path
import os
import sys
import itertools

if not __debug__:
    raise SystemExit("Enable assertions.")
os.environ["DEPTH"] = "15"
sys.path.insert(0, str(Path(__file__).resolve().parent / "series"))
from solids import D, K, co, logpart, org, project_all, solid, solution, test_ode, one, z


def check(tup, ell):
    d = sum(x[0] for x in tup)
    m = sum(x[1] for x in tup)
    assert D >= d + ell + 1
    for a, b in itertools.combinations(tup, 2):
        assert a[1] + b[1]
        if abs(a[1] + b[1]) == 1:
            assert D >= a[0] + b[0] + 2
    spec = "V" if sum(leg[2] in "VW" for leg in tup) % 2 else "E"
    j = 1 if spec == "V" else 2
    assert max(abs(m), j) <= ell
    h = solution(tup, incoming=solid)
    b = logpart(h)
    for v in [*sum(b[0], []), *b[1:]]:
        assert not v.dL()
    for sg, adv in itertools.product((-1, 1), repeat=2):
        w = project_all(b, d, ell, m, spec, sg, adv)
        test_ode(w, d, ell, m, spec, adv)
        ulin = project_all(org(ell, m, spec), ell, ell, m, spec, sg, adv)
        assert not ulin.at(0) - one
        alpha = w.at(d - ell)
        tail = w - alpha * z ** (d - ell) * ulin
        assert not any(tail.at(n) for n in range(d + ell + 1))
        beta = tail.at(d + ell + 1)
        assert not (beta + 2 * K(ell, m, j) * alpha), (ell, m, spec, sg, adv, alpha, beta)
    print("Direct decay passed", tup, ell, m, "growth", alpha, flush=True)


if __name__ == "__main__":
    tests = [
        (2, ((2, 0, "E"), (2, 1, "E"), (2, 1, "E"))),
        (3, ((2, 2, "E"), (3, -1, "E"), (2, 2, "E"))),
        (3, ((2, 2, "E"), (2, 2, "E"), (3, -3, "E"))),
        (3, ((2, 2, "E"), (2, 2, "E"), (3, -3, "V"))),
        (3, ((2, 2, "E"), (2, -1, "E"), (3, 2, "E"))),
        (3, ((1, 1, "V"), (1, 1, "V"), (3, -3, "V"))),
        (3, ((2, 2, "E"), (2, -1, "V"), (3, 2, "V"))),
        (3, ((3, 1, "E"), (3, 1, "E"), (3, -3, "E"))),
        (3, ((3, 1, "V"), (3, 1, "V"), (3, -3, "V"))),
        (4, ((2, 0, "E"), (2, 1, "E"), (2, 1, "E"))),
        (4, ((3, 1, "E"), (3, 1, "E"), (3, -3, "E"))),
        (5, ((3, 1, "E"), (3, 1, "E"), (3, -3, "V"))),
        (5, ((2, 2, "E"), (2, 2, "E"), (3, -3, "E"))),
    ]
    for measured, legs in tests:
        check(legs, measured)
    print("All", len(tests), "decays checked in both helicities and both extreme projections.")
