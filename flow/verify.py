"""End-to-end checks of the resonant tidal map. No network requests."""

from pathlib import Path
import argparse
import os
import sys
import json
import itertools
import subprocess
import time

ROOT = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / "series"))
if not __debug__:
    raise RuntimeError("Assertions must be enabled.")


def run_task(job, depth):
    print(f"Checking {job} with radial depth {depth}", flush=True)
    subprocess.run(
        [sys.executable, "-B", str(Path(__file__).resolve()), "--job", job],
        env={**os.environ, "DEPTH": str(depth)},
        check=True,
    )


def high(depth):
    """Polarize a quartet in all four directions without factorials."""
    from electro import alphas, ml, K, zero

    seen = set()
    cases = json.loads((ROOT / "data" / "cases.json").read_text(encoding="utf8"))
    for raw in cases:
        legs = tuple(map(tuple, raw))
        assert tuple(sorted(legs)) == legs and legs not in seen
        seen.add(legs)
        assert len(legs) == 4 and all(2 <= abs(m) <= l and b in "EBVW" for l, m, b in legs)
        ms = [row[1] for row in legs]
        assert not sum(ms) and all(abs(x + y) >= 2 for x, y in itertools.combinations(ms, 2))
    assert len(seen) == 50
    N = 0
    t = time.perf_counter()
    for legs in sorted(seen):
        need = sum(l for l, m, b in legs) - 2 * legs[0][0]
        if need != depth:
            continue
        terms = {}
        for i, leg in enumerate(legs):
            if leg in terms:
                continue
            ell, m, b = leg
            e, a = alphas(legs[:i] + legs[i + 1 :], ell, b)
            if b in "EV":
                assert not a
            else:
                assert not e
            f = (e if b in "EV" else -a) * (-1 if b in "VW" else 1)
            terms[leg] = f * K(ell, m, 1 if b in "VW" else 2) * ml(ell, m)
        assert not sum((terms[leg] for leg in legs), zero), legs
        N += 1
        print("quartet", legs, "weighted sum = 0", round(time.perf_counter() - t, 2), "s", flush=True)
    assert N
    print("Passed", N, "distinct quartets of depth", depth, flush=True)


def direct():
    from coupled_verify import experiment, predict
    from solids import Q, D

    assert D == 17
    for mass, charge in ((Q(5, 4), Q(3, 4)), (Q(1), Q(0))):
        running, tail = experiment(mass, charge)
        assert set(running) == {6, 7, 8} and len(tail) == 2
        assert not any(v - w for v, w in zip(tail, predict(mass, charge)))
        observed = [{str(int(k)): str(v) for (i, j, k, h), v in item.p.terms() if v} for item in tail]
        stored = json.loads((ROOT / "data" / "decays.json").read_text(encoding="utf8"))
        assert observed == stored[str(charge / mass)]
        print("Direct decay after complete subtraction, Q/M =", charge / mass, "passed.", flush=True)


def channels():
    from solids import Q, u, solid, solution, logpart, project_all, co, test_ode, D
    import math

    assert D == 6
    examples = [
        ((2, 2, 4), 2, "E", 6, Q(-32, 65)),
        ((2, 2, 6), 2, "E", 6, -Q(53888, 8423415) - Q(8513408, 16081065) * u**2),
        ((2, 3, 5), 2, "E", 6, Q(115504, 3132675) + Q(1792432, 7309575) * u**2),
        ((2, 2, 3), (2, 2, 1), "E", 5, -Q(3136, 6435)),
        ((2, 2, 3), 1, "E", 3, Q(112, 1485) + Q(28, 495) * u**2),
        ((3, 3, 3), 1, "E", 3, Q(1792, 160875) * (1 + 3 * u * u / 4) * (1 - Q(248, 7) * u * u)),
        ((3, 3, 3), 1, "V", 3, Q(32, 3378375) * (288 - 100 * u * u - 4553 * u**4)),
        ((2, 2, 4), 2, "V", 6, Q(120, 1365)),
    ]
    for sizes, m, spec, ell, expected in examples:
        weights = m if isinstance(m, tuple) else (m,) * 3
        legs = tuple((l, j, spec) for l, j in zip(sizes, weights))
        sys0 = solution(legs, incoming=solid)
        n = sys0.powers[7]
        az = sys0.ms[7]
        wave = logpart(sys0)
        mult = math.prod(math.factorial(legs.count(w)) for w in set(legs))
        for sg in (-1, 1):
            p = project_all(wave, n, ell, az, spec, sg)
            test_ode(p, n, ell, az, spec)
            measured = co(p, n, ell) / mult
            assert not (measured - expected), (legs, measured, expected)
        print("solid", legs, "→", ell, az, "growth", measured, flush=True)
    legs = ((2, 2, "E"), (2, 2, "E"), (4, 0, "E"))
    out = logpart(solution(legs, incoming=solid))
    assert not (co(project_all(out, 8, 6, 4, "E", 1), 8, 6) / 2 + Q(192, 65))
    print("Axisymmetric input and two sectoral fields agree with the static L=4 reference.")


def projected():
    from family import make, cq, Y2, sy

    assert int(os.environ["DEPTH"]) == 4
    t = cq**2
    args = ((2, 2, "G"), (2, 2, "G"), (6, 2, "G"))
    _, A, _ = make(args, (6, 6))
    pred = [
        16
        * ((5852968 + 523864 * t - 659120 * t**2) * Y2 - (1 - t) * (70728 + 205786 * t + 67515 * t**2))
        / 176891715,
        16 * cq * ((453024 - 116688 * t) * Y2 - (1 - t) * (8554 + 11683 * t)) / 10405395,
    ]
    assert all(sy.cancel(x - y) == 0 for x, y in zip(A, pred))
    print("Coupled potential conversion passed at arbitrary mass, charge and spin.")
    for j in ("G", "V"):
        legs = ((2, 2, j), (2, 2, j), (4, 2, j))
        _, hh, _ = make(legs, (6, 6))
        if j == "G":
            pp = [75 * t**2 - 430 * t - 672, cq * (115 * t - 1142)]
        else:
            pp = [cq * (1142 * t - 115), 672 * t**2 + 430 * t - 75]
        assert all(sy.cancel(x - y / 1365) == 0 for x, y in zip(hh, pp))
    print("Both 2246 polarizations agree with the static archive and the full charged fields.")


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument(
        "--full",
        action="store_true",
        help="50 signed crossing tests and two complete 18-grade calculations",
    )
    a.add_argument("--job", choices=["high", "direct", "channels", "projected"], help=argparse.SUPPRESS)
    options = a.parse_args()
    if options.job:
        if options.job == "high":
            high(int(os.environ["DEPTH"]))
        elif options.job == "direct":
            direct()
        elif options.job == "channels":
            channels()
        else:
            projected()
    else:
        run_task("channels", 6)
        run_task("projected", 4)
        subprocess.run(
            [sys.executable, "-B", str(ROOT / "physical" / "direct.py")],
            env={k: v for k, v in os.environ.items() if k not in ("USE_Q", "USE_U", "LMAX")},
            check=True,
        )
        if options.full:
            cases = json.loads((ROOT / "data" / "cases.json").read_text(encoding="utf8"))
            for d in sorted({sum(l for l, m, b in legs) - 2 * legs[0][0] for legs in cases}):
                run_task("high", d)
            run_task("direct", 17)
        print("All selected flow checks passed.")
