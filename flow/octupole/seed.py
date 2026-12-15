"""Obtain a complete cubic polynomial in independent seed fields from
the orbit equations. Keep the gravitational acceleration and the Maxwell
dipole separate to allow a charged source to be specified in physical units.
"""

import sys, os
from pathlib import Path

os.environ["DEPTH"] = "13"
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "series"))
from coupled_verify import *

from contextlib import redirect_stdout
import io, json


def experiment3(inputs):
    h = solution(inputs, incoming=solid)
    wave = logpart(h)
    d = h.powers[7]
    assert h.ms[7] == 3 and d + 4 <= D
    repeat = math.prod(math.factorial(inputs.count(a)) for a in set(inputs))
    wave = scale_all(wave, Q(1, repeat))
    kind = sum(a[2] == "V" for a in inputs) % 2
    tag = "V" if kind else "E"
    cols = []
    for ch in (1, -1):
        p = project_all(wave, d, 3, 3, tag, ch)
        test_ode(p, d, 3, 3, tag)
        cols.append(co(p, d, 3))
    assert not (cols[0] - cols[1])
    alpha = cols[0]
    with redirect_stdout(io.StringIO()):
        _, beta = matches(wave, d, 3, Q(1), Q(0))
    if beta is None:
        assert not alpha
        beta = [zero, zero]
    assert not beta[1 - kind]
    out = beta[kind]
    assert not out + 2 * K(3, 3, 1 if kind else 2) * alpha
    print(inputs, "measured", alpha, out, flush=True)
    return alpha, out


def main():
    data = {}
    for legs in itertools.combinations_with_replacement([(3, 1, "E"), (3, 1, "V"), (1, 1, "V")], 3):
        alpha, beta = experiment3(legs)

        def record(v):
            assert not v.b
            return {int(iv): str(c) for (i, j, iv, t), c in v.p.terms() if c}

        data["".join("D" if i == 1 else k for i, j, k in legs)] = [record(alpha), record(beta)]
    supplied = json.loads(Path(__file__).with_name("ten.json").read_text(encoding="utf8"))
    assert json.loads(json.dumps(data)) == supplied
    print("Ten separate cubic fields agree through the first independent decay.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    main()
