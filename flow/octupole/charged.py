"""Direct charged orbit equations for three physical electric Maxwell octupoles."""

from pathlib import Path
import sys, json
import os

os.environ["DEPTH"] = "13"
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "series"))
from coupled_verify import *


def incident(M, Qc):
    # Remove the physical electric dipole leaked from the required gravitational acceleration.
    val = pair_add(scale_all(solid(3, 1, "E"), -Qc), scale_all(solid(3, 1, "V"), M))
    tail = scale_all(solid(1, 1, "V"), -Q(4, 5) * Qc**2 / M * u**2 * z**2)
    wave = boost(pair_add(val, tail), M, Qc)
    fields = [decode((wave[2 * j + 1] + wave[2 * j + 2]).at(2) / 2, 1).get(1, zero) for j in range(2)]
    assert not (fields[0] - Q(4, 5) * Qc / M * u**2) and not (fields[1] - Q(4, 25) * u**2)
    print("incident", Qc / M, fields, flush=True)
    with charged(M, Qc):
        verify(field_eq(dict(ebg), 1, wave, 3, 1), "linear")
    return wave


def predicted(M, Qc):
    chi = Qc / M
    v = chi**2
    x = -(u**2)
    fg = (
        16515 * v**2 * x**2
        + 200 * v**2 * x
        - 10974 * v * x**2
        + 20694 * v * x
        + 600 * v
        - 5541 * x**2
        + 1084 * x
        + 192
    )
    fe = (
        160875 * v**3 * x**2
        - 36250 * v**2 * x**2
        + 203910 * v**2 * x
        + 5880 * v**2
        - 115519 * v * x**2
        + 81604 * v * x
        + 3840 * v
        - 9106 * x**2
        + 200 * x
        + 576
    )
    factor = 6 * u * Q(8, 105) * M**4 * (1 + 8 * x) * (1 + Q(5, 4) * x)
    return [factor * (-32 * chi * fg / 1299375), factor * (-32 * fe / 16891875)]


def test(M, Qc):
    assert M * M - Qc**2 == 1 and D >= 13
    v = incident(M, Qc)
    with charged(M, Qc):
        triple = ((3, 1, "V"),) * 3
        sol = solution(triple, incoming=lambda *args: v)
    inc, target = matches(scale_all(logpart(sol), Q(1, 6)), 9, 3, M, Qc)
    dif = [a - b for a, b in zip(target, predicted(M, Qc))]
    assert not any(dif), dif
    print("PASS charged field", Qc / M, flush=True)
    return [{str(int(k)): str(c) for (h, w, k, r), c in t.p.terms() if c} for t in target]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    supplied = json.loads(Path(__file__).with_name("decays31.json").read_text(encoding="utf8"))
    cases = ((101, 20, 99), (41, 9, 40), (5, 3, 4), (17, -8, 15), (1, 0, 1))
    results = {}
    for m, q0i, b in cases:
        start = time.monotonic()
        results[str(Q(q0i, m))] = test(Q(m, b), Q(q0i, b))
        assert results[str(Q(q0i, m))] == supplied[str(Q(q0i, m))]
        print("elapsed", time.monotonic() - start, flush=True)
    assert results == supplied
