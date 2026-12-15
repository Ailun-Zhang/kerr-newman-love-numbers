"""Two cubic products in the m=2 response of a reflection-symmetric mass quadrupole."""

import argparse
import os

os.environ["KN_SECULAR_DEGREE"] = "2"
from secular import (
    experiment,
    commutator,
    Qrat,
    unit,
    zero,
    u,
    bg,
    empty,
    calc,
    extend,
    incident,
    build,
    eq,
    logder,
    no,
    plus,
    scale,
    z,
)
from geom import q as clock_symbol
from kerr_waves import mode
from shoom import aligned
import freedom
import timed


def aligned_probe(envelope=zero):
    first, second = aligned()
    state = {0: bg}
    for mask in (1, 2, 4, 3, 5, 6, 7):
        d = mask.bit_count() * 2
        m = 2 if mask & 4 else 0
        waves = empty()
        shift = empty()
        if mask in (1, 2, 3):
            val = second if mask == 3 else first
        elif mask == 4:
            val = incident(d, m)
        else:
            extend(state, mask, *empty(), d, m)
            if mask == 7 and envelope:
                shift = commutator(state, 4, 2 * envelope, 1, 0, 2, True)
            val, waves, logs, _ = build(d, m, plus(calc(state, mask, d, m), shift), mask == 7)
        extend(state, mask, *val, d, m)
        assert no(plus(plus(calc(state, mask, d, m), shift), logder(waves, d, m))) and no(
            eq(waves, d, m)
        )
    A = Qrat(512, 81) * u**2
    K = -Qrat(16, 15) * u * (1 - 3 * u * u)
    assert 2 in logs and set(logs) <= {2, -3}
    decay = logs.get(-3, zero) / 2
    assert not (logs[2] / 2 - A or decay - K * (-2 * A + 4 * envelope))
    if envelope:
        assert not decay
    print("PASS aligned pair", A, decay, flush=True)


def check(probe=2, envelope=zero, frame=zero, rotation=zero, verbose=False, metric=False):
    choice = {1: {(1, 4): rotation}} if rotation else None
    state, waves, logs, rates = experiment(
        probe=probe, envelope=envelope, frame=frame, choice=choice, verbose=verbose
    )
    # The wave coefficients returned by experiment already divide by 2!.
    # The arrays for the direct Ricci test retain the two independent labels.
    p = u * (probe // 2)
    A = Qrat(512, 9) * p * p
    phase = -Qrat(1024, 945) * p**3 + probe * frame
    K = -Qrat(16, 15) * p * (1 - 3 * p * p)
    even = 128 * p * (45360 + 132277 * p * p) / 99225
    assert 2 in logs and set(logs) <= {2, -3}
    assert not logs[2] - A - phase
    decay = logs.get(-3, zero)
    assert not decay - K * (-2 * A + even + 4 * envelope - 4 * probe * rotation)
    if not A - 2 * envelope:
        assert not decay and not phase
    if metric:
        assert probe == 2
        assert timed.verify(state, waves, clock_symbol, u * Qrat(5, 7), zero, envelope, rank=2)
    print("PASS quadrupole", probe, envelope, frame, rotation, rates, flush=True)


def remaining():
    # At azimuth four only a single degree of each radial branch can enter.
    for k in (4, -5):
        pair = scale(mode(4, 4, False, k < 0), z ** (4 - k))
        assert not freedom.change(pair, 4, 4, incident(2, -2), 2, -2)
    print("Both opposite test columns at m=4 passed.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verbose", action="store_true")
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    aligned_probe()
    check(metric=True, verbose=args.verbose)
    if args.full:
        check(probe=-2)
        check(metric=True, envelope=unit + u, frame=u**3, rotation=u)
        aligned_probe(envelope=Qrat(256, 81) * u * u)
        check(
            metric=True,
            envelope=Qrat(256, 9) * u * u,
            frame=Qrat(512, 945) * u**3,
            rotation=16 * u * (45360 + 132277 * u * u) / 99225,
        )
        freedom.allzero(2)
        remaining()
    print("All quadrupole checks passed.")


if __name__ == "__main__":
    main()
