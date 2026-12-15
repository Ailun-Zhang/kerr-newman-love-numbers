"""Reproduce the neutral, secular, equal-clock Kerr tests in the working paper."""

import argparse
import os
import subprocess
import sys
from pathlib import Path

os.environ["KN_SECULAR_DEGREE"] = "3"
from secular import Qrat, unit, zero, u, experiment
from geom import q as clock_symbol
import freedom
import timed


def expected(probe=3, envelope=zero, frame=zero, rotation=zero):
    p = u * (probe // 3)
    K = -Qrat(8, 35) * p * (1 - 8 * p * p) * (1 - 5 * p * p / 4)
    A = (896 + 155072 * p * p) / 1485
    phase = -Qrat(512, 315) * p**3 + probe * frame
    even = 64 * p * (45360 + 132277 * p * p) / 33075 - 4 * probe * rotation
    return {
        5: Qrat(3136, 715) * unit,
        # The helicity-difference basis changes sign under conjugation.
        4: Qrat(30464, 2475) * u,
        3: A + phase,
        -4: K * (-2 * A + even + 4 * envelope),
    }


def solve_and_compare(
    probe=3, envelope=zero, frame=zero, rotation=zero, center=0, verbose=False, check_metric=False
):
    choice = {1: {(1, 4): rotation}} if rotation else None
    state, waves, logs, rates = experiment(
        frame=frame, choice=choice, probe=probe, center=center, envelope=envelope, verbose=verbose
    )
    wanted = expected(probe, envelope, frame, rotation)
    assert set(logs) == set(wanted)
    for k, v in logs.items():
        assert not v - wanted[k], (k, v, wanted[k])
    if check_metric:
        assert probe == 3
        # Charge is zero. Use the otherwise idle fourth formal indeterminate
        # as kappa in T=t+kappa log r. The direct check keeps both mixed
        # displacements and all t, log r and ordinary powers.
        assert timed.verify(
            state, waves, clock_symbol, u * Qrat(5, 7), -unit * Qrat(2, 3), envelope
        )
    print(
        "PASS m, envelope rate, axis angle, rigid rotation, centre, inferred rates",
        probe,
        envelope,
        frame,
        rotation,
        center,
        rates,
        flush=True,
    )


def weights():
    # Physical monic inputs for an equatorial Newtonian source, with the
    # common strength and phase stripped. Static controls from sibling tests.
    A = Qrat(-3, 4)
    B = Qrat(3, 8)
    C = Qrat(-15, 16)
    D = Qrat(5, 16)
    AA = (1568 + 6032 * u * u) / 1485
    BB = (896 + 155072 * u * u) / 1485
    AB = -128 * (7 - 44 * u * u) / 1485
    BC = 128 * (14 + 443 * u * u) / 4455
    a = A * A * D * AA + B * B * D * BB + A * B * C * AB + B * B * C * BC
    assert not a - Qrat(37, 8) * u * u
    K = -Qrat(8, 35) * u * (1 - 8 * u * u) * (1 - 5 * u * u / 4)
    assert not -2 * K * a - Qrat(37, 70) * u**3 * (4 - 5 * u**2) * (1 - 8 * u**2)
    print("PASS equatorial sum", a, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="include all controls")
    parser.add_argument("--verbose", action="store_true")
    parser.add_argument(
        "--series", help="optional location of the repository flow/series directory"
    )
    parser.add_argument("--auxiliary", action="store_true", help="also check the l=4 probe")
    args = parser.parse_args()
    weights()
    solve_and_compare(verbose=args.verbose, check_metric=True)
    if args.full:
        cmd = [sys.executable, "-B", str(Path(__file__).with_name("orbit_pair.py"))]
        if args.series:
            cmd += ["--series", args.series]
        subprocess.run(cmd, check=True)
        subprocess.run(cmd + ["--deep"], check=True)
        freedom.allzero()
        freedom.allpairs()
        solve_and_compare(probe=-3)
        # σ=1+u tests a real variation in the incident amplitude as well
        # as an independent phase rate. The extra rotations and the
        # second-order centre are set to nonzero values at the same time.
        solve_and_compare(envelope=unit + u, frame=u**3, rotation=u, center=1, check_metric=True)
    cmd = [sys.executable, "-B", str(Path(__file__).with_name("quadrupole.py"))]
    if args.full:
        cmd.append("--full")
    if args.verbose:
        cmd.append("--verbose")
    subprocess.run(cmd, check=True)
    if args.auxiliary:
        subprocess.run(
            [sys.executable, "-B", str(Path(__file__).with_name("auxiliary.py"))], check=True
        )
    print("All secular tests passed.", flush=True)


if __name__ == "__main__":
    main()
