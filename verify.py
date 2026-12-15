"""Reproduce the Python tests for Cubic Love Numbers of Kerr-Newman Black Holes."""

import argparse
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent

# A plus adds --full in a full run. An asterisk marks a regeneration-only step.
GROUPS = {
    "orientation": (
        "+flow/orientation/verify.py",
        "flow/orientation/full.py --check",
        "flow/orientation/exceptional.py",
        "flow/orientation/hermite.py",
        "figures/check_orientation.py",
        "sources/real_sources.py",
    ),
    "metric": (
        "+flow/physical/mixed33.py",
        "+flow/physical/verify_low.py",
        "*flow/physical/verify_low.py --static",
        "+flow/physical/zero_checks.py",
        "+flow/physical/quad11.py",
    ),
    "catalog": ("+flow/low_mass/verify.py", "work/ordering/verify.py", "+flow/comparison.py"),
    "real": ("flow/secular/shape.py", "+flow/secular/verify.py", "*flow/secular/auxiliary.py"),
    "dynamics": (
        "binary/conics.py",
        "binary/ring_check.py",
        "frequency2/radial.py",
        "frequency2/flat.py",
        "frequency2/metric.py",
    ),
    "octupole": ("+flow/octupole/verify.py", "flow/octupole/limits.py", "*flow/independent/run.py"),
    "transverse": ("+flow/transverse/check.py", "*flow/decay_tests.py"),
    "loading": (
        "work/loading/certify.py",
        "work/loading/raw31.py",
        "*work/loading/joint.py --controls",
        "*work/loading/reproduce.py",
    ),
    "map": (
        "+flow/verify.py",
        "*flow/crossings.py",
    ),
    "fields": (
        "+four_dimensions/verify.py",
        "+low_modes/verify.py",
    ),
    "charge": (
        "+cubic/verify.py",
        "figures/check_points.py",
    ),
    "proof": (
        "bridge/check.py",
        "reflection/gauge.py",
        "reflection/axis.py",
        "transport/check.py",
        "transport/extreme/check_range.py",
        "induction/check.py",
        "work/check.py",
        "horizon/extreme/confluence.py",
        "horizon/extreme/transfer.py",
    ),
    "frame": (
        "axis/verify.py",
        "+exterior/verify.py",
        "+exterior/aligned/verify.py",
    ),
    "quadratic": (
        "+quadratic/check.py",
        "+quadratic/general/check.py",
        "*quadratic/residues/onshell.py",
        "*quadratic/residues/anchors.py",
        "*quadratic/residues/crossed.py",
    ),
    "matching": (
        "matching/verify.py",
        "frequency/check.py",
        "*matching/reproduce.py",
        "*frequency/regenerate.py --all --exterior",
    ),
}


def commands(groups, full):
    for name in groups:
        for step in GROUPS[name]:
            if not full and step.startswith("*"):
                continue
            script, *flags = step.lstrip("+*").split()
            if full and step.startswith("+"):
                flags.append("--full")
            yield name, script, flags


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--group", choices=GROUPS, action="append", help="repeat to select several groups"
    )
    parser.add_argument(
        "--full", action="store_true", help="regenerate the fields and verify the tables"
    )
    parser.add_argument("--list", action="store_true", help="print commands without running them")
    args = parser.parse_args()
    if not __debug__:
        parser.error("The checks require assertions. Run without -O.")
    env = dict(
        os.environ,
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        PYTHONDONTWRITEBYTECODE="1",
        PYTHONUTF8="1",
        PYTHONUNBUFFERED="1",
    )
    env.pop("PYTHONOPTIMIZE", None)
    start = time.monotonic()
    count = 0
    for group, script, flags in commands(args.group or GROUPS, args.full):
        print(f"[{group}] python -B {script}", *flags, flush=True)
        if args.list:
            continue
        step = time.monotonic()
        subprocess.run(
            [sys.executable, "-B", str(ROOT / script), *flags], cwd=ROOT, env=env, check=True
        )
        count += 1
        print(f"Passed {script} in {time.monotonic() - step:.1f} s", flush=True)
    if count:
        print(f"All {count} requested checks passed in {time.monotonic() - start:.1f} s.")


if __name__ == "__main__":
    main()
