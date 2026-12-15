"""Verify the distribution, run scientific checks and regenerate publication figures."""

from pathlib import Path
import argparse
import os
import subprocess
import sys

root = Path(__file__).resolve().parent
plots = (
    "spin_slices",
    "turning",
    "charge_map",
    "response_plots",
    "figures",
    "zeros",
    "diagnostics",
    "point_pattern",
    "octupole_purity",
)
used = (
    "spin_slices",
    "finite",
    "charge_map",
    "two_zeros",
    "charges",
    "spin_range",
    "three_zeros",
    "threshold",
    "reversals",
    "orders",
    "crossover",
    "phase",
    "locking",
    "point_pattern",
    "octupole_purity",
)


def run(*args):
    env = {
        **os.environ,
        "PYTHONDONTWRITEBYTECODE": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "OMP_NUM_THREADS": "1",
        "PYTHONUTF8": "1",
    }
    env.pop("PYTHONOPTIMIZE", None)
    print("Running", *args, flush=True)
    subprocess.run([sys.executable, *args], cwd=root, env=env, check=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument(
        "--full", action="store_true", help="recompute all field tables before plotting"
    )
    mode.add_argument(
        "--figures-only", action="store_true", help="verify plotted inputs and regenerate plots"
    )
    ap.add_argument(
        "--output",
        default="generated",
        help="figure directory, relative to repository root or absolute",
    )
    args = ap.parse_args()
    if not __debug__:
        raise RuntimeError("Please run with assertions enabled.")
    dest = (root / args.output).resolve()
    if dest.is_relative_to(root) and not dest.is_relative_to(root / "generated"):
        ap.error("Choose generated/ inside this repository or an output directory outside it.")
    run("-I", "make_manifest.py", "--check")
    if args.figures_only:
        run("-B", "figures/check_orientation.py")
        run("-B", "figures/check_points.py")
    else:
        run("-B", "verify.py", *(["--full"] if args.full else []))
    for name in plots:
        run("-B", "figures/" + name + ".py", str(dest))
    for name in used:
        for ext in (".pdf", ".png"):
            assert (dest / (name + ext)).stat().st_size > 1000
    run("-I", "make_manifest.py", "--check")
    print(len(used), "publication graphics and additional diagnostics in", dest)
