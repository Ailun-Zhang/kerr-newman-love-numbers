"""Rebuild the degree-five and Einstein-Maxwell comparisons from their inputs.

One sequential worker. No precomputed nonlinear solutions are read.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
# Physical q, seed amplitudes A,B, include the 4 q A / 5 correction.
CASES = {
    "kn":       ("3/5",   "1",    "-2/3", "1"),
    "miss":     ("3/5",   "1",    "-2/3", "0"),
    "neutral":  ("0",     "1",    "2/3",  "1"),
    "negative": ("-5/13", "1",    "2/3",  "1"),
    "mass":     ("3/5",   "5/4",  "-3/4", "1"),
    "voltage":  ("3/5",   "-3/4", "5/4",  "1"),
    "seedE":    ("3/5",   "0",    "1",    "1"),
    "seedG":    ("3/5",   "1",    "0",    "1"),
    "alt":      ("-5/13", "1",    "0",    "1"),
}


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def load(path):
    return json.loads(path.read_text(encoding="utf8"))


def prepare(folder):
    """Copy only sources and named input data, never files from a previous run."""
    src, dst = ROOT / folder.name, folder
    for item in src.rglob("*"):
        if item.is_file() and (item.suffix == ".py" or item.name in {
            "LICENSE", "Z.json", "independent_A_fixed.json", "independent_B_fixed.json",
            "expected.json",
        }):
            target = dst / item.relative_to(src)
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(item, target)


def run(work, file, *args, **settings):
    env = os.environ.copy()
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        env[key] = "1"
    env.update(settings)
    env.pop("PYTHONOPTIMIZE", None)
    env.pop("PYTHONPATH", None)
    proc = subprocess.run([sys.executable, "-B", "-u", file, *args],
                          cwd=work, env=env, capture_output=True, text=True)
    if proc.returncode:
        sys.stderr.write(proc.stdout[-2000:] + proc.stderr)
        raise RuntimeError(f"{file} returned {proc.returncode}")
    return proc.stdout


def channel(folder):
    prepare(folder)
    print("Solving the 14 mixed monomials through radial grade 13...", flush=True)
    progress = run(folder, "separate.py")
    require(len(progress.splitlines()) >= 14, "Incomplete degree-five solve")
    observed = load(folder / "separated.json")
    expected = load(folder / "expected.json")
    require(len(observed) == 14 and observed == expected, "Separated coefficients differ")
    run(folder, "verify.py")
    print("PASS  14 monomials, 56 projections and 24 matrix entries.", flush=True)
    return {"monomials": len(observed), "projections": len(observed)*4,
            "matrix_entries": 24, "coefficients": observed}


def electric(folder):
    prepare(folder)
    for i, (name, (q, A, B, comp)) in enumerate(CASES.items(), 1):
        print(f"[{i}/{len(CASES)}] q={q}, A={A}, B={B}, dipole correction={comp}",
              flush=True)
        env = dict(KERR_SPIN="4", MIX_TAG=name, HOLE_Q=q, G_IN=A, E_IN=B,
                   CORRECT_DIPOLE=comp, REPORT_SUFFIX="_full")
        run(folder, "mixed.py", KERR_DEPTH="40", **env)
        run(folder, "mixed.py", name+"_4_40.json", KERR_DEPTH="19", **env)
        row = load(folder / (name+"result_4_full.json"))
        require([row[k] for k in ("q", "A", "B", "comp")] == [q, A, B, comp],
                "Field labels do not match the requested data")
        for field in ("g", "e"):
            require(set(row[field]["moments"]) == set(map(str, range(3, 10))),
                    "Incomplete ordinary moment vector")
    run(folder, "validate.py")
    run(folder, "allwaves.py")
    verified = load(folder / "verified.json")
    full = load(folder / "allwaves.json")
    require(len(verified) == len(full) == 9, "Missing settings")
    zero = {"g": "0", "e": "0"}
    controls = [r for r in verified if r["comp"] == "0"]
    require(len(controls) == 1 and controls[0]["vs_zero_compensator"] == zero,
            "Negative control fails with the changed input")
    require(all("u**2" in s for s in controls[0]["residual"].values()),
            "Expected spin-squared discrepancy missing from the control")
    require(sum(r["comp"] == "1" and r["residual"] == zero for r in verified) == 8,
            "Incomplete 33 comparison")
    errors = [entry for result in full.values() for species in ("g", "e")
              for entry in result[species]["error"].values()]
    require(len(errors) == 126 and all(s == "0" for s in errors),
            "Expected exactly 126 vanishing residuals")
    print("PASS  8 compensated settings, 1 wrong-dipole control, "
          "126 ordinary entries through spin order four.", flush=True)
    return {"correct_settings": 8, "negative_controls": 1,
            "degree_range": [3, 9], "spin_order": 4, "ordinary_entries": len(errors),
            "wrong_dipole_residual": controls[0]["residual"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", choices=("channel", "electric", "all"), default="all")
    parser.add_argument("--output", type=Path, help="New directory for JSON records")
    args = parser.parse_args()
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        parser.error("Enable assertions and unset PYTHONOPTIMIZE.")
    if args.output and args.output.exists():
        parser.error("Output directory must be new.")
    try:
        import flint
        import sympy
    except ImportError as exc:
        parser.error(f"{exc}. Install the packages listed in requirements.txt.")
    summary = {"versions": {"python": sys.version.split()[0], "python-flint": flint.__version__,
                            "sympy": sympy.__version__}}
    with tempfile.TemporaryDirectory(prefix="kn-ordinary-") as tmp:
        work = Path(tmp)
        for task in (channel, electric):
            if args.only in ("all", task.__name__):
                summary[task.__name__] = task(work / task.__name__)
        if args.output:
            args.output.mkdir(parents=True)
            for glob in ("channel/separated.json", "electric/verified.json",
                         "electric/allwaves.json", "electric/*result_4_full.json"):
                for entry in work.glob(glob):
                    shutil.copyfile(entry, args.output / entry.name)
            (args.output / "summary.json").write_text(
                json.dumps(summary, indent=2, sort_keys=True)+"\n", encoding="utf8")
    print("All selected checks passed.", flush=True)


if __name__ == "__main__":
    main()

