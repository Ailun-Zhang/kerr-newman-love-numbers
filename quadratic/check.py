"""Check the stored certificates or regenerate the quadratic calculations in a fresh directory."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
CHECKS = {
    "gravity": "residues/gravity.py",
    "maxwell": "residues/maxwell.py",
    "direct": "residues/direct.py",
    "seed": "seed/seed.py",
    "projection": "projection/projections.py",
    "charging": "charging/response.py",
}
FOLDERS = {
    "gravity": "residues/data/gravity",
    "maxwell": "residues/data/maxwell",
    "direct": "residues/data/direct_coeffs.json",
    "seed": "seed/data",
    "projection": "projection/data",
}


def invoke(script, rebuild):
    args = [sys.executable, "-B", str(script)]
    if rebuild:
        args.append("--rebuild")
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               PYTHONDONTWRITEBYTECODE="1", PYTHONIOENCODING="utf-8")
    env.pop("PYTHONOPTIMIZE", None)
    subprocess.run(args, cwd=script.parent, env=env, check=True)


def compare(stored, new):
    if stored.suffix == ".json":
        if json.loads(stored.read_text(encoding="utf-8")) != json.loads(new.read_text(encoding="utf-8")):
            raise RuntimeError("Rebuilt direct certificate does not match the stored table.")
        return 1
    files = sorted(p.relative_to(stored) for p in stored.rglob("*.json"))
    rebuilt = sorted(p.relative_to(new) for p in new.rglob("*.json"))
    if not files or files != rebuilt:
        raise RuntimeError(f"Data inventory mismatch in {stored.name}: {files} versus {rebuilt}")
    for rel in files:
        given = json.loads((stored / rel).read_text(encoding="utf-8"))
        got = json.loads((new / rel).read_text(encoding="utf-8"))
        if given != got:
            raise RuntimeError(f"Rebuilt data differ in {rel}")
    return len(files)


def run(parts, dest=None):
    if dest is not None:
        if dest.resolve().is_relative_to(ROOT):
            raise ValueError("Choose an output directory outside the package.")
        dest.mkdir(parents=True, exist_ok=False)
        for p in ROOT.rglob("*.py"):
            rel = p.relative_to(ROOT)
            if any(a.startswith(".") or a == "__pycache__" for a in rel.parts):
                continue
            target = dest / rel
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(p, target)
    count = 0
    for part in parts:
        folder = FOLDERS.get(part)
        if part == "direct" and dest is not None:
            invoke(dest / "residues/build_direct.py", False)
        else:
            invoke((ROOT if dest is None else dest) / CHECKS[part], dest is not None and folder is not None)
        if dest is not None and folder is not None:
            number = compare(ROOT / folder, dest / folder)
            count += number
            print(f"Matched {number} regenerated {part} data files.", flush=True)
    if dest is not None:
        print(f"All {count} rebuilt JSON files match the stored data.")
    print("All requested quadratic checks passed.")


def main():
    if not __debug__:
        raise SystemExit("Run Python without -O or -OO.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="Regenerate data before comparison.")
    parser.add_argument("--output", type=Path, help="Keep a full run in this new directory.")
    parser.add_argument("--section", choices=tuple(CHECKS), help="Run only one group.")
    options = parser.parse_args()
    parts = (options.section,) if options.section else tuple(CHECKS)
    if options.section == "direct" and options.full:
        parts = ("gravity", "maxwell", "direct")
    if not options.section and not options.full:
        parts = ("direct", "charging", "projection", "seed")
    if options.output and not options.full:
        parser.error("--output requires --full")
    if not options.full:
        run(parts)
    elif options.output:
        run(parts, options.output.resolve())
    else:
        with TemporaryDirectory(prefix="quadratic-tides-") as scratch:
            run(parts, Path(scratch) / "rebuilt")


if __name__ == "__main__":
    main()
