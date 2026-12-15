"""Generate the six field tables outside the source directory and compare each to its archive."""

from pathlib import Path
import hashlib, importlib.util, json, os, subprocess, sys, tempfile, time

CODE = Path(__file__).resolve().parent
JOBS = {"sources": 15, "decaying": 6, "growing": 15, "incident": 14, "upper": 2, "charged": 2}
FILES = {"sources": "channels_u15.json", "incident": "leak_u14.json"}


def regenerate(data, groups=None):
    if importlib.util.find_spec("flint") is None:
        raise SystemExit("Install python-flint from requirements.txt for regeneration.")
    with tempfile.TemporaryDirectory(prefix="cubic2246_") as name:
        folder = Path(name)
        for group in groups or JOBS:
            start = time.perf_counter()
            print("Recomputing", group, flush=True)
            env = dict(
                os.environ,
                CUBIC_ORDER=str(JOBS[group]),
                OMP_NUM_THREADS="1",
                OPENBLAS_NUM_THREADS="1",
                NUMEXPR_NUM_THREADS="1",
                MKL_NUM_THREADS="1",
                PYTHONIOENCODING="utf-8",
                PYTHONDONTWRITEBYTECODE="1",
            )
            subprocess.run(
                [sys.executable, "-B", str(CODE / "generate.py"), group],
                cwd=folder,
                env=env,
                check=True,
            )
            table = FILES.get(group, group + ".json")
            result = (folder / table).read_bytes()
            original = (data / table).read_bytes()
            if json.loads(result) != json.loads(original):
                raise ValueError(f"{table} differs from archived data")
            print(
                f"  {table} matches. SHA256 {hashlib.sha256(result).hexdigest()} ({time.perf_counter()-start:.1f} s)",
                flush=True,
            )


if __name__ == "__main__":
    regenerate(CODE.parent / "data")
