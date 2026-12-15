"""Check the orbit-space projectors and the separated linear flux."""
from pathlib import Path
import os
import subprocess
import sys


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    root = Path(__file__).resolve().parent
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", PYTHONUTF8="1")
    env.pop("PYTHONOPTIMIZE", None)
    for script in ("gravity_projectors.py", "gravity_pairing.py"):
        subprocess.run([sys.executable, "-B", str(root/script)], cwd=root, env=env, check=True)
    sys.dont_write_bytecode = True
    from maxwell_pairing import verify
    verify()
    print("All quotient and flux checks passed.")


if __name__ == "__main__":
    main()
