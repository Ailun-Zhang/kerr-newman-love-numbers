"""Check two prime fields, including the centered and uncentered readings."""

from pathlib import Path
import os
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for prime, item in [(1000003, "orbit"), (1000003, "crossed"), (1000033, "crossed")]:
        print("Prime", prime, item, flush=True)
        env = dict(os.environ, ORBIT_TEST_PRIME=str(prime))
        subprocess.run([sys.executable, "-B", str(ROOT / (item + ".py"))], env=env, cwd=ROOT, check=True)
    print("All modular calculations passed.")
