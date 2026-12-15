"""Check or regenerate both incident polarizations and both reflected test parities."""
import argparse
from pathlib import Path

from gravity_density import export
from gravity_certificate import verify, find
from gravity_endpoints import boundary


def check(root, rebuild=False):
    for family in ("electric", "magnetic"):
        folder = root / family
        density = folder / "density.json"
        if rebuild:
            folder.mkdir(parents=True, exist_ok=True)
            print(f"Building the {family} gravity density", flush=True)
            export(density, magnetic=family == "magnetic")
        for parity in (0, 1):
            if rebuild:
                find(folder, parity)
            pieces = verify(folder, parity)
            count = sum(boundary(density, pole, parity) for pole in (-1, 1))
            name = ("even", "odd")[parity]
            print(f"Gravity {family}/{name} passed. "
                  f"{len(pieces)} polynomial identities and {count} endpoint tests.", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild", action="store_true", help="Write results in a fresh data folder.")
    args = parser.parse_args()
    target = Path(__file__).resolve().parent / "data" / "gravity"
    if args.rebuild and target.exists():
        raise SystemExit("Refusing to replace existing data. Use the top-level check.py --full.")
    check(target, args.rebuild)
