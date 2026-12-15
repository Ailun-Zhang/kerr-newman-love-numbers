"""Reproduce eight Maxwell-containing vertices with independent angular eigenvalues."""
import argparse
import json
from pathlib import Path


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild", action="store_true", help="Write data in a fresh tree.")
    options = parser.parse_args()
    folder = Path(__file__).resolve().parent / "data" / "maxwell"
    if options.rebuild:
        if folder.exists():
            raise SystemExit("Use check.py --full to rebuild without replacing existing data.")
        folder.mkdir(parents=True)
        import maxwell_density
        maxwell_density.generate()
        from maxwell_build import interpolate, data
        primitives = {name: interpolate(name) for name in data}
        (folder / "primitive.json").write_text(json.dumps(primitives, separators=(",", ":")),
                                              encoding="utf-8")
    from maxwell_certificate import verify
    from maxwell_endpoints import check
    verify()
    check()
    print("Maxwell sectors passed. 128 polynomial identities and 576 endpoint tests.")


if __name__ == "__main__":
    main()
