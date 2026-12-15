"""Rebuild the m=2 solutions or read and test the stored coefficients."""
import argparse
from pathlib import Path


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild", action="store_true", help="Solve for all powers in a fresh tree.")
    opts = parser.parse_args()
    if opts.rebuild:
        folder = Path(__file__).resolve().parent / "data"
        if folder.exists():
            raise SystemExit("Use check.py --full to preserve the supplied coefficients.")
        folder.mkdir(parents=True)
        import reconstruct
        reconstruct.main()
    import residuals
    residuals.main()


if __name__ == "__main__":
    main()
