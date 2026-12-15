"""Verify the factorized GGG and GEE identities or recompute their raw densities."""
import argparse
import json
import os
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Use Python with assertions enabled.")
sys.dont_write_bytecode = True
os.environ["OMP_NUM_THREADS"] = "1"

from primitives import verify_all

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data" / "vertices.json"


def table(z):
    return {
        "powers": [z.a,z.b,z.c],
        "terms": [[list(map(int,k)),str(v)] for k,v in z.p.terms()],
    }


def generate():
    from gravity import calculate, check_divergence
    from null_blocks import reduced
    from maxwell import check_mixed
    from null_frame import compute

    from signed_legs import gravity_signs, dipoles
    gravity_signs()
    dipoles()
    assert not compute((1,1,1))
    rr, _ = calculate()
    assert not rr - reduced()
    print("The two-by-two connection blocks reproduce the complete Ricci component.")
    check_divergence()
    matter = check_mixed()
    return {"gravity": table(rr), "maxwell": table(matter)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="Reconstruct all three-field tensors.")
    parser.add_argument("--output", type=Path, help="Save a rebuilt table in a new directory.")
    options = parser.parse_args()
    if options.output and not options.full:
        parser.error("--output requires --full")
    if options.full:
        fresh = generate()
        if options.output:
            folder = options.output.resolve()
            if folder.is_relative_to(ROOT):
                parser.error("Choose a new directory outside this package.")
            folder.mkdir(parents=True, exist_ok=False)
            (folder/"vertices.json").write_bytes((json.dumps(fresh,separators=(",",":"))+"\n").encode("utf-8"))
        data = json.loads(DATA.read_text(encoding="utf-8"))
        assert fresh == data, "The original tensor density does not match the supplied table."
        print("Both regenerated densities match the table.")
    else:
        data = json.loads(DATA.read_text(encoding="utf-8"))
    verify_all(data)
    print("PASS 128 polynomial identities and 224 endpoint checks.")


if __name__ == "__main__":
    main()
