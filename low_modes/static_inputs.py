"""Read or optionally regenerate the static 2233 and 2235 inputs from Zhang's RN kernel."""

from fractions import Fraction as Q
from pathlib import Path
import json, sys


def read(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def old_kernel(path):
    """Run only with an explicitly supplied, trusted checkout of the earlier route A code."""
    path = Path(path).resolve()
    if not all((path / f).is_file() for f in ("response.py", "radial_kernel.py")):
        raise ValueError("Expected the previous RN route_a directory")
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(path))
    import response as A

    if Path(A.__file__).resolve() != path / "response.py":
        raise ImportError("Unexpected response module")
    import sympy as sp

    def wave(l, m):
        z = sp.symbols("z")
        p = sp.Poly(sp.diff(sp.legendre(l, z), z, m), z).monic()
        k = sum((A.z**j * A.r2 ** ((l - m - j) // 2) * a for (j,), a in p.terms()), A.A.zero)
        h = sum(
            (
                A.x ** (m - 2 * j) * A.y ** (2 * j) * (-1) ** j * sp.binomial(m, 2 * j)
                for j in range(m // 2 + 1)
            ),
            A.A.zero,
        )
        return l, "G", h * k

    result = {}
    for mp, l in ((1, 3), (1, 5), (2, 5)):
        m = 2 * mp + 1
        # For either cosine triple the selected top m has coefficient 1/4.
        # The first two inputs are identical, so divide by two factorial.
        k = 2 * A.seed_kernel(wave(l, m), (wave(2, mp), wave(2, mp), wave(3, 1)))
        a = k / A.legendre_ratio(l, "G")
        result[f"{l}{m}"] = {"growth": str(Q(str(a))), "decay": str(Q(str(k)))}
    return result


if __name__ == "__main__":
    print(json.dumps(old_kernel(sys.argv[1]), indent=1))
