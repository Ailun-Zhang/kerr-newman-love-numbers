"""Earlier static normalization. A trusted copy of the RN vertex is optional."""

from pathlib import Path
from fractions import Fraction as Q
import json, sys


def regenerate(path):
    path = Path(path).resolve()
    if not all((path / n).is_file() for n in ("response.py", "radial_kernel.py")):
        raise ValueError("Pass the earlier route_a directory.")
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(path))
    import response as A

    assert Path(A.__file__).resolve() == path / "response.py"
    import sympy as sp

    def wave(l, m, kind):
        z = sp.symbols("z")
        h = sp.Poly(sp.diff(sp.legendre(l, z), z, m), z).monic()
        p = sum((A.z**j * A.r2 ** ((l - m - j) // 2) * v for (j,), v in h.terms()), A.A.zero)
        amp = sum(
            (
                (-1) ** k * sp.binomial(m, 2 * k) * A.x ** (m - 2 * k) * A.y ** (2 * k)
                for k in range(m // 2 + 1)
            ),
            A.A.zero,
        )
        return l, kind, p * amp

    out = {}
    # Three real cosine factors give one quarter of the highest harmonic.
    # The vertex is labeled. Repeated electric octupoles contribute 3!,
    # and repeated gravitational quadrupoles contribute 2!.
    for key, kind, inputs, ell, repeat in (
        ("Maxwell", "E", [(3, 1)] * 3, 3, 6),
        ("gravity", "G", [(2, 2), (2, 2), (6, 2)], 6, 2),
    ):
        waves = tuple(wave(l, m, kind) for l, m in inputs)
        d = 4 * A.seed_kernel(wave(ell, ell, kind), waves) / repeat
        growth = d / A.legendre_ratio(ell, kind)
        out[key] = dict(decay=str(Q(str(d))), growth=str(Q(str(growth))))
    return out


if __name__ == "__main__":
    print(json.dumps(regenerate(sys.argv[1]), indent=1))
