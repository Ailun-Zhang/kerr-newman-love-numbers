"""Test the conditional equal-frequency difference of two calibrated drives.

Use python -B ring_check.py [path/to/matching/data/ring_fields.json].
The test reads exact responses to an axial tide and a frequency variation.
It checks a local prediction. It does not solve an inspiralling binary.
"""

from pathlib import Path
import json
import sys
import sympy as sp

r, H, P = sp.symbols("r H P")
Y, w, chi, gamma = sp.symbols("Y w chi gamma")
A, B = sp.symbols("A B")


def read(path):
    with Path(path).open(encoding="utf-8") as source:
        data = json.load(source)
    return {
        name: {k: sp.sympify(v, locals={"r": r, "H": H, "P": P}) for k, v in row.items()}
        for name, row in data.items()
    }


def c5(y):
    """r^(-5), r=curvature radius in mass units. H=log(r/2) stays formal."""

    # Only P=Li2(1-r/2) is nonalgebraic in a physical radius. The large-r
    # expansion here can stop once all terms contributing to r^-5 are kept.
    def kernel(j):
        if j == 0:
            return -(H**2) / 2 - sp.pi**2 / 6
        return 2**j * (H / j + sp.Rational(1, j**2))

    top, bottom = map(sp.expand, sp.cancel(y).as_numer_denom())
    if bottom.has(P) or sp.degree(top, P) > 1:
        raise ValueError("Expected an expression linear in the dilogarithm.")
    if not top:
        return sp.S.Zero
    n, d = sp.degree(top, r), sp.degree(bottom, r)
    if n - d > 4:
        raise ValueError("Unexpected leading power.")
    ans = {}
    for i in range(n, d - 6, -1):
        temp = top.coeff(r, i).subs(P, 0)
        temp += sum(top.coeff(r, j).coeff(P, 1) * kernel(j - i) for j in range(i, n + 1))
        temp -= sum(bottom.coeff(r, i - k) * a for k, a in ans.items())
        ans[i - d] = sp.expand(temp / bottom.coeff(r, d))
    return ans.get(-5, sp.S.Zero)


def slope(y):
    """Coefficient of the single log at the fifth inverse power."""
    return sp.expand(c5(y)).coeff(H, 1)


def main(path):
    raw = read(path)
    static = raw["static"]
    dyn = raw["frequency"]["intensity1"]
    f = 1 - 2 / r
    if not __debug__:
        raise RuntimeError("Run without -O.")
    # W_* = f^2 log(M^2 |X_2|). The radius-independent normalization drops.
    assert sp.cancel(static["base0"] - f**2) == 0
    weighted = sp.cancel(static["intensity2"] - static["base2"] * static["intensity0"] / f**2)
    assert sp.cancel(weighted - static["weighted2"]) == 0
    assert c5(weighted + f**2 * A) == 256 * H / 15 + sp.Rational(9104, 675)
    assert c5(dyn) == -64 * H / 15 - sp.Rational(752, 225)
    assert sp.cancel(weighted + 4 * dyn - raw["compensated"]["weighted2"]) == 0
    assert c5(weighted + 4 * dyn) == sp.Rational(16, 135)
    # Change the drive and the residual axis shift together. The symbols
    # A and B stand for any common unknown local terms at this frequency.
    eps = -Y * w**2 / 2
    w2 = 2 * w - 2 * gamma * chi * Y * w**2
    term = (1 + gamma) * eps * chi**2 * slope(weighted) + w2 * chi * slope(dyn)
    term += w**2 * chi**2 * (A + B)
    projected = sp.expand(term).coeff(chi, 2)
    assert not projected.has(gamma)
    value = sp.cancel(sp.diff(projected, Y) / w**2)
    assert value == -sp.Rational(128, 15)
    print("PASS W_* local log sensitivities", slope(weighted), slope(dyn))
    print("Common-frequency difference per unit Y and w^2", value)


if __name__ == "__main__":
    default = Path(__file__).resolve().parents[1] / "matching" / "data" / "ring_fields.json"
    main(sys.argv[1] if len(sys.argv) == 2 else default)
