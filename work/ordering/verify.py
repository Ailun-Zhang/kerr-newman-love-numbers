"""Exact tests for readout order, loading paths and inverse reconstruction."""

from pathlib import Path
import json
from mpmath import mp
import sympy as sp
from order import coefficients, pieces, reconstruct


def check():
    y, t = sp.symbols("y t")
    b, h = pieces(y)
    # Compare every paired log with the fully regenerated low-mass table.
    table = json.loads(
        (Path(__file__).resolve().parents[2] / "flow/low_mass/mass.json").read_text()
    )
    rows = [
        row
        for row in table
        if row["family"] == "2233"
        and row["equatorial"]
        and not any(item[1] == 0 for item in row["applied"])
    ]
    assert len(rows) == 3
    k = sp.Rational(8192, 21049875)
    weights = {1: sp.Rational(16, 75), 2: sp.Rational(8, 3), 3: sp.Rational(16, 5)}
    for row in rows:
        m = row["measured"][1]
        pair = (
            weights[m]
            * row["norm"]
            * m
            * sum(sp.Rational(c) * y**i for i, c in enumerate(row["folded"]))
        )
        expected = {1: b, 2: (b + h) / 2, 3: h}[m] * k
        # Table uses the positive output. The test for m=2 is its conjugate.
        assert sp.expand(pair - expected) == 0
    assert sp.factor((b + h) / 2 + 4 * (1 + 3 * y) * (31557 * y * y - 5557 * y - 252)) == 0
    assert sp.expand(3 * b - h - 84 * y * (3416 + 16101 * y - 4266 * y * y)) == 0
    c1, c2, c3 = b, (1 + t) * (b + h) / 4, (1 + 3 * t) * h / (3 + t)
    diff = c1 + c3 - 2 * c2
    assert sp.factor(2 * (3 + t) * diff / (1 - t) - (3 + t) * b + (1 - t) * h) == 0
    other = (3 + t) * (1 + t) * b - (1 + 8 * t - t * t) * h
    assert sp.factor(4 * (3 + t) * (c2 - c3) - other) == 0
    rhs = 46536 + 1791029 * y + 10679958 * y * y - 7312617 * y**3 - 25803306 * y**4
    assert sp.factor(other.subs(t, 10 * y / (1 - y)) * (1 - y) ** 2 - 4 * y * rhs) == 0
    assert 46536 * 30**4 - 7312617 * 30 - 25803306 > 0
    # The two weighted averages have unique zeros.
    rat = sp.factor(sp.diff(-h / b, y))
    assert all(c > 0 for c in sp.Poly(rat.as_numer_denom()[0], y).all_coeffs())
    for w in (sp.Rational(1, 2), sp.Rational(3, 8)):
        fac = (1 + w * (1 + t)) / ((1 + 3 * t) / (3 + t) + w * (1 + t))
        # Substitute t=z/(1+z), so that positive coefficients certify the sign.
        z = sp.Symbol("z")
        der = sp.cancel((-sp.diff(fac, t)).subs(t, z / (1 + z)))
        assert all(c >= 0 for p in der.as_numer_denom() for c in sp.Poly(p, z).all_coeffs())
    print("PASS three coupled field reads, sign polynomials and secular-free comparisons")

    mp.dps = 110
    for chi in map(mp.mpf, ["0.001", "-0.31", "0.1", "0.18", "0.5", "0.8", "0.99"]):
        ans = coefficients(chi)
        known = [ans[key] for key in ("C2", "C2", "C1", "C3")]
        assert ans["C1"] - ans["C2"] > ans["C2"] - ans["C3"] > 0
        assert abs(ans["distance"] - ans["ray"] - ans["distance - ray"]) < mp.mpf("1e-102")
        recon = reconstruct([v + mp.pi for v in known], (2, 2, -1, -3), chi)
        assert max(abs(a - b) for a, b in zip(known, recon)) < mp.mpf("1e-76")
    for key in ("C3", "C2", "ray", "distance"):
        print(
            key,
            mp.nstr(
                mp.findroot(
                    lambda chi: coefficients(chi)[key],
                    (mp.mpf(".13"), mp.mpf(".21"))
                    if key == "C3"
                    else (mp.mpf(".44"), mp.mpf(".52")),
                ),
                22,
            ),
        )
    print("PASS common-shift cancellation and inverse at 110 digits")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    check()
