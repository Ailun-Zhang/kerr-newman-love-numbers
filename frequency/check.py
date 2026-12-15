"""Check the stored all-rational current certificate and the change of source chart.
Uses only the standard library. Use regenerate.py to repeat the Einstein solves.
"""
from fractions import Fraction as F
import json
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

HERE = Path(__file__).resolve().parent
LAG = F(32, 45)
ALPHA = F(75, 16)
GRID = [(x, 1, q) for x in range(7) for q in range(1, 8-x)]
HOLD = [(1, -2, 1), (-2, 3, -1), (0, 5, -3), (-5, 2, 7), (4, 2, -1), (1, 1, -2)]


def data():
    with (HERE / "grid.json").open(encoding="utf-8") as stream:
        obj = json.load(stream)
    return {tuple(map(int, key.split(","))): tuple(map(F, row)) for key, row in obj.items()}


def expected(x, p, q):
    """Returns W0, W1, raw W2, two mixed incident amplitudes and calibrated W2."""
    x, p, q = map(F, (x, p, q))
    assert p and q
    a, b, c = p-x/4, q-x/4, -p-q+x/2
    gf = 263*x/105 + 40*(p+q)/7
    gr = -526*x/105 - 160*q/7
    odd = F(512, 315) * (104*p + 208*q - 134*x + 7*x*x/p + 14*x*x/q - 28*x*p/q)
    even = -F(4096, 27) * a * (b-c)
    raw = even + F(512, 45) * (-4*gf*c + gr*b)
    return F(0), odd, raw, gf, gr, even


def check_chart(x, p, q, row):
    """The canonical shear moves a coordinate coefficient and preserves the form."""
    x, p, q = map(F, (x, p, q))
    a, b, c = p-x/4, q-x/4, -p-q+x/2
    assert a+b+c == 0
    _, _, raw, gf, gr, even = row
    assert raw - F(512, 45)*(-4*gf*c + gr*b) == even
    omega = even/8
    assert omega == 4*(-F(128, 27))*a*(b-c)
    for alpha in (F(0), F(1), F(-5, 7), ALPHA):
        # The two products of imaginary factors give the signs below.
        affine = 8*alpha*LAG**2*(b*b-c*c)
        delta_ab = alpha*LAG**2*(a*a+b*b+3*a*b)
        delta_ar = alpha*LAG**2*(a*a+c*c+3*a*c)
        omega_new = omega + 4*(delta_ab-delta_ar)
        assert omega_new + affine == omega
        assert 8*omega_new == even + 64*alpha*LAG**2*a*(b-c)
        if alpha == ALPHA:
            assert omega_new == 0


def main():
    rows = data()
    # p=1 bilinear-frequency section. Total degree <=6 after clearing p q^3.
    assert len(GRID) == 28 and len(HOLD) == 6
    assert set(rows) == set(GRID + HOLD)
    for i in range(7):
        assert len({q for x, _, q in GRID if x == i}) == 7-i
    for ray, row in rows.items():
        assert row == expected(*ray), (ray, row, expected(*ray))
        check_chart(*ray, row)
    assert -300*LAG**2 == -F(4096, 27)
    assert -ALPHA*LAG**2 == -F(64, 27)
    print("PASS 28 exact certificate evaluations and 6 signed-frequency checks")
    print("PASS W2 = -(4096/27) d_A (d_B-d_R) for the stored source chart")
    print("PASS chart alpha = 75/16 removes the reported even skew")
    print("PASS the pulled-back two-form on fixed physical tangents is unchanged")


if __name__ == "__main__":
    main()
