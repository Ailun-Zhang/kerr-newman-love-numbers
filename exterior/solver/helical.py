"""Local frequency derivative by a helical pullback of the exact KN background.

This tests the *full prescribed* first-frequency driver instead of a field
selected by only its leading rigid rotation coefficient. The linear and
mixed solves use the adjacent geometry module. No charged separation, horizon condition,
or analytic continuation enters. Run from any directory with python -B.
"""

from pathlib import Path
import sys

sys.dont_write_bytecode = True
import magnetic as bl

assert bl.spin.p == bl.U and bl.charge.p == bl.Q
u, q = bl.u, bl.q
# phi_old = phi + Omega t; w_old=w-Ohat t and Omega=i Ohat.
# All Cartesian radial degrees use the source code convention in bl.py.
# Differentiate at Ohat=0 with grade 1. Take every background component.
h, A = bl.empty()
h[0][0] = -2 * bl.g[0][3]
h[0][3] = h[3][0] = -bl.g[3][3]
A[0] = -bl.A[3]
rot = h, A
res = bl.eq(rot, 1, 0)
assert not any(x for row in res[0] for x in row) and not any(res[1])
print("Exact helical frame driver: 10 Einstein and 4 Maxwell equations PASS")
# Expected coefficient in *potentials*, not h_tt, A_t.
# m=2, omega=2i Ohat, M=1, p=i a m=2u.
common = bl.f.fmpq(-128, 15) * u * (1 - q * q - 3 * u * u)
matrix = {"G": (1 + q * q / 4, 5 * q / 4), "E": (-5 * q / 4, -q * q - bl.f.fmpq(1, 4))}


def test(tag, extra=None):
    probe, rec, _ = bl.solve_fields(2, 2, spec=tag, add_free=extra)
    lg = bl.mixed_b(rot, probe)
    vals = -lg.get("g", bl.zero), -2 * lg.get("A", bl.zero)
    rem = [(v - common * el).norm() for v, el in zip(vals, matrix[tag])]
    print("probe", tag, "extra", extra, "residual", rem, flush=True)
    assert not any(rem)
    return [(k, name) for k, t in rec.items() for name in t[0]]


free = test("G")
assert test("E") == free
for k, name in free:
    if k >= -4:
        test("G", {k: name})
    else:
        print("probe", k, name, "cannot feed the log since k + 1 < -3")
print("First-frequency law and independence of the relevant decaying data PASS")
