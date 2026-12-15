"""Axisymmetric standing-wave crossing: verify the permanent spin redefinition."""

from axis import axial, q, u, f

for k, a in (("G", "G"), ("G", "E"), ("E", "E")):
    log = axial(2, k, a)
    r = log[-2]["g"]
    assert not (log[-2]["A"] - q * r / 2)
    assert not (log[-3]["g"] - 3 * u * r)
    assert not (log[-3]["A"] - 3 * u * q * r / 2)
    if k == a == "G":
        assert not (r - f.fmpq(512, 45) * u * (1 - q * q - 3 * u * u) * (1 + q * q / 4))
    print(k + a, "Only a permanent spin relabeling in the two induced quadrupoles.")
