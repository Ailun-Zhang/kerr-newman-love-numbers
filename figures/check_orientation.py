"""Verify the plotted moments, input reference and winding in the main Letter."""

from pathlib import Path
import numpy as np
import csv
from fractions import Fraction
from mpmath import mp

import charge_map as charged
import spin_slices as vacuum
import orientation
from full import winding, radii, pure_gravity

if not __debug__:
    raise RuntimeError("Enable assertions.")
mp.dps = 65
ROOT = Path(__file__).resolve().parents[1]


def charge_check():
    """Use the direct four-dimensional seed projections as an independent reference."""
    errors = []
    with (ROOT / "flow/physical/kn_4d_points.csv").open(newline="") as fp:
        rows = list(csv.DictReader(fp))
    assert len(rows) == 36
    for row in rows:
        q, p = map(lambda h: float(Fraction(h)), (row["q"], row["rho2"]))
        s = float(charged.threshold(q, p))
        angle = float(charged.blind(q, p))
        errors.extend(
            [
                abs(s - float(row["s"])),
                abs(s * np.sqrt(1 - q * q) - float(row["chi"])),
                abs(np.sin(angle - np.arctan(float(row["rho3"])))),
            ]
        )
        for x in (0, 0.3, 0.9):
            observed = charged.response(q, p, x)

            def r(i, j, l):
                return float(Fraction(row[f"R{i}{j}_{l}"]))

            measured = np.array([[r(i, j, 0) + x * r(i, j, 1) for j in range(2)] for i in range(2)])
            # Angularly resolved decay logs have two different linear
            # propagation factors, with h_31/h_32 = -2/5.
            exact = np.array([[1, q], [q, 1]]) @ np.diag([1, -0.4]) @ measured
            amplitude = ((1 - q * q) * (1 - q * p)) ** 2
            errors.append(np.max(abs(exact - amplitude * observed)) / np.max(abs(exact)))
            chi = np.sqrt(x * (1 - q * q))
            physical = np.array(
                [
                    [float(v.real) for v in orientation.response(q, chi, p, *c)["k_res"]]
                    for c in ((1, 0), (0, 1))
                ]
            ).T
            scale = np.sum(physical * observed) / np.sum(observed**2)
            assert scale > 0
            errors.append(np.max(abs(physical - scale * observed)) / np.max(abs(physical)))
    q, p = charged.SAMPLE
    s = float(charged.threshold(q, p))
    a = charged.blind(q, p)
    matrix = charged.response(q, p, s * s)
    assert np.linalg.norm(matrix @ np.array([np.cos(a), np.sin(a)])) < 1.0e-12
    assert (
        np.linalg.det(charged.response(q, p, 0.17**2))
        * np.linalg.det(charged.response(q, p, 0.94**2))
        < 0
    )
    Q, P = np.meshgrid(np.linspace(-0.97, 0.97, 31), np.linspace(-1, 1, 31))
    errors.append(np.max(abs(charged.threshold(Q, P) - charged.threshold(-Q, -P))))
    errors.append(np.max(abs(np.sin(charged.blind(Q, P) + charged.blind(-Q, -P)))))
    assert max(errors) < 1.0e-11
    print(
        "PASS charge, 36 metric comparisons and electric/mass directions, largest scaled error",
        max(errors),
    )


def spin_check():
    psi = np.linspace(0, 2 * np.pi, 1441)
    for chi, shift, delta in ((vacuum.CHI_LO, 0, 120), (vacuum.CHI_HI, 2 * np.pi / 3, -120)):
        angles = vacuum.lobe_angle(psi, chi) + shift
        assert abs(np.degrees(angles[-1] - angles[0]) - delta) < 1e-10
        assert np.max(abs(vacuum.shape_coeff(psi, chi) * np.exp(3j * angles) - 1)) < 1.0e-12
        assert (
            np.max(
                abs(
                    vacuum.response(1e-6 * np.exp(-1j * psi), chi) / 1e-6
                    - vacuum.response_linear(psi, chi)
                )
            )
            < 1.0e-9
        )
    at = vacuum.shape_coeff(
        np.array([0, np.pi / 2, np.pi, 3 * np.pi / 2, 2 * np.pi]), vacuum.CHI_STAR
    )
    assert np.allclose(at, [0, -1j, 0, 1j, 0], rtol=0, atol=1.0e-14)
    # Every slice lies on a zero contour precisely when the real
    # or imaginary one-dimensional input has the indicated magnitude.
    total = 0
    for chi in np.linspace(0, 0.999, 28):
        c = mp.mpf(float(chi))
        lo, hi = radii(c)
        assert abs(float(hi) - vacuum.r_upper(chi)) < 1.0e-12
        assert abs(float(lo or 0) - vacuum.r_lower(chi)) < 1.0e-12
        p, b, k = vacuum.coeff_a(chi), vacuum.coeff_b(chi), vacuum.kappa(chi)
        for radius in [0.04, 0.22, 0.7, 1.65, 2.95, 3.4, 4.5, 5.9]:
            # Argument principle on w=exp(i arg z), after multiplication by w.
            roots = np.roots([k * radius**2, 0, (p + b) / 2, 0, (p - b) / 2])
            assert min(abs(abs(roots) - 1)) > 1.0e-8
            assert np.count_nonzero(abs(roots) < 1) - 1 == winding(c, mp.mpf(radius))
            f = vacuum.response(complex(radius * 0.6, radius * 0.8), chi)
            assert abs(complex(pure_gravity(c, mp.mpc(radius * 0.6, radius * 0.8))[0]) - f) < 1.0e-9
            total += 1
    print("PASS two marked turns, critical row and", total, "independent winding counts")


if __name__ == "__main__":
    spin_check()
    charge_check()
