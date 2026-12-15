# Three stationary modes with arbitrary azimuth

Each allowed gravitational or electromagnetic mode carries its own angular degree and signed azimuth. The only azimuthal constraint is $m_1+m_2+m_3=0$. No leg is required to be axisymmetric. The result is an exact cancellation of the integrated $r^{-1}$ coefficient of the on-shell cubic density.

[The proof](PROOF.md) gives two factored primitives. Each is a sum of three separable products. The gravity vertex has one pole of order six in a suitable representative, and the Maxwell vertex has one pole of order three. The primitives are evaluated at these complex radial poles. No pole lies on the physical exterior.

## Reproduce the identities

With Python 3.12 and python-flint 0.9.0, run from the repository root

~~~sh
python quadratic/general/check.py
python quadratic/general/check.py --full
~~~

The first command reads the [two tensor numerators](data/vertices.json), takes the radial residues and differentiates the factored primitives. The second reconstructs the original tensor contractions from the metric and the Maxwell potential, checks both signs, compares two Einstein vertices, and repeats the derivative test. Both commands leave the supplied data unchanged.

The expected final line is **PASS 128 polynomial identities and 224 endpoint checks.** Each vertex contributes 64 polynomial identities and 112 endpoint divisibilities. The calculation uses exact rational coefficients. No values of the angular eigenvalues or spin are chosen to verify those identities.

A full run can save the regenerated table in a new directory.

~~~sh
python quadratic/general/check.py --full --output rebuilt-general
~~~

## Follow the calculation

| Operation | Source |
|---|---|
| Ingoing metric, null frame and connection | [null_frame.py](null_frame.py) and [jets.py](jets.py) |
| Bilinear Ricci tensor and divergence identity | [gravity.py](gravity.py) |
| Independent two-by-two contraction of the same component | [null_blocks.py](null_blocks.py) |
| Maxwell potentials and mixed trilinear density | [maxwell.py](maxwell.py) |
| Opposite signs and the physical Maxwell dipoles | [signed_legs.py](signed_legs.py) |
| Angular primitive, radial derivative reduction and both endpoints | [primitives.py](primitives.py) |

The two records in **vertices.json** are called **gravity** and **maxwell**. The **powers** field lists the exponents of $r-uy,r+uy,\sqrt{1-y^2}$. The remaining **terms** store a sparse polynomial as pairs of an exponent vector and a rational number. The vector order is
$$
 r,\ u,\ y,\ \lambda_1,\ \lambda_2,\ \lambda_3,\ m_1,\ m_2,\ A_1,\ A_2,\ A_3,\ B_1,\ B_2,\ B_3.
$$
The formal exponent of $A_i$ selects the order of the radial derivative on leg $i$. The exponent of $B_i$ selects either $H_i$ or $J_i$. The gravity record stores the bilinear Ricci component before multiplication by the third field. The Maxwell record stores the complete three-field density. No tabulated primitive is required.

[Physical interpretation](SELECTION.md) distinguishes the stationary cancellation from a log in fixed inertial axes and from finite matching. For the earlier specialization with an axisymmetric quadrupole see [the direct pole calculation](../residues/DIRECT.md).
