# Horizon normalization of stationary axisymmetric tides

For a regular first-order axisymmetric anchor the [horizon calculation](HORIZON.md) gives two angular derivatives. Their primitives vanish at both poles for every allowed degree. The gravitational one gives zero Komar angular-momentum variation, and the Maxwell one gives zero net electric charge on the neutral seed. The proof keeps the two helicities separate.

The real, equatorially symmetric family has electric modes at even degree and magnetic modes at odd degree. The area, surface gravity, angular velocity and conserved charges are fixed in the reconstruction chart. Reflection and the pole gauge then fix the horizon data after charging to Kerr-Newman. The physical, clock-calibrated shift of angular velocity in nonrotating axes equals the rigid rotation removed from the chart. The [frame calculation](FRAME.md) gives that rotation for a prescribed set of applied solid harmonics.

## Verify from the repository root

For the Python check use Python 3.12 and SymPy 1.14.0, with assertions enabled.

~~~sh
python -B axis/verify.py
~~~

The check uses the coordinate metric perturbation and Maxwell potential, verifies both horizon primitives symbolically, tests the reflection rule and the polar conditions for degrees 1 through 14, and checks the boost normalization. Its last line is **Charged endpoint normalization PASS**.

The independent Wolfram Language check uses only built-in functions.

~~~wolfram
Get[FileNameJoin[{Directory[], "axis", "check.wl"}]]
~~~

The expected result is **{"PASS", 63, 14, 192}**. The [first calculation](arbitrary.wl) includes the variation of the raised Komar density, inverse metric and volume as well as the complete horizon jet and null-frame conversion. The [second](endpoints.wl) checks the charge and boost algebra, the magnetic dipole normalization and explicit Legendre identities for degrees 1 through 16. The proof of arbitrary degree uses the angular differential equation. The finite lists of examples are cross-checks.

## Related calculations

- [Stationary fields and helicity conventions](../quadratic/general/PROOF.md) defines the fields used here. The two horizon derivatives above differ from the radial-pole primitives of the cubic action.
- [Orbit projectors and flux](../bridge/README.md) relates the linear radiative fields to the metric and Maxwell variables.
- [Signed reflection](../reflection/README.md) addresses the reflection of complete stationary Kerr modes. The equatorial reflection used to fix constants here is a spatial reflection on the single physical exterior.
- [Charging conventions](../quadratic/charging/CONVENTIONS.md) fixes the sign of the electric potential and the normalization of the stationary transformation.

The calculations apply to the specified regular family at first order about a subextremal background. Independently added charges, strings, an uncalibrated clock, or a globally stationary nonaxisymmetric absorbing state are outside this statement.
