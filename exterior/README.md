# The mixed quadrupole directly from the exterior

Hold an aligned weak quadrupole fixed and vary one $m=2$ probe. In nonrotating axes the independent logarithm at $r^{-3}$ is present for a gravitating, rotating black hole even if the probe is time independent. The calculation in [EQUATIONS.md](EQUATIONS.md) uses only the four-dimensional exterior equations, in the opposite metric signature to the Letter. The potentials $U,V$ have the same physical signs. The kinetic and horizon interpretation uses [the separate calculation](../horizon/README.md).

In the mass channel with no applied electric field use $I_{22}=-16 M^7\chi^2 C_{02}g_0g_2$. The coefficient of $\ln(r/R)$ in these units is
$$
 \partial_{\ln R}C_{02}=-\frac{16}{45}(1-q^2+3\chi^2)(1+q^2/4).
$$
This fixes a projected length slope. For the other independent spin-squared electric cubic see [the aligned control](aligned/README.md). For the finite geometric normalization and the contact convention see [matching](../matching/README.md).

## Reproduce

~~~sh
python -B exterior/verify.py
python -B exterior/verify.py --full
python -B exterior/aligned/verify.py --full
~~~

The first program evaluates the metric and Maxwell equations directly on the [field coefficients](data/bl_fields.json), checks the sectoral formula for 16 combinations of fields and degrees, and checks 36 homogeneous variations. With **--full** it also rebuilds the solutions in a new temporary directory. No background-dependent coefficients enter the matrix used to solve each new radial grade. Additional checks cover rotation, magnetic forcing, a change in a permanent moment, the reversed experiment and the axisymmetric anchor degrees three through six.

The [aligned calculation](aligned/PROOF.md) independently verifies the complementary zero-azimuth projection with a circular Killing reduction. The regular distorted Kerr solution gives an analytic check at zero charge.
