# Two tidal responses on a Kerr hole that loses spin

A real, nonaxisymmetric tide exerts a torque even if the pattern is stationary. The pair of azimuths $2,-2$ therefore needs a time-dependent solution. This calculation retains the first secular change of the spin and all its derivatives at cubic order in the applied fields. It gives an explicit case where an isolated reversal disappears from a weighted sum.

## A real quadrupole

Start with [the quadrupole result](QUADRUPOLE.md). A real mass quadrupole symmetric under reflection through the spin equator supplies only $0,\pm2$. Its cubic response at $m=2$ has a particularly simple angular dependence. With $B=G_{22}$, $E_{ij}=\partial_i\partial_j U$ and $\mathcal Q=2\operatorname{tr}(E^2)+E_{ss}^2$, the in-phase growth and the spin-odd decay at fixed amplitude are
$
 \alpha_{22}^{\parallel}=-\frac89 M^4\chi^2 B\,\mathcal Q,\qquad
 \beta_{*,22}^{\rm odd}=-\frac{256i}{135}M^9\chi^3(1+3\chi^2)B\,\mathcal Q .
$
The response vanishes at zero spin. The asterisk indicates the subtraction of the evolving spin from the entire linear wave. The associated four-quadrupole interaction has nominal 11PN distance scaling. A test of an extra controlled amplitude change shows precisely where the fixed-amplitude assumption enters.

## A quadrupole and an octupole

Use $G=c=M=1$ and $0<|\chi|<1$. The applied mass multipoles have the monic angular normalization of the paper. The field is real, so both signs of the azimuth occur. The strengths of a quadrupole and an octupole are independently adjustable. Extract the term quadratic in the first and linear in the second, at degree and azimuth three. Hold the angular pattern and its amplitudes fixed in the same carried axes for all the experiments. The first-order axial quadrupole is normalized at fixed area and angular momentum. In nonrotating axes this convention requires the first-order angular shift $4aG_{20}/3$.

For a pattern with the **relative** Newtonian weights of one equatorial source at azimuth zero, in the order $20,22,31,33$, the coefficients are
$$
 c_{20}=-\frac34,\qquad c_{22}=\frac38,\qquad
 c_{31}=-\frac{15}{16},\qquad c_{33}=\frac5{16}.
$$
A companion of mass $m_c$ at separation $D$ would supply a common factor $m_c/D^3$ on the first two and $m_c/D^4$ on the last two. The weights here specify a held pattern, with no orbital motion. With the overall product removed, the real separated growing log and the spin-odd independent decay log in the calibrated frame are
$$
 \operatorname{Re}\alpha_{33}=-\frac{37}{8}\chi^2,\qquad
 \beta_{*,33}^{\rm odd}
   =-\frac{37i}{70}\chi^3(4+5\chi^2)(1+8\chi^2).
$$
With dimensions restored the two coefficients multiply $M^4 m_c^3/D^{10}$ and $M^{11}m_c^3/D^{10}$ respectively. Both sums recover the zero at zero spin. Neither sum has a second zero in the open subextremal interval. The frequency-dependent response, radiation, changes in the strength and orientation of an orbital tide, and the dynamics of the second body would be needed for a binary prediction. This computation does not assign a unique finite interaction to a secular solution.

[Angular purity](SHAPE.md) gives a sharp tolerance for an extra azimuth-three harmonic when the octupole can be turned independently. It distinguishes net retreat from a negative derivative at every orientation.

## Reproduction

Run from the repository root using its Python dependencies.

~~~sh
python -B flow/secular/verify.py
python -B flow/secular/verify.py --full --verbose
python -B flow/secular/auxiliary.py
python -B flow/secular/shape.py
~~~

The first command solves the quadrupole and octupole conjugate-pair problems from the four-dimensional metric. It also recomputes the Ricci tensor from the Riemann tensor after a change of slicing with symbolic coefficient. The second command includes orbit-space checks, the ordinary homogeneous data, the opposite azimuth and amplitude and phase variations. The optional third command checks the same angular calibration on an independent degree-four test. It takes a few minutes on one thread. The last command checks angular mixtures against numerical scans. In Wolfram Language load **Get["flow/secular/certify.wl"]** for the independent spin, weight and root checks. The expected result is **{"PASS",20,True}**.

* [quadrupole.py](quadrupole.py) supplies the two equally labelled quadrupoles, the exact aligned variations and the amplitude control.
* [secular.py](secular.py) infers the two coefficients of the evolving spin directly from the equations. It solves for the remaining metric in the tensor-harmonic gauge of [the four-dimensional calculation](../physical/kerr_metric.py).
* [timed.py](timed.py) differentiates the explicit metric, with separate arrays for ordinary, logarithmic and time-linear terms. This check uses a different formula for curvature and keeps the full time dependence.
* [orbit_pair.py](orbit_pair.py) computes the growing coefficient of both zero-azimuth products from the orbit equations. Its independent circular-sector test locates the spin log in the pair.
* [freedom.py](freedom.py) computes the effect of each of the free second-order columns on the two final log coefficients.
* [verify.py](verify.py) also evaluates the four-product sum with the other terms taken from the two [$m\ne0$ pair tests](../low_mass/README.md) and the aligned quadrupole calculation. See [the derivation](CALCULATION.md) for the subtractions, scope and other controls.
