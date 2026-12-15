# Two distinct zero-azimuth pairs on Kerr

Run from the repository root with assertions enabled.

~~~sh
python -B flow/physical/zero_checks.py
python -B flow/physical/zero_checks.py --full
~~~

In a fresh Wolfram kernel use

~~~wolfram
Get["flow/physical/komar.wl"]
~~~

The standard run checks the obstruction to a stationary solution of the opposite-azimuth pair. The full run also computes the aligned contribution through the decay power and varies the data. The Wolfram calculation returns nine exact checks, including the angular-momentum calibration.

## A stationary aligned pair

Use the [quadrupole distortion](../../exterior/aligned/PROOF.md) of [Shoom, Eqs. (1)–(19), (27)–(38)](https://arxiv.org/html/1501.06579v1). Set $M=1$, $u=i\chi$, $d^2=1+u^2$, $v=r-1$, $\Delta=v^2-d^2$, $S=1-y^2$. Hold the rod parameter $d$ and the rotation parameter $a/(1+d)$ fixed. In the exact solution choose $a_2=-a_0=-2d^2G_{20}/3$ and all higher Weyl moments zero. The vanishing even sum fixes the clock. The horizon has its Kerr values of area, angular momentum, surface gravity and angular velocity in the carried coordinates. The angular velocity relative to inertial axes shifts by $4aG_{20}/3$ at first order. See the independent [horizon checks](../../exterior/aligned/checks.wl).

[shoom.py](shoom.py) takes two derivatives of the exact metric before expanding in inverse radius. To see why only polynomials in $u$ are needed, put $H=-2G_{20}/3$, $L=2HdvS$, $T=2H\Delta y$. Removing $2e^L/(1+d)$ from the soliton combinations replaces $1+fh$, $1-fh$, $f-h$, $f+h$ of the reference solution by
$$
 d\cosh L-\sinh L,\quad \cosh L-d\sinh L,\quad
 a\cosh T,\quad a\sinh T.
$$
The metric involves $(d\cosh L-\sinh L)/d$. In the meridional part the factor $e^{2L}$ cancels the term linear in the distortion in $e^{2V}$. Each jet coefficient thus involves $d$ only through $d^2$. The program expands in $Hr^2$ and multiplies its second coefficient by $8/9$ for two labelled derivatives in $G_{20}$. All components are checked against the vacuum field equations in the same convention as [the other metric probes](LOW.md).

The product $G_{20}^2G_{33}$ has monomial growth
$$
 \alpha_{33}=\frac{1568-6032\chi^2}{1485},\qquad
 \beta_{33}=-2K_{33}\alpha_{33}.
$$
Here $K_{33}=-8u(1-8u^2)(1-5u^2/4)/35$. The program determines both log coefficients independently through relative power 11. Substituting the first derivative of the distorted solution for the axial Hertz wave in $G_{20}G_{22}G_{31}$ also gives the same two coefficients.

An ordinary change of mass, spin or time normalization at the pair level adds no log when combined with a $33$ probe. The same is true of the aligned homogeneous fields of degrees two, three and four with the parity of this pair. Their products are governed by the quadratic cancellation. The program checks both radial branches on the annulus. A pure decay added there tests the freedom in choosing a particular solution and need not be regular at the horizon. The two coordinate shifts $\ln(r/R)\partial_t$ and $\lambda\ln(r/R)\partial_{i\phi}$ act differently. The first adds no log, while the second adds $3\lambda$ to the growth and leaves the independent decay unchanged. For a real azimuthal shift $\lambda$ is imaginary. A separate rigid rotation with coefficient $\lambda_{\rm rot}=i\delta\Omega$ changes the decay by $-12\lambda_{\rm rot}K_{33}$, which is real. It changes the angular velocity of the prescribed apparatus.

## An opposite pair with a torque

In a real quadrupole the product $G_{22}G_{2,-2}$ carries angular momentum through the horizon. In the internal $+---$ signature with $w=i\phi$, descend the metric at zero azimuth. At Cartesian power $k=-1$ the stationary equations require an extra $rw$ component of the Ricci tensor
$$
 3\dot u \frac{S}{r^2},\qquad
 \dot u=-\frac{512}{45}u(1-3u^2)
$$
per unit product. All residuals vanish at that power after adding the time commutator of the linearized Ricci operator acting on $\dot u\,\partial_u g_{\rm Kerr}$. The coefficient three follows already from a linear shift $h_{tw}=-2\dot u tS/r$. The spatial symmetric derivative of the shift has $rw$ component $(4+2)\dot u S/(2r^2)$. The script solves for the missing row before testing this value. With the average of the two linear horizon prescriptions it vanishes. With the past prescription it reverses sign.

The rate is $4\mu_{22} K_{22}$ in these units, with $\mu_{22}=8/3$ and $K_{22}=-(16/15)u(1-3u^2)$. For $G_{22}=3\mathcal E/8$ this gives
$$
 \dot J=-\frac85 M^5\mathcal E^2\chi(1+3\chi^2).
$$
It agrees with [Poisson, Eq. (244)](https://arxiv.org/html/gr-qc/0407050), using $(E_1,E_2,E_3)=(6,1,1)\mathcal E^2$ and zero magnetic tide. At this order the applied pattern supplies no energy at zero frequency. A pattern speed of order $\mathcal E$ affects the energy balance at higher order. Thus the spin drift uses fixed mass. The area changes according to the first law. Only the strictly aligned family above was compared at fixed area and fixed $J$.

The formal $G_{22}G_{2,-2}G_{33}$ growth, reached before the pair obstruction, is
$$
 \alpha_{33}=\frac{896+155072u^2}{1485}-\frac{512}{315}u^3+3\lambda.
$$
The free $k=0$ axial shift of the radial spheres is $\lambda$. A change of the rigid rotation or the normalization of time leaves this expression unchanged. The four contributions to the real growth for equatorial $P_2$ and $P_3$ shapes have weights
$$
 (G_{22},G_{20},G_{3,-1},G_{33})=(3/8,-3/4,-15/16,5/16)
$$
per unit amplitude of each tide. Their sum is $37u^2/8$ in the real part. This check concerns the upper radial powers. The stationary algorithm stops at the torque row on the opposite pair. A prediction for the decay in this case requires the secular completion of both the pair and the probe.

## Calibrating that completion

Use signature $-+++$ in this paragraph and orientation $dt\wedge dr\wedge d\theta\wedge d\phi>0$. Extend the background axial vector $\varphi=\partial_\phi$ and the buffer spheres in a common power frame. Define
$$
 J_r=\frac{1}{16\pi}\int_{S_r} *d\varphi^\flat .
$$
For the Kerr background with $\Sigma=r^2+a^2y^2$,
$$
 \Sigma(d\varphi^\flat)^{tr}
 =6MaS+\partial_y\left(\frac{2Ma^3 y S^2}{\Sigma}\right).
$$
The boundary term vanishes at both poles. Integrating the right side over $-1\leq y\leq1$ with measure $dy/8$ gives $Ma$ at every radius. The full tide has no assumed axial symmetry. Only the logarithmic coefficient of this calibrated integral will be used. No claim of a conserved Komar charge on the perturbed spacetime is required.

Suppose the pair contains $(t+2M\ln(r/R))\dot J\,\partial_J g_{\rm Kerr}$ in Boyer–Lindquist time, and its other terms are ordinary powers. The coefficient of the clock is set by the secular field equations. [komar.wl](komar.wl) checks how it enters the measurement. Products of lower fields have no logs. Differentiating the clock introduces only ordinary powers. The coefficient of $\ln(r/R)$ in $J_r$ is consequently $2M\dot J$. At $t'=t+\kappa\ln(r/R)$ the result is $(2M-\kappa)\dot J$, where $\kappa$ here denotes a clock shift of dimension length. The $tr$ component of the raised two-form is unchanged by this coordinate transformation.

Subtract $[\ln(r/R)]J_r$ times $\partial_J h_{33}^{\rm F}$ from the cubic logarithmic metric at fixed mass and applied amplitude, before extracting an independent decay. The change of clock then cancels. The derivative acts on the full first-order probe. In the Boyer–Lindquist pullback of the Hertz solution the raw coefficient $D_{\rm raw}=[r^{-4}Y_{33}]\delta U^{\rm F}$ satisfies
$$
 D_{\rm raw}-K_{33}
 =\frac{399u^6}{2288}+\frac{25u^5}{88}+\frac{263u^4}{660}
   +\frac{u^3}{10}-\frac45u^2 .
$$
Even its odd part contains terms beyond the independent response. Subtracting a derivative of $K_{33}$ alone from the raw component would therefore fail.

This prescription compares external patterns held fixed in the carried axes. If the octupole amplitude itself acquires a slow linear drift $\dot Z$, a second commutator test gives $4M\dot Z K_{33}$ in the independent decay logarithm. It can affect its imaginary part. A real tidal source with time-dependent amplitudes needs its own matching and evolution.
