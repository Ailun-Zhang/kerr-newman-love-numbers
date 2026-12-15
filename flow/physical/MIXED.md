# Two Kerr–Newman probes in the four-dimensional fields

Run these commands from the repository root with assertions enabled.

~~~sh
python -B flow/physical/mixed33.py
python -B flow/physical/mixed33.py --full
python -B flow/physical/mixed33.py --points
~~~

The first command compares all 28 output coefficients in [kn_4d_rows.json](kn_4d_rows.json) with the independent [neutral construction](../orientation/kn_rows.json). The full run solves the charged Einstein–Maxwell equations again, verifies four controls and regenerates the 36 numerical points in memory. The last command writes those points to standard output. To check the rank theorem directly from the charged metric table, evaluate the following in a fresh Wolfram kernel.

~~~wolfram
Get["flow/physical/metric_rank.wl"]
~~~

The returned "Pass" entry is true. The test uses the two real response blocks on the full square in charge and neutral electric-to-mass ratio. The five minimal Bernstein coefficients are $25829440,48229500,12920096,413281352,2378425500$.

## Input conventions

Write $G_{\ell m},V_{\ell m}$ for monic mass and electric tides and use $M=1$, $u=ia/M$, $q=Q/M$, $b^2=1-q^2>0$, $S=1-y^2$ with $y=\cos\theta$. The spin fraction in the polynomial tests is $x=-u^2/b^2$. Other modules may use $u$ for the spin in units of $b$. The signature of [geom.py](geom.py) is $+---$, the time component is $g_{tt}=1-2U$ and the electric potential is $V=-A_t$. The azimuthal coordinate is $i\phi$.

A is the product of two $22$ tides with $3,-1$. B uses $20,22,31$. Each slot is allowed to be a mass or electric tide independently. The six A and eight B monomials each have two components. The solver uses three distinct labels, then divides by $2!$ for two identical $22$ inputs. For the $3,-1$ leg we reflect both time and azimuth and reverse the Maxwell potential. The Fourier factor in the code removes $S^{m/2}$ with signed $m$, hence the extra $S$ in that reflection. All reflected field equations are checked.

[mixed33_fields.py](mixed33_fields.py) solves directly on Kerr–Newman with $q,u$ indeterminate. It inserts no neutral fields. At axial degree one the $tA$ and vector-potential coefficients are $i\delta\Omega_*$ and $-iB_0/2$, where $B_0$ is the externally imposed uniform magnetic field. Set $B_0=0$ and use
$$
 i\delta\Omega_*=\frac43 u(G_{20}-q V_{20}).
$$
This is the comparison stationary in the carried axes. The measured spin and clock are calibrated as in the supplement. On a $31$ leg with no imposed electric dipole the raw coefficient of the electric $11$ at power one is $4u^2V_{31}/25$, the oblate-coordinate correction. The force compatibility row independently fixes the corresponding mass coefficient
$$
 \frac{4u^2}{25}G_{31}-\frac{4u^2}{5}(G_{31}-qV_{31}).
$$
Both the force row and the row fixing the absence of a logarithmic translation are solved on this leg. A polar pair of weight one needs the force row at power zero. Its translation at power $-1$ and the corresponding compatibility at $-2$ lie below the powers needed for the cubic growth. There is no axial tilt on that pair.

## Projection and independent check

All ten Einstein equations and four Maxwell equations are imposed through relative radial degree five, including the ordinary derivatives of every log. The targeted growth is reached at degree four. The extra degree tests the force constraint. Let $g_\ell,e_\ell$ denote the raw logarithmic free coefficients at each power. The sectoral projections of degree three, multiplied by $b$, are
$$
 \begin{aligned}
 \mathcal G &= g_3-q e_3+\tfrac u2(g_4-q e_4)+\tfrac{16u^2}{81}(g_5-qe_5),\\
 \mathcal V &= e_3-q g_3+\tfrac u4(e_4-q g_4)+\tfrac{4u^2}{81}(e_5-qg_5).
 \end{aligned}
$$
These are changes of output basis applied after the metric solve. The JSON entries **g** and **e** are $\mathcal G,\mathcal V$ and **raw** contains the individual pairs at powers three to five. Each polynomial is a list of triples [power of $u$, power of $q$, exact rational coefficient]. The [comparison](mixed33.py) uses $b^2$ times the neutral growth with each incident pair multiplied by $\left(\begin{smallmatrix}1&-q\\-q&1\end{smallmatrix}\right)$, spin squared $x$, and the two compensating dipoles retained. No formula for a decay or a finite coefficient is applied to create these data.

The full run changes free monopole and dipole decays on the $20$ and $31$ legs. All 28 projections are unchanged. Two additional runs alter physical dipoles so that one of the compensating neutral dipoles vanishes. To keep polynomials, the corresponding physical leg is multiplied by $b^2$ and this factor is divided out after measurement. Omitting the electric compensation D is equivalent to imposing a physical $11$ coefficient $-4qu^2(G_{31}-qV_{31})/(5b^2)$. Omitting the magnetic compensation W is equivalent to imposing $iB_0=-4qu(G_{20}-qV_{20})/(3b^2)$. The angular velocity is adjusted to the changed magnetic field.

For the common neutral electric-to-mass ratio $w$ and in the normalization of the reduced growth polynomials, omitting D changes A by twice the change of B. It cancels from A minus twice B. Omitting W changes B by $(0,-165xq(14w^2-37))$. The last control sets the rigid rotation to zero with the physical magnetic field still zero. This changes the prescribed experiment. These tests are local to the retained powers of the fields.

## Reading the points

[kn_4d_points.csv](kn_4d_points.csv) uses physical quadrupole ratios $\rho_2=0,1/2,-1/2$ and twelve nonnegative charges each. The columns $q,\rho_2$ and matrix entries are rational strings. Parse them with Python's Fraction. The entries R and I multiply real and imaginary physical octupole amplitudes, respectively, with $G_{22}=1$, $G_{20}=-2$, $V_{2m}=\rho_2 G_{2m}$. They give the output coordinates $\mathcal G,\mathcal V$ above. Columns R01_1 and I10_0, for example, give the coefficient of $x$ in row 0, column 1 of R and the constant in row 1, column 0 of I. The determinant columns have powers zero through two. The code solves for the interior root of $\det R$ and checks its null vector exactly before printing $s^2$, $s$, $\chi$ and $\rho_3=Z_e/Z_g$ to 27 digits. The octupole column is free. Its ratio can exceed one and is a projective coordinate.
