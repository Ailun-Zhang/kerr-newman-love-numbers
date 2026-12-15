# Positive masses for a real quadrupole and a rotating octupolar orientation

Take a weak, externally supported set of point sources. These are Newtonian boundary data for a local tide. Each orientation is a separate stationary experiment. The construction does not describe freely orbiting bodies or an exact static multiple-black-hole solution. A common redshift is removed by the local clock choice. The required translating and rotating frame is fixed below.

Let \(D\gg M\) be the external length, \(m>0\) the external mass unit and \(m/D\ll1\). The hole has mass \(M\), signed spin length \(a\) and spin axis \(+\hat z\). Write \({\bf n}_\alpha=(\cos\alpha,\sin\alpha,0)\). The potential of masses \(m_j\) at \(D_j{\bf n}_j\) is the sum of \(m_j/|D_j{\bf n}_j-{\bf X}|\). Through rank three its derivatives at the origin are
\[
 \begin{aligned}
 U(0)&=\sum_j\frac{m_j}{D_j},&
 g_i&=\sum_j\frac{m_j n_{j,i}}{D_j^2},\\
 E_{ik}&=\sum_j\frac{m_j}{D_j^3}(3n_{j,i} n_{j,k}-\delta_{ik}),\\
 O_{ikl}&=\sum_j\frac{3m_j}{D_j^4}
   (5n_{j,i}n_{j,k}n_{j,l}-3n_{j,(i}\delta_{kl)}).
 \end{aligned}
\]
Use \(U_2=E_{ij}X_iX_j/2\), \(U_3=O_{ijk}X_iX_jX_k/6\), and the solid harmonics
\(\mathcal Y_{20}=Z_c^2-|{\bf X}|^2/3\), \(\mathcal Y_{22}=(X+iY)^2\),
\(\mathcal Y_{31}=(X+iY)(Z_c^2-|{\bf X}|^2/5)\).
Here \(Z_c\) is the Cartesian height. The coefficients of the first two harmonics are \(g_{20}=3E_{zz}/4\), \(g_{22}=(E_{xx}-E_{yy}-2iE_{xy})/8\). Write \(Z\) for the coefficient of \(\mathcal Y_{31}\), with its conjugate multiplying \(\mathcal Y_{3,-1}\).

## Four common sources

Place a mass \(m\) at each of the two equatorial directions \(\alpha\pm\pi/6\) at radius \(D\). Place \(4m\) at each antipodal direction at radius \(2D\). The ordinary force vanishes because each opposed pair has equal \(m_j/D_j^2\). More importantly, at either radius the two contributions to every azimuth-three multipole sum to zero, by \(\cos(3\pi/6)=0\). Adding equal antipodal pairs on the equator or at the poles preserves this property. Thus the cancellation of directly applied azimuth three holds at every multipole degree in the Newtonian expansion.

The four sources give
\[
 Z=-\frac{45\sqrt3\,m}{64D^4} e^{-i\alpha},\qquad
 U_3=-\frac{45\sqrt3\,m}{32D^4}
  ({\bf n}_\alpha\cdot{\bf X})(Z_c^2-|{\bf X}|^2/5).
\]
No other degree-three harmonic is present. An equal antipodal pair leaves \(U_3\) unchanged.

## Six-mass examples

Set \(\alpha=0\) and add the pair in the first column, at radius \(D\). In the table the mass quoted is **per source**, and the two quadrupole coefficients are in units \(m/D^3\).

| Added pair | \(g_{20}\) | \(g_{22}\) | \(g_{20}/g_{22}\) | Critical \(\chi^2\) for real \(Z\) |
|---|---:|---:|---:|---:|
| \(3m/2\) at each of \(\pm\hat x\) | \(-9/2\) | \(27/16\) | \(-8/3\) | \(10/13\) |
| \(3m/8\) at each of \(\pm\hat z\) | \(-9/8\) | \(9/16\) | \(-2\) | \(56/179\) |
| \(3m/4\) at each of \(\pm\hat z\) | 0 | \(9/16\) | 0 | \(14/443\) |

For the second row \(E=(3m/2D^3)\operatorname{diag}(2,-1,-1)\). It has precisely the angular shape of an equatorial point companion. The last row has no axial quadrupole. The roots use the real part of the prescribed mixed-response map in the paper,
\(14-443\chi^2-3(g_{20}/g_{22})(7+44\chi^2)\).
These numbers refer to the selected quadratic-in-\(E\), linear-in-\(O\) resonance. Higher incident multipoles and the ordinary finite response require their own accounting.

## Eight sources for a continuous scan

Rotating the entire six-mass configuration would also rotate its quadrupole. To hold that quadrupole fixed, rotate only the four common sources and introduce two adjustable antipodal pairs. Define
\[
 2-e^{-2i\alpha}=\mathcal R e^{-2i\psi},
 \qquad \mathcal R=\sqrt{1+8\sin^2\alpha}.
\]
The two new pairs lie at radius \(D/\sqrt{\mathcal R}\).

* At \(\pm{\bf n}_\psi\) place \(3m/(4\sqrt{\mathcal R})\) each.
* At \(\pm\hat z\) place \(3m/(8\sqrt{\mathcal R})\) each.

All eight masses remain positive, and the shortest distance is at least \(D/\sqrt3\). The constant of the potential, its ordinary gradient, and its complete quadrupole tensor are exactly independent of \(\alpha\),
\[
 U(0)=\frac{33m}{4D},\qquad
 {\bf g}=0,\qquad E=\frac{3m}{D^3}\operatorname{diag}(2,-1,-1).
\]
The octupole keeps the magnitude found above, with \(Z\propto e^{-i\alpha}\). A sweep of increasing coefficient phase uses decreasing \(\alpha\).

For a short check, in units \(m/D^3\) the equatorial weight at azimuth two is
\[
 \frac32 e^{-2i\alpha}+\frac32\mathcal R e^{-2i\psi}=3.
\]
The added polar pair cancels the axial quadrupole of the added equatorial pair. The result is \(g_{20}=-9/4\), \(g_{22}=9/8\). To keep the six-source quadrupole's absolute strength instead, reduce the common mass unit of the eight-source family by a factor of two. The eight-source construction keeps the displayed low moments fixed throughout its own scan. Other higher multipoles can change with the orientation. One should either select the stated multilinear coefficient or control the large-\(D\) expansion.

## Support and signs

The vanishing ordinary force does not remove the frame acceleration of a spinning primary. For a neutral hole with a mass tide only, let
\({\bf A}+i{\boldsymbol\Omega}=\nabla U|_{{\bf X}=ia\hat z}\),
using the analytic continuation from \(a=0\). The leading force for all three scans is zero at the origin, so the applied constant and linear potential require no extra subtraction in this formula. The real component is
\[
 {\bf A}
 =\frac{\sqrt3\,m}{D^2}\left[
   (1-a^2/D^2)^{-3/2}
  -(1-a^2/(4D^2))^{-3/2}\right]{\bf n}_\alpha
 =\frac{9\sqrt3\,ma^2}{8D^4}{\bf n}_\alpha+O(ma^4/D^6).
\]
Both added pairs give zero real acceleration. In the carried frame the inertial potential is \(-{\bf A}\cdot{\bf X}\). Its azimuth-one coefficient is \(+4a^2 Z/5\) to octupole order. Indeed the gradient of the incident octupole at the complex pole has coefficient \(-4a^2 Z/5\). This verifies the compensating sign with both signed harmonics included.

The imaginary part to quadrupole order is \(a E\hat z\). For the eight-mass family this gives \(\Omega_z=-3am/D^3+O(ma^3/D^5)\). For the six-mass uniaxial configuration it is \(-3am/(2D^3)+O(ma^3/D^5)\). This is the rate relative to nonrotating local axes. Higher incident multipoles give further terms if one implements the full point-source potential. At fixed amplitude the exact leading rotation stays constant throughout the eight-source scan, while the full higher-order correction may vary. These rotating and accelerating axes belong to the supported experiment.

## Checks

[sources.wl](sources.wl) evaluates the STF derivatives, differentiates the six-source potentials directly through degree three, verifies the scan for arbitrary angle by polynomial identities, and checks the frame signs. In Wolfram Language run

~~~wl
Get["sources.wl"]
~~~

The expected result is {"PASS", 41}. [real_sources.py](real_sources.py) independently evaluates 34 configurations at 70 digits with mpmath. It checks the STF tensors, complete cubic polynomial at sample positions, azimuth-three coefficients through degree eleven and the translated-force formula. Run

~~~text
python -B real_sources.py
python -B real_sources.py --angle 0.6
~~~

The second command prints the eight masses, radii and directions for one orientation in radians.

