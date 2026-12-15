# Two distinct clocks in an equatorial circular orbit

## Orbital and compensated drives

Set \(G=c=1\). Let a neutral primary \(M\) with spin length \(a=M\chi\) move on a weak-field circular orbit with a nonspinning companion \(m\). The spin is signed along the orbital normal. Define \(T=M+m\), \(X=M/T\), \(Y=m/T\), \(v=(T\Omega)^{1/3}\), \(w=M\Omega=Xv^3\). The positive angular velocity \(\Omega\) refers to asymptotic time. We keep \(0<X<1\) fixed in the PN expansion.

Use \(E=\epsilon(3nn^T-1)\), \(\epsilon=m/r^3\), with \(n\) pointing towards the companion. At leading order the axisymmetric quadrupolar coefficient is \(g_0=-\epsilon/2\). The angular velocity shift calibrated at fixed horizon area, angular momentum and clock is
\[
 \delta\Omega_*=2ag_0=-a\epsilon,\qquad
 \frac{|\delta\Omega_*|}{\Omega}=|\chi|XYv^3\leq \frac{v^3}{4}
\]
at leading order in a circular binary. For aligned spin the shift opposes orbital motion. Even with the sign of the spin reversed, an ordinary weak-field circular pattern rotates much faster than this shift. The compensated drive could instead be implemented by varying independently prescribed external fields.

This result also follows from the rotation of local axes in the 1.5PN tidal moments of [Poisson](https://arxiv.org/html/1411.4711v2), Eqs. (9)–(14), (95), (110b)–(118). His electric tensor has the opposite sign to our positive-potential Hessian. His scalar \(\overline{{\cal E}}_0\) has the same leading sign as our \(g_0\). His angular gauge constant \(\gamma^{\mathsf d}\) is denoted by \(\gamma\) below. For a nonspinning companion the relevant spin combinations are
\[
 \widetilde\chi=X(2X+3Y)\chi,\qquad
 \bar\chi_\gamma=X[2X+(3+2\gamma)Y]\chi.
\]
The nonspinning geodetic precession and clock corrections enter at relative \(v^2\). Omitting those terms when isolating the relative spin-linear \(v^3\) contribution, the ratio of the local pattern frequency to \(\Omega\) contains \((\widetilde\chi-\bar\chi_\gamma)v^3/2=-\gamma\chi XYv^3\). The corresponding rotation of the \(\gamma\) axes relative to nonrotating local axes is \(+\gamma a\epsilon\). Horizon axes have \(\gamma=-1\).

Let \(\omega_2^{(\gamma)}\) be the local \(m=2\) frequency. Then 
\[
  \omega_2^{(\gamma)}-2(1+\gamma)\delta\Omega_*
    =\omega_2^{(0)}-2\delta\Omega_*
\]
through the retained order. Using the horizon-axis frequency and subtracting the full shift a second time would double the spin term.

## First variation of a reduced action

Consider a reduced worldline action at fixed physical spin, using nonrotating axes for time derivatives. Define \(R_v E=[v\times,E]\). In addition to the cubic terms \(M^7\chi^2 (C_F F+C_G G)\) in [ORBITS.md](ORBITS.md), include the spin-linear term
\[
 L_D=M^6\chi D\,{\rm tr}[(R_s E)D_\tau E].
\]
All coefficients here refer to a prescribed reduced action. No retarded response is assumed to follow from it. When starting from a rotating action, eliminate the rotor at fixed *total* spin. To first order in an added term, stationarity of the Legendre transform gives its on-shell value at the unperturbed angular velocity. In detail, extremizing \(L_0(\varpi)-J\cdot\varpi+\xi L_1(\varpi)\) gives
\(d{\cal R}/d\xi|_0=L_1(\varpi_0)\), since \(\partial_\varpi L_0(\varpi_0)=J\). Substitution only inside the unperturbed spin quadrupole misses part of this variation.

On a stationary trajectory with \(D_\tau E=a R_{Es}E\), the algebraic identity
\({\rm tr}[(R_sE)(R_{Es}E)]=-2F\)
puts the varying terms in the combination \(C_F-2D\). On a moving orbit the primary's quadrupolar field changes independently of the spin-induced frame drift. Passing to the \(\gamma\) axes gives
\[
 D_\tau^{(\gamma)} E=D_\tau^{(0)}E+\gamma a R_{Es}E,\qquad
 C_F^{(\gamma)}=C_F+2\gamma D .
\]
This leaves the same reduced action. In particular the shifted coefficient equals \(C_F-2D\) in the horizon axes.

We now vary only \(C_F,C_G,D\) at fixed frequency and spins. A circular on-shell Lagrangian per unit asymptotic time has no first variation from the shift of the extremizing radius. The energy variation is \((\Omega\partial_\Omega-1)\delta L_{\rm circ}\), with the intrinsic spins held fixed. The following formulas use \(C_F,C_G,D\) for the linear changes of the corresponding coefficients, with other couplings, the exterior subtraction and the representative worldline fixed.

At leading order \({\rm tr}[(R_sE)\dot E]=18\epsilon^2\Omega\). The \(D\) insertion therefore starts at 6.5PN. Its 1.5PN spin correction enters at exactly the order of the two cubic insertions. For the companion without spin, Eqs. (9b), (10) and (11) of Poisson give no explicit primary-spin term in the magnitude at fixed harmonic separation. The transformation from separation to \(\Omega\) gives the spin term
\[
 \epsilon=\epsilon_N\left[1+\hbox{spin-independent terms}
      +\widetilde\chi v^3+O(v^4)\right],\qquad \epsilon_N=Y\Omega^2 .
\]
Indeed \(r^3\Omega^2/T=1-(3-XY)v^2-\widetilde\chi v^3+O(v^4)\). Time dilation adds no spin term at relative \(v^3\). A phase origin shift drops out of the contractions. It follows that
\[
 \begin{aligned}
 \frac{\delta L^{(8)}_{\rm circ}}{M^7\chi^2\epsilon_N^3}
 &=9 C_F^{(\gamma)}-3 C_G+
 18\left(6+4\frac M m-\gamma\right)D\\
 &=9 C_F-3C_G+18(6+4M/m)D .
 \end{aligned}
\]
For frequency-independent variations of the coefficients, \(\delta E^{(8)}_{\rm circ}=5\delta L^{(8)}_{\rm circ}\), since \(\epsilon_N^3\propto\Omega^6\). A logarithmic coefficient would require differentiating the logarithm too.

These are sensitivities to specific local terms. For instance, inserting just the projected length slopes \((-16/45,0,-8/45)\) into the displayed coefficient would give \(-16(7+4M/m)/5\) in either frame, even though the slope of \(C_F-2D\) vanishes. This is an algebraic check of frame cancellation in a subset of the action. Inferring a physical logarithm in the binding energy would additionally require matching the reciprocal part of the response, other operators at the same order, lower-order iterations and the exterior field. Renormalization length dependence in a complete observable must cancel.

For comparison the six variations in [ORBITS.md](ORBITS.md) contribute the additional terms \(\lambda(18U+60P-18Q)\) on a circular equatorial orbit, where \(\lambda=T/m\). Holding these coefficients independent of the companion, the resulting normalized sensitivity is affine in \(\lambda\). Its intercept is \(9C_F-3C_G+36D\). Two mass ratios would distinguish this intercept from the displayed derivative contribution. This conditional observable still requires the other interactions and companion response to be fixed.

## Small-body check of the coefficient of D

One can check the \(M/m\to 0\) limit directly with a spinning test body in Schwarzschild. Use the Tulczyjew–Dixon centre at linear spin. With \(u=m/r\), \(y=(m\Omega)^{2/3}\), \(\kappa=a\Omega\), the circular Mathisson–Papapetrou–Dixon orbit obeys \(u=y(1+\kappa)+O(\kappa^2)\) by [Bini et al.](https://arxiv.org/html/1801.09616v1), Eqs. (11)–(14). We take \(0<y<1/3\), away from the light ring, and use the weak-field limit to compare with the PN result.

Put \(f=1-2u\), \(z^2=f-r^2\Omega^2\) and \(\Gamma^2=f/z^2\). In the boosted comoving radial, azimuthal and normal triad the diagonal electric eigenvalues in units \(\epsilon=m/r^3\) are \(3\Gamma^2-1,-1,2-3\Gamma^2\). The proper rotation rate of the radial axes relative to Fermi–Walker axes is
\[
 {\cal W}=e_{\hat\phi'}\cdot\nabla_U e_{\hat r}
 =\Gamma^2\frac{r\Omega}{\sqrt f}
 \left(\frac{\sqrt f}r-\frac{m}{r^2\sqrt f}\right)
 =\Omega\frac{1-3u}{z^2}.
\]
The two terms are the spatial and timelike components of \(\nabla_U e_{\hat r}\). Contracting the rotated electric tensor gives \(18\epsilon^2\Gamma^4{\cal W}\). The insertion per unit asymptotic time is \(18M^6\chi D z\epsilon^2\Gamma^4{\cal W}\). At fixed \(y\), \(z^2=1-3y+O(\kappa^2)\). The coefficient relative to the leading insertion is
\[
 \left.\partial_\kappa\ln\left(\frac{z\epsilon^2\Gamma^4{\cal W}}{\Omega^5}\right)\right|_0
 = 6-\frac{4y}{1-2y}-\frac{3y}{1-3y}.
\]
The weak-field limit is \(6\), reproducing \(18\times6\) for \(\gamma=0\) in the small-body limit. The displayed strong-field function is an evaluation of one local operator on a spinning test orbit. Its use does not assume a truncation of the entire tidal action is accurate in the strong field.

[clock.wl](clock.wl) verifies the clock shifts, coefficient transformations and independent test-body limit with exact algebra.

