# A common-frequency difference of two weak drives

This note gives a near-zone test in a specified tidal family. It distinguishes a calculated dependence on the axial tide from other terms, including an unknown response quadratic in frequency. Applying it to fully dynamical spacetimes requires an additional check of the local tidal data. In particular an orbital logarithm or a detector phase does not follow from this test.

## Readout

Use the conventions of [the curvature-ring calculation](../matching/RING.md), with \(G=c=1\) and Kerr parameters \(M,\chi\). On the equatorial reflection plane use the positive branch of \(L=(C_{\alpha\beta\gamma\delta}C^{\alpha\beta\gamma\delta}/48)^{1/2}=M/{\cal R}^3\). Let \(N\) be the unit reflection normal, \(n\) the spacelike unit vector along the gradient of \({\cal R}\), and \(X=-2C(n,N,n,N)-2L\). Take \(\rho=M/{\cal R}\), \(H=\ln({\cal R}/2M)\). At a fixed nonzero \(m=2\) drive, define
\[
 W_*=(1-2\rho)^2\ln(M^2|X_2|),\qquad
 {\cal J}=[\chi^2\rho^5 H]W_* .
\]
We expand the response in the buffer at a fixed radius first, and then extract the large-radius coefficient. In particular \(|g_i|{\cal R}^3\ll M\) and \(|\omega|{\cal R}\ll1\) for the quadrupoles and local angular frequency. The drive tends to zero after removing its overall factor from the modulus. The leading ring signal must be nonzero. A radius-independent multiplication of \(X_2\) changes \(W_*\) by a polynomial of degree two in \(\rho\), leaving \({\cal J}\) unchanged. Thus the weighted logarithm of the modulus removes the need to calibrate the absolute amplitude of the leading quadrupole. The independent *relative* tidal moments still have to be specified.

In an axisymmetric background the angle is the normalized axial Killing angle. In a locally periodic experiment one can equivalently use the ring metric in the space of orbits of the timelike helical generator \(k\), with \(dl^2=(g_{\mu\nu}+k_\mu k_\nu/(-k^2))dx^\mu dx^\nu\) and angle increment \(2\pi dl/\oint dl\). It reduces to the axial angle on the background. The normalization eliminates any axisymmetric rescaling of the circumference. At first order an \(m=2\) change of angle acting on the axisymmetric scalar gives zero. Acting on the \(m=\pm2\) probe it generates \(m=0,\pm4\), outside the component of interest. This statement applies through the required axial-field times probe order. A rigid phase origin may depend on radius. A real absorbing binary need not admit an exact helical Killing field. In that case a numerical implementation needs a transported local frame and a check of the slicing and angular conventions.

## Controlled family

Use the phase convention \(\exp(im\phi-i\omega t)\). Let \(w>0\) be a common dimensionless pattern speed \(M\Omega\) in local nonrotating axes. Take two fixed source labels \(0<Y_1,Y_2<1\). The leading axial mass quadrupole \(g_0\) and azimuth-two complex probe \(g_2\) obey
\[
 M^2g_0=-Yw^2/2+o(w^2),\qquad
 M^2g_2=3Yw^2/4+o(w^2)
\]
after a common choice of phase origin. The first relation, together with a nonzero probe and the common frequency, is the essential one. Match the proper clock, mass centre, horizon area and angular momentum in both experiments. Prescribe no additional incoming waves. At fixed \(w\) keep every other **linear** \(m=2\) incident field per unit \(g_2\) common to the accuracy needed for the single-log coefficient. Such moments can be set to zero. A magnetic octupole with \(M B_{3,2}/g_2=c w+o(w)\), with the same \(c\), is also allowed. Its first-frequency correction can be of the order being measured. Assume that other products and the retarded evolution of the centre and charges produce \(o(w^2)\) in the normalized log. The experiment tests the regular small-frequency expansion at the mixed \(02\) order. If the experiment is made with a probe of infinitesimal independent amplitude, only the axisymmetric background and its linear probe response are needed.

Set \(\epsilon_0=M^2g_0\) and \(w_2=M\omega=2w\). The exact slow-spin curvature result gives
\[
 \begin{aligned}
 [\chi^2\rho^5]\partial_{\epsilon_0} W_*&=\frac{256}{15}H+\frac{9104}{675},\\
 [\chi\rho^5]\partial_{w_2}W_*&=-\frac{64}{15}H-\frac{752}{225}.
 \end{aligned}
\]
The derivatives refer to the probe after dividing out the common incident amplitude, which is invisible at the fifth inverse power. The first identity follows by differentiating the modulus. If \(|X_2/g_2|^2=f^2+\chi^2 B_2+\cdots\), \(f=1-2\rho\), then \([\chi^2]\partial_{\epsilon_0}W_*=[\chi^2]\partial_{\epsilon_0}I-B_2[\chi^0]\partial_{\epsilon_0}I/f^2\), with \(I=|X_2/g_2|^2/2\). The second term is rational and leaves the log unchanged. Both checks are implemented in [ring_check.py](ring_check.py).

In the \(\gamma\) axes of [the circular comparison](CIRCULAR.md), the dimensionless probe frequency is \(2w-2\gamma\chi Yw^2+\cdots\) and the residual axis response is \((1+\gamma)\epsilon_0\). The linear terms combine to give the same coefficient in every such frame. More generally a common quadratic-in-frequency contribution, even if it includes \(\ln w\), is invisible to the difference. For these drives
\[
 {\cal J}(w,Y)= w^2\left[{\cal U}(w)-\frac{128}{15}Y\right]+o(w^2),\qquad
 \boxed{\lim_{w\to0}\frac{{\cal J}(w,Y_1)-{\cal J}(w,Y_2)}{w^2(Y_1-Y_2)}
              =-\frac{128}{15}.}
\]
Here \({\cal U}\) denotes the common part. No assumption that it vanishes or that it equals an independently matched conservative Love number is needed. A second test is available in the specific angular and moment conventions of the paper. For \([\chi^2\ln(r/R)]I_{22}/(M^5g_2)\) the corresponding coefficient is \(-128/45\).

## Clock calibration and a falsifiable failure mode

The comparison uses a realized pattern rate. A possible independent check uses the regular external electric field in the matching problem. Use the fixed prograde orbital normal \(z\) for either sign of spin, and the compass of the locally nonrotating, mass-centred experiment. In its proper time put
\[
 \widehat w=M\,\frac{(R_z E):D_\tau E}{(R_zE):(R_z E)}
       =-\frac{M}{2}\frac{d}{d\tau}\arg(g_2).
\]
The second equality holds for the axial plus azimuth-two field with nonzero \(g_2\). Changes of the real amplitudes are orthogonal to \(R_z E\), as is the entire varying axial term. A constant choice of phase origin also drops out. To use the formula one needs the external tidal field in the fixed matching prescription, independently of the measured decaying log. If measuring in rotating axes, add back the rotation relative to the local inertial axes before using \(\widehat w\).

Suppose the two experiments are compared at the same dimensionless label \(w\), yet the realized nonrotating rate of experiment \(j\) has
\[
 \widehat w_j/w=1+o(1),\qquad
 [\chi]\widehat w_j=w^2 f_j+o(w^2)
\]
with finite \(f_j\). Terms independent of spin may include the usual \(O(x^2)\) redshift. The common part of the second-order response must remain common to \(o(w^2)\) under this change, as it does for a power-suppressed mismatch and a finite polynomial in \(\ln w\). The spin-linear signal is \(-128\chi\widehat w_j/15\). Thus the uncorrected limit becomes
\[
 -\frac{128}{15}\left(1+\frac{f_1-f_2}{Y_1-Y_2}\right).
\]
For instance, artificially adding the rate \(2J/r^3\), \(J=M^2\chi\), would generate \(f=2(1-Y)\) and reverse the predicted sign. The orbital frequency already includes spin-orbit dynamics. Adding this rate a second time would be a calibration error. This example does not describe an extra rotation of the nonrotating local axes of an aligned orbit.

A consistent coordinate change leaves the geometrical readout unaltered. In \(t=(1+\delta)t'\), \(\phi=\phi'+\Omega_{\rm f}t\), the pattern speed changes by the relative amount \(\delta-\Omega_{\rm f}/\Omega\) to first order. The harmonic frequency is twice the pattern speed. Transforming the axial response too is essential, as in the \(\gamma\) example. A residual *physical or inferred* rate error after this transformation must be controlled. Its mass-ratio difference must have spin-linear part \(o(w^2|Y_1-Y_2|)\) for the original limit. When measured, one may instead use
\[
 {\cal J}^{\rm corr}_j={\cal J}_j+\frac{128}{15}[\chi]\widehat w_j
\]
in the difference. Without a clock check, the uncorrected slope identifies only the combination \(Y_j+f_j\) up to the common offset.

## Connection to circular data

The source labels are chosen so that \(Y=m/(M+m)\) gives the leading quadrupoles of a nonspinning point companion of mass \(m\) in the equatorial plane. At fixed \(M\), \(w=M\Omega_{\rm orb}\), and \(Y\), let \(x=[(M+m)\Omega_{\rm orb}]^{1/3}\). Both comparisons require \(x\ll 1\). The following checks explain which approximations must hold before using this experiment in a binary.

* The conversion from orbital to inertial local pattern frequency has spin-independent relative corrections \(O(x^2)\). No primary-spin term at relative \(x^3\) remains in the nonrotating axes of [Poisson](https://arxiv.org/html/1411.4711v2) with a nonspinning companion. In Eqs. (10)–(11) and (110b)–(116) the relative spin shift equals \((\widetilde\chi-\bar\chi_\gamma)x^3/2=-\gamma\chi Y w\), which vanishes at \(\gamma=0\) for every \(Y\). Spin-independent corrections to the first-frequency response are odd in spin and disappear in \([\chi^2]\). They affect a term already quadratic in frequency only beyond \(x^6\). The self-spin correction in horizon axes must be counted once.
* Equatorial reflection excludes electric \(E_{3,2}\) and magnetic \(B_{2,2}\). The leading \(B_{3,2}\) is obtained from the boosted octupole in [ORBITS.md](ORBITS.md). Its size relative to \(E_{2,2}\) is proportional to \(v_{\rm orb}/r=\Omega_{\rm orb}\) with a coefficient independent of \(Y\). The next electric harmonic \(M^2 E_{4,2}/g_2=O(x^4)\) can contribute a linear log at \(O(x^7)\) or later, since stationary linear waves are log free. Linear ordinary powers times a log in the weighted modulus obey the same count. These comparisons are for a common normalization of the incident harmonics.
* At relative \(x^6\) the electric quadrupoles in the \(m=2\) product select only the axial times azimuth-two field. Terms involving two magnetic quadrupoles or one higher electric tide are suppressed. The transverse spin-curvature acceleration has \(M|\boldsymbol a|=O(x^7)\) in a comoving local expansion. A frame kept at a fixed, unaccelerated origin can accumulate a far larger translation. The mass centre must follow the body and the low moments must be solved consistently.
* In a radiation-reaction calculation even a nominally circular binary evolves. The comparison uses an instantaneous, adiabatic periodic tide, with a matched local clock and geometry, no independent radiation bath and no unremoved secular mode. A proof or a numerical test for a concrete binary would also have to control the reconstruction of the local multipoles, secular backreaction, and any history-dependent incoming contribution. A noncommon \(O(w^2)\) term in the measured single log would survive the subtraction.

The formal error estimate and cancellation therefore concern a prescribed local family. The PN power count tells a numerical calculation what to test at a sequence of mass ratios and frequencies. It does not establish detectability.

