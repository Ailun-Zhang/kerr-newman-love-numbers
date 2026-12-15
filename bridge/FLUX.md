# The separated radial symplectic form

This is a check of the **linear** orbit-to-radiation pairing in [PROJECTORS.md](PROJECTORS.md). It does not assume that different angular orders of a raw coordinate potential are orthogonal after subtracting only their leading terms.

## Normalization

Use the bilinear rather than sesquilinear convention. The test has azimuth $-m$, the field has $m$, and the polar harmonics $H_{\ell m}=H_{\ell,-m}$ carry no relative Condon sign. Let ${\cal I}_{\ell m}=2\pi\int_{-1}^1H_{\ell m}^2dy$. Set $s_2=+1,\ s_1=-1$ for gravity and Maxwell. Use the potential-normalized BL radial functions $F_{j,\sigma,\eta}$ of [PROJECTORS.md](PROJECTORS.md). With the action $R-F^2$, stripping the common factor $1/(16\pi)$, the exact pairing for the corresponding separated radiative modes is
$$
 \boxed{\Omega(t,h)=
 2\sum_{j=1,2}\sum_{\ell,\sigma} s_j\,{\cal I}_{\ell m}
 \Delta^{j+1}
 F_{j,-\sigma,+;\ell,-m}(t)
 \overleftrightarrow{\partial_x}
 F_{j,\sigma,-;\ell,m}(h) .}
$$
The convention is $f\overleftrightarrow{\partial_x}g=fg'-f'g$, with the outward radial orientation and $\delta_t\Theta[h]-\delta_h\Theta[t]$. Switching the orientation reverses the common sign. The two radial functions in a term obey the same ODE because $\eta m$ is the same. The result is independent of $x$.

The amplitudes of unit growth and decay are $x^{\ell-j},x^{-\ell-1-j}$. Thus the radial Wronskian for test growth and field decay tends to $-(2\ell+1)$. Including the $1/(16\pi)$ normalization, a real electric mode contributes twice the chiral pairing. The absolute weight is
$$
 \mu_{\ell m}=\frac{2\ell+1}{2}\int_{-1}^1H_{\ell m}^2dy .
$$
The gravitational and electromagnetic signs are opposite. A magnetic polarization recorded as the difference of the two chiral coefficients without the physical factor of $i$ has an additional minus sign. This gives the signs and magnitude for crossing the separated modes. Both electric and magnetic polarizations have the same physical sign for a given species after restoring the physical $i$.

The formula refers to complete normalized separated legs, not a single observed BL harmonic of $g_{tt}$ or $A_t$. It immediately supplies a dual basis for the admitted opposite-azimuth pairs in the stationary neutral seed. The boost acts by a constant isometry of the full reduced action, so this pairing transports to stationary charged data. No assumption is made about mapping an isolated finite-frequency dynamical mode by the stationary boost.

## 1. Quotient reduction and the cutoff argument

The stationary reduction differs from the four-dimensional action by boundary terms and a dualization. For vacuum set $G=d\theta$, with $\theta=-K^\flat/f$. The connection term in the reduced Lagrangian is $f^2 G\wedge *_hG/2$. Treating $G$ as independent and adding $d\chi\wedge G$ gives $f^2 *_h G=-d\chi$. The two symplectic potentials are $-\delta\theta\wedge d\chi$ before duality and $\delta\chi G$ after it. Their difference is $d(\chi\delta\theta)-\delta(\chi G)$. Hence the integrated symplectic form on a regular closed sphere agrees. The Maxwell version is given explicitly below. This argument uses the outer matching annulus where $f>0$, smooth potentials exist and there is no Dirac or time-fibration string. No reduced action is evaluated on the static limit.

For a derivation of angular orthogonality that does not neglect subleading modes, choose a radial cutoff $\rho$ equal to zero near an inner sphere and one near an outer sphere of the annulus. Apply the exact off-shell decoupling identity to the four-dimensional perturbation $\rho h$, and pair with a separated adjoint mode $P$ of azimuth $-m$. The four-dimensional source of $\rho h$ is supported away from both boundaries because $h$ is on shell. The adjoint of the source operator can therefore be moved onto the test without any boundary term. The result is the corresponding reconstructed metric or Maxwell test contracted with the physical source. By formal self-adjointness its integral equals the physical symplectic flux at the outer sphere. On the decoupled side, integration by parts gives the angular norm times
$$
 {\cal W}_j(P,f)
 =\Delta(P f'-P'f)+(j\Delta'+2um)P f.
$$
The angular integrals use the regular spin harmonics, hence different separated $\ell$'s give zero. This proves the statement for the complete Hertz tests. For an arbitrary smooth radiative solution in the admitted Fourier sectors, the two chiral positive-spin projections reconstruct the corresponding Hertz modes. Their leading radial normalizations are invertible for $\ell\ge j$. A residual field invisible to both chiralities has only gauge or nonradiative completion data, absent in the admitted modes. A claim of completeness in a constrained $\ell=0,1$ sector would require specifying charges, gauge periods and spin.

For the angular Maxwell factor $A_1=(J-mH)/\sqrt S=-{\cal D}_{1,-}H$ one has $\int A_1^2=\lambda{\cal I}_\ell$, while $\int({\cal D}_{2,-}H)^2=\lambda(\lambda-2){\cal I}_\ell$, including the azimuthal integral. The spin-one source adjoint equals $-2\lambda A_\nu^{\rm rec}$ for the normalized test with $A_v\sim-H P/(2r)$. The spin-two source adjoint equals ${\cal N}_\ell h_{\mu\nu}^{\rm rec}/4$ in the code metric sign, with $h_{vv}^{\rm rec}\sim-H P/(2r^2)$. The explicit identities are also checked in the source projection of the stationary calculation. The choice of sign in the gravity equation is $\mathcal L f_2=-{\cal S}(\delta R)$. The resulting physical flux for a single normalized test is $-4{\cal I}_\ell {\cal W}_2(P,f_2)$ with $f_2=Z^4\Psi_4/\Delta^2$ stripped of its angular factor. Here $f_2=-e^{-umI} F_2/4$, and the normalized CCK test carries chiral potential amplitude $1/2$. For the Maxwell test the flux is $-2{\cal I}_\ell{\cal W}_1(P,f_1)$ with $f_1=e^{-umI}F_1$. Multiplying a gravitational test by two gives unit chiral amplitude.

In converting to BL variables use $P=\Delta^j e^{um I}F_t,\ f=e^{-um I}F_h$, after taking out the preceding normalization constants. The identity
$$
 {\cal W}_j(P,f)=\Delta^{j+1}(F_t F_h'-F_t'F_h)
$$
is exact. The factors $\Delta'$ and $um$ in $\mathcal W_j$ cancel the derivatives of the two phases and the radial scale. It is important to use the signed test $-m$.

## 2. Direct Maxwell check with no cutoff

Write $\Phi=V+iW$, so $i_KF=dV,\ i_K*F=dW$, and $\tau=d\chi$. For the physical Maxwell bilinear in the stated order the action gives $-4$ times the integral of $i_K(A_t\wedge *F_h-A_h\wedge *F_t)$, where subscripts label the two varying one-forms. Modulo angular exact forms, this two-form is
$$
 f^{-1}*_h\big(V_t dV_h-V_h dV_t+W_t dW_h-W_h dW_t\big)
 +f^{-2}*_h\tau\,(V_t W_h-V_h W_t).
$$
Use $F=\theta\wedge dV+f^{-1}*_h dW$, $ *F=\theta\wedge dW-f^{-1}*_h dV$, and integrate $\theta\wedge d(V_hW_t-V_tW_h)$ by parts. The twist term is essential on Kerr.

Let $P,Q$ be the spin-one radial polynomials or general radial solutions at $-m,+m$, with angular eigenvalues $a,b$. Use the two complementary helicities with $V_t=e^{-umI}T/[2(r+uy)]$ and $V_h=e^{umI}V/[2(r-uy)]$ after the common azimuthal factors are suppressed. Put
$$
 K_i=S H'_i-m H_i,\quad
 T=H_tP-uK_tP'/a,\quad V=H_hQ+uK_hQ'/b .
$$
The angular prime on $H_i$ denotes $d/dy$. Denote the preceding dualized two-form density by $\omega_M$, before the action coefficient. Direct substitution gives
$$
 2\omega_M =
 \partial_y\frac{H_tH_hP Q-\Delta TV/A}{u}
 +\frac{K_tK_h}{Sab}
 \left(a P Q'-b P'Q+2umP'Q'\right).
$$
At the endpoints the numerator of the derivative vanishes. For $m=0$, $K_i=0,\ A=\Delta$ there. For $m\ne0$, $H_i,K_i$ vanish separately. The zero-spin expression follows by continuity. The angular product integrates to $b{\cal I}_\ell\delta_{\ell_t\ell_h}$ before the division by $ab$. The resulting equal-degree bracket is
$$
 P Q'-P'Q+2umP'Q'/b={\cal W}_1(P,Q''/b).
$$
The omitted first radial derivative of $Q''$ has been eliminated by the field equation. Equal dualities have zero integrated pairing. One can see this directly from the two-form, since $W_i=\pm i V_i$ then holds with the same sign. [flux.wl](flux.wl) verifies the twist correction, the angular identity, the Wronskian normalization, the BL conversion and radial conservation. Its five exact residuals vanish.

## 3. Direct gravitational current identity

The following is an independent exact angular check of the gravitational coefficient, including cross-degree orthogonality. The two unnormalized single-helicity fields have $h_{vv}^{\rm code}\sim+\lambda(\lambda-2)r^k H$. For these raw fields the stationary symplectic density, with the action prefactor stripped, is
$$
 \omega_G=\Sigma\left[
 h_t^{ij}\delta\Gamma^r{}_{ij}[h_h]-
 h_h^{ij}\delta\Gamma^r{}_{ij}[h_t]\right]_{\rm code}.
$$
Both perturbations are trace free. In the antisymmetric variation of the Einstein potential the inverse-metric variations of the raised perturbation and the variations of its trace cancel by symmetry, and the variation of the trace of the connection vanishes. The sign here uses the positive code metric convention for the input fields and the physical $(-+++)$ action.

Put $a=\ell_t(\ell_t+1), b=\ell_h(\ell_h+1)$, $P=U_t,\ Q=U_h$ with azimuths $-m,+m$. In a complementary pair of helicities,
$$
 \boxed{\omega_G=
 2a(a-2)H_tH_h\left[(b-2)P Q'''-\Delta P' Q^{(4)}\right]
 +\partial_y\frac{\mathcal G^T V}{\Sigma S\Delta^2}.}
$$
The bracket is $\mathcal W_2(P,Q^{(4)})$, directly from the spin-two equation. The four-factor column $V=(H_t,J_t)\otimes(H_h,J_h)\otimes(P,P')\otimes(Q,Q')$ uses $J_i=S H_i'$. Each of the sixteen entries of $\mathcal G$ is a polynomial over $\mathbb Q[r,u,y,a,b,m]$, with degree at most five in $y$. [data/angular_flux.json](data/angular_flux.json) stores the exponent vectors in exactly that variable order. The derivative acts on the angular pairs as well as the coefficients.

[gravity_current.py](gravity_current.py) computes the physical covariant current from the null-frame tensor inputs in [the general vertex calculation](../quadratic/general/README.md). [gravity_pairing.py](gravity_pairing.py) substitutes the proposed concomitant and verifies the sixteen independent polynomial entries exactly, including the low-order endpoint conditions. For $|m|\ge2$ the angular powers suffice. For $m=0,\pm1$ the explicit scalar Taylor polynomials give 24 endpoint divisibilities. The same-helicity current vanishes algebraically. The coefficient of the angular divergence is supplied explicitly. The check treats every parameter as an indeterminate. Reproduce using **python -B gravity_pairing.py** from the bridge directory with Python 3.12 and python-flint 0.9.0 available. No fitting is required for this proof.

After spherical integration, the regular scalar angular harmonics yield zero for unequal degree. At equal degree the two raw potentials both carry leading factor $-{\cal N}_\ell$, and $Q^{(4)}$ has leading factor ${\cal N}_\ell$ on either radial branch. These cancel the two normalization factors and give the boxed symplectic formula. This explains why reading only a leading asymptotic coefficient at fixed harmonic degree is insufficient as a general proof of orthogonality, even though it gives the correct normalization once the exact separation is established.
