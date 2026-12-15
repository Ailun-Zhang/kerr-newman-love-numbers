# Derivation of the frequency-squared ring logarithm

## 1. Curvature instead of a coordinate quadrupole

Temporarily put \(M=1\) and use signature \((-+++)\). In an orthonormal frame take \(E_{ij}=-C_{i0j0}\), \(B_{ij}=-\epsilon_{ikl} C_{klj0}/2\). On the equator of Kerr the Carter frame has \(E=\operatorname{diag}(2,-1,-1)/r^3\), \(B=0\), with spatial triad \((e_r,e_\theta,e_\phi)\). The ring uses \(L^2=\mathrm{tr}(E^2-B^2)/6\), \(L=1/{\cal R}^3\) on the positive branch, and \(X=-2C(n,N,n,N)-2L\). Here \(N\) is the reflection normal and \(n\) is the unit radial normal defined by the gradient of \({\cal R}\).

On the background \(X=0\) at every radius. A first-order change to the surface of fixed curvature therefore gives no displacement contribution. Perturbations of the two normal directions within an orthonormal frame do not change the background contraction at first order, by its diagonal electric form and vanishing magnetic field. Now \(\delta L=\delta E_{rr}/2\), so
\[
 \delta X=\delta E_{\theta\theta}-\delta E_{\phi\phi}.
\]
Set \(l_c=(e_0+e_r)/\sqrt 2,\ n_c=(e_0-e_r)/\sqrt 2,\ m_c=(e_\theta+i e_\phi)/\sqrt 2\). Equatorial symmetry sets the diagonal magnetic components to zero. With \(\Psi_0=C(l,m,l,m)\) and \(\Psi_4=C(\bar m,n,\bar m,n)\) this gives
\[
 \delta X=-\delta\Psi_0^{c}-\delta\Psi_4^{c}.
\]
The vanishing background extreme and adjacent Weyl scalars remove first-order tetrad rotations. On the equator the Kinnersley tetrad rescales \(l_c,n_c\) by \(\sqrt 2r/\sqrt\Delta,\sqrt\Delta/(\sqrt2r)\), respectively. Hence both spin weights are needed.

## 2. Large-radius recursion

Use the separated vacuum Teukolsky equations for the phase \(e^{im\phi-i\omega t}\). The spin weight is \(s=\pm2\), \(\ell=2\), \(v=i\omega\), \(p=i m a\), \(q=a^2\), \(\Delta=r^2-2r+q\). Here \(q\) is a local symbol for squared spin, unrelated to electric charge. In the standard angular separation constant \(\lambda={}_s A_{2m}+a^2\omega^2-2am\omega\),
\[
 \lambda=6-s(s+1)-\frac{10}3ma\omega
          +\frac{10(9-m^2)}{189}(a\omega)^2+O(\omega^3).
\]
For completeness, multiplication by \(\cos\theta\) has diagonal matrix element \(-sm/6\) and squared off-diagonal element \((9-m^2)/63\) to degree three. There is no lower spin-two harmonic. Perturbing the angular equation through second order gives \(1-m^2/9-(1+16/6)(9-m^2)/63\) as the quadratic coefficient above.

For the Kinnersley radial variables \(R_{+2}\) of \(\Psi_0\) and \(R_{-2}\) of \((r-ia\cos\theta)^4\Psi_4\), factor out
\[
 R_s=\Delta^{-s}\exp[-v(r_*-2H)+p\Xi]\,g_s,\quad
 r_*'=(r^2+q)/\Delta,\quad
 \Xi'=1/\Delta,\quad\Xi(\infty)=0,\quad H=\ln(r/R).
\]
The factor has unit complex modulus away from the real power \(\Delta^{-s}\). The field \(\widetilde g_s=r^{2v}g_s\), up to a constant, obeys
\[
 \Delta \widetilde g_s''+
 [(1-s)\Delta'+2p-2v(r^2+q)]\widetilde g_s'
 +[-2s+(4s-2)vr-\lambda]\widetilde g_s=0.
\]
This form follows by direct substitution in the radial equation with \(K=(r^2+a^2)\omega-am\). Use a future-regular static polynomial with leading coefficient one. No horizon integration constants are needed at the next two orders.

For \(g_s=\sum r^j d_j(H,v)\) use \(D_j=j+\partial_H+2v\) and \(N=2+s\). One coefficient \(d_j\) contributes to the four indicated output powers as follows
\[
\begin{array}{c|l}
 j+1 &-2v(D_j+1-2s)\\
 j &(D_j-N)(D_j-N+5)-10pv/3+10(9q+p^2)v^2/189\\
 j-1 &-2D_j(D_j-s)+2(p-qv)D_j\\
 j-2 &qD_j(D_j-1).
\end{array}
\]
Order the calculation first by \(v^n\), then in descending \(j\) from \(N+n\). At \(j=N,N-5\) retain the polynomial in \(H\) and allow a free ordinary coefficient. The two first-frequency normalization constants on the incident branch can be absorbed into the angular amplitudes below. The first and second frequency free decays are independent in the two recursions. The [radial calculation](radial.py) checks every row through the orders required.

Writing \(z=1/r,\ f=\Delta/r^2\), the equatorial curvature amplitude divided by the applied electric amplitude has the common phase above times
\[
 Z=\frac12\left[A_- f g_{-2}+A_+ \frac{g_{+2}}{r^4 f}\right],
 \qquad A_\pm=1+v h_\pm+O(v^2).
\]
The two static factors are equal at the chosen normalization of an electric quadrupole. The constants \(h_\pm\) include changes of the spin-weighted angular functions and incident-wave normalization. The single-log coefficient at order \(v^2\) is independent of both constants. The remaining argument uses \(m=2\) for the ring.

## 3. Which terms survive the logarithm of the modulus?

Denote the ordinary and single-log coefficients of \(Z\) by \(Z_{n,0}\) and \(Z_{n,H}\) at order \(v^n\). Put \(Z_0=Z_{0,0}\), \(\bar h=(h_++h_-)/2\), and
\[
 b_1=\frac8{15}p(p^2+q-1)(p^2+4q-4).
\]
In both recursions the even-in-\(p\) part of the bare second-frequency decay log is
\[
 b_2=-\frac8{135}\big[5p^6+25p^4 q+65p^4+20p^2q^2+230p^2 q-250p^2
                         +72(q-1)^2\big].
\]
The odd parts differ. For the Carter sum the recursion gives
\[
 \begin{aligned}
 Z_{1,H}/Z_0 &= b_1(z^5+5z^6)+O(z^7),\\
 Z_{1,0}/Z_0 &= z^{-1}+\bar h+2/3-p+O(z),\\
 Z_{2,H}/Z_0 &= 214/105 + b_1z^4+
   [b_2+b_1(\bar h+234/35-p)]z^5+O(z^6).
 \end{aligned}
\]
Consequently
\[
 [v^2H]\ln Z=\frac{Z_{2,H}}{Z_0}-\frac{Z_{1,H}Z_{1,0}}{Z_0^2}
 =\frac{214}{105}+(b_2+107b_1/105)z^5+O(z^6).
\]
The \(z^4\) term and all \(h_\pm\) dependence cancel. At real \(\omega,a\) the \(b_1\) term is imaginary at quadratic frequency order, and \(v^2=-\omega^2\). Multiplication by \((1-2z)^2\) does not mix the leading constant into \(z^5\). This gives the two pure-electric coefficients \(i b_1\) and \(-b_2\), as quoted in [README.md](README.md). Changing the constant scale in \(H\) cannot change these single logs at the computed order.

## 4. Magnetic octupole and normalization

Let the magnetic STF octupole have \(b=(B_3\cdot s)_{22}\), with \(s\) now the unit spin-axis direction. The leading Cartesian electric potential is \(g_2(X+iY)^2/2\) and the magnetic potential is \(\Phi=b Z_{\rm C}(X+iY)^2/2\). The Cartesian coordinate \(Z_{\rm C}\) is measured along \(s\). The stationary metric has \(h_{0i}=(\nabla\Phi\times{\bf X})_i/2\), giving \(B_{ij}=\partial_i\partial_j\Phi\). This sign follows immediately from the linearized curvature with the conventions of section 1.

The two necessary conversion factors can be read in the mass-independent part of the asymptotic expansion. The electric mass quadrupole projection of an applied magnetic octupole takes one inverse radial step and is odd in spin by parity. Its coefficient is therefore linear in \(a\), independent of \(M\). The other factor is the ordinary, leading shift of the scalar \(X_2\). To compute both, let \(y=\cos\theta\). With the normalization of the azimuth-two electric angular wave divided out, the two magnetic projections for unit \(b\) begin with
\[
 \begin{array}{ll}
 s=-2:& i(3y-2)r+(2-2y)a,\\
 s=+2:& i(3y+2)r+(-10y-6)a .
 \end{array}
\]
Here the symbol \(s\) in the rows denotes the spin weight again. Both degree-two angular averages, with weights \((1+y)^4\) and \((1-y)^4\), give \(2a/3\) in the constant term. The leading \(r\) terms have zero degree-two projection. This recovers the mixing factor of [Saketh, Zhou and Ivanov](https://arxiv.org/html/2307.10391v2), Eqs. (5.11)–(5.13). Equatorial evaluation and the Carter sum give instead \(-2a\) in the leading scalar. One can see the latter directly from the infinitesimal tangential Carter boost \((a/r)e_\phi\). Its electric curvature shift is \(R_{(a/r)e_\phi} B\).

The degree-three wave's own first-frequency independent log starts one inverse radial power below the degree-two decay. The two terms proportional to \(r\) cancel in the stationary Carter sum. Consequently, for \(b/g_2=c\omega_2\), the extra single log in the *logarithm of the modulus* is
\[
 (i b_1)\omega_2\,\left(\frac23-(-2)\right)a\,\frac b{g_2}.
\]
The first term in parentheses comes from mixing in the numerator, the second from the change of the ordinary amplitude in the denominator. A phase change of the radial coordinate cannot remove this difference.

For a Newtonian companion at an instant with \(n=\hat x\), velocity \(r_{\rm orb}\Omega\hat y\), let \(\epsilon=m/r_{\rm orb}^3\). The STF gradient of the boosted electric curvature gives
\[
 E_{ij}=\epsilon\,{\rm diag}(2,-1,-1),\qquad
 (B_3\cdot s)_{ij}=\epsilon\Omega\,{\rm diag}(-8,2,6).
\]
In our convention \(B_3=(2/3)R_{\bf v}E_3\). Contracting both tensors with \((1,-i,0)\) twice and dividing by four gives \(g_2=3\epsilon/4,\ b=-5\epsilon\Omega/2\), so \(c=-5/3\) at \(\omega_2=2\Omega\). The axial term follows by differentiating along the stationary compensated trajectory. Its derivative of the single log vanishes, since the second-order stationary fields in the carried frame have a log-free representative and the radius and scalar are local functions of the geometry. Thus \(\partial_{\epsilon_0}=-4\chi\partial_{\hat w}\) on this single log at the origin.

## 5. Distinction from a mass-moment projection

There is a separate normalization check against the frequency expansion of a two-point response. At first order in \(v\), the relative conversion from a Cartesian electric quadrupole to the separated coefficient has a spin term \(p/9\) on the growing branch and \(2p/3\) on the decaying branch for spin weight \(-2\). For \(+2\) the terms are \(7p/9\) and \(4p/3\). Their differences agree. They follow by taking the Cartesian derivatives in [flat.py](flat.py). For electric harmonic potential \(U\) of radial degree \(k=2,-3\), the harmonic-gauge vacuum field through first order in \(v\) is
\[
 h_{00}=2U,\quad h_{ij}=2U\delta_{ij},\quad
 h_{0i}=-4v\frac{2k+1}{(k+1)(2k+3)}
 \left(X_iU-\frac{r^2}{2k+1}\partial_i U\right).
\]
The divergence of \(h_{0i}\) equals \(-4v U\). Both terms in parentheses together are harmonic. The projection has only one step of radial mixing at this order. A mass term without spin multiplying the odd \(b_1\) does not change the even part at quadratic frequency order.

With unit leading potentials and the factor three between induced mass moment and decay potential, the corresponding real polynomial is
\[
 {\cal P}_m=-\frac{1}{3}\big(b_2-\tfrac59 p b_1\big).
\]
For \(m=0,1,2\), respectively, this gives
\[
 \frac{64}{45}(1-\chi^2)^2,\quad
 \frac{16}{405}(36+43\chi^2-39\chi^4),\quad
 \frac{64}{405}(9+97\chi^2-6\chi^4).
\]
Each equals twice the angular polynomial obtained by projecting the coefficients of [Saketh, Zhou and Ivanov](https://arxiv.org/html/2307.10391v2), Eqs. (2.13), (4.39), on the same quadrupole. This is a cross-check of the polynomial and normalization, including the \(m^2\chi^2\) part. Their derivative uses \(\ln\mu\) in an amplitude convention. Any transfer to an action with an inverse length requires both a response convention and a scale-sign conversion. Nothing in this comparison determines a finite contact term. The ring calculation uses the raw field and the modulus, so \({\cal P}_m\) cannot simply replace its coefficient.

## 6. Direct metric test and sensitivity to the static solution

The [metric calculation](metric.py) inserts \(u=ia\), \(z=1/r\), \(q_\omega=i\omega r\) directly in the four-dimensional metric. The metric components are those of Boyer–Lindquist time and azimuth with Regge–Wheeler angular gauge on the perturbation. The existing geometry program uses the opposite signature. Its raw leading electric \(tt\) entry is \(-1\), and the magnetic axial degree-three entry at first frequency is \(c/4\). Each radial derivative on a stripped polynomial acts as \(d-z\partial_z+q_\omega\partial_{q_\omega}\), where \(d\) includes the component's assigned radial power. Every term through \(q_\omega^2 z^7\) is retained, including logarithms at earlier grades. The coefficient of \(q_\omega^2 z^7\) has exactly the needed fifth inverse power. The code tests the full ten ordinary and logarithmic Einstein equations after the solve.

At zero frequency the static equatorial curvature amplitude, divided by its incident normalization in the inertial azimuth, begins with
\[
 1-2z+u^2z^2-\tfrac23u^2z^4+
 \frac{4u}{15}(-4-5u+12u^2)z^5 .
\]
The first two even spin orders of its modulus squared agree at *all radii* with the independent metric result in [the ring data](../matching/data/ring_fields.json). The static expression follows by keeping the phase \(e^{p\Xi}\) in the Carter amplitude of section 2. To impose it in the direct calculation choose the free fifth-level \(tt\) coefficient
\[
 \frac{16}{15}u+\frac{80}{21}u^2-\frac{16}{5}u^3-\frac4{27}u^4 .
\]
As in the separated calculation, other free decaying entries may be varied in the comparison. At quadratic frequency a change of the real static response itself does affect the answer. In units of a change \(\delta\kappa\) of the \(z^5\) real static ring amplitude, the growth and decay exponents contribute \(+214/105\) and \(-214/105\) at order \(v^2\), respectively. Passing to the logarithm of the ratio and \(v^2=-\omega^2\) gives the change \(428\delta\kappa/105\). The direct test also implements this deliberate mismatch.

The ring curvature is computed independently from the covariant Riemann tensor, using \(B_{ij}=C_{iN jN}\) on the totally geodesic equatorial section and \(L^2=\mathrm{tr}[(g^{-1}B)^2]/6\) there. This \(B\) in the curvature algorithm is unrelated to the applied magnetic octupole. Derivatives acting on an explicit log give ordinary powers only. Their earliest orders, \(q_\omega z^6\) and \(q_\omega^2 z^2\), cannot multiply a second log to reach \(q_\omega^2 z^7\). Keeping the two blocks separate therefore gives the full single-log coefficient.

