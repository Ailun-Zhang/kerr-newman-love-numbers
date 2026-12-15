# A sign change for the supported Maxwell octupoles on neutral Kerr

Let $Q=0$, $a=M\chi$, $|\chi|<1$, $S=1-y^2$, and use the real electric potential $V=-A_t$. The applied **Cartesian solid** octupole contains the positive signed harmonics
$$
 t H_{31}e^{i\phi}+ w H_{33}e^{3i\phi}+\text{c.c.},\qquad
 H_{31}=\sqrt S(y^2-1/5),\quad H_{33}=S^{3/2}.
$$
Suppress the solid radial factor $R^3$. The two amplitudes have dimension length$^{-3}$. Select the polarized monomial $t^3\bar w$. [The direct and crossed computations](check.py) use the [stationary Einstein–Maxwell equations](../flow/series/electro.py) and retain the terms through both indicial powers. The companion symbolic checks derive the physical source and decay dictionaries, the crossing reduction, the finite node and the spin rates.

## 1. Why the crossed $|m|=1$ test is allowed

At zero background Maxwell field the full equations have the symmetry $(g,F)\mapsto(g,-F)$. Choose no independent gravitational linear data and use the branch with the metric even and Maxwell field odd in these sources. The first and third orders are Maxwell. The forced pair fields are gravitational and have $|m|=2$ for every pair of $1,1,1,-3$. No mass, angular-momentum or acceleration completion can appear in a pair solution of that weight. An independent pair Maxwell solution, if inserted at this order, cannot feed the third-order Maxwell equation because the linearized gravitational input vanishes. The symmetry-preserving branch suffices.

At order three the crossed output is a Maxwell field of weight $-1$ on the neutral seed, forced by the second-order metric and a first-order Maxwell field. The uncoupled homogeneous Maxwell problem is complete at $\ell\ge1$. One way to see the absence of an extra low-mode kernel is to subtract the two signs of the chiral [Maxwell projections](../bridge/PROJECTORS.md). Their difference is proportional to $m$ times the chiral potential on any regular open subannulus. If both signs vanish, the potential vanishes for $m\ne0$. Both chiralities fix the real Faraday tensor there and hence throughout by continuation. A charge variation has $m=0$ only. Gauge primitives of nonzero weight are algebraic by Cartan contraction. The incident and free decay bases exist for $\ell=1$ by the radial equation and [explicit signed reflection](../reflection/README.md). The Maxwell flux identity has no endpoint term at $|m|=1$.

More explicitly, in the neutral quotient the order-three Maxwell unknown enters a scalar elliptic equation in the far annulus with leading flat Laplace operator. Its only resonant homogeneous data there have powers $\ell$ and $-\ell-1$. Thus no inversion of a vector generator with divisor $m\pm1$ is needed at this output. The second-order metric reconstruction and pole continuation occur at $|m|=2$. The final proper-part argument uses nonzero azimuth for the Maxwell projection and the scalar radial signs. This is sufficient for the direct opposite-branch law in this case. The proof of the symplectic identity in [WORK.md](WORK.md) uses applied and decay Maxwell variations only. Every pair field entering those variations still has high weight. The resulting quartic equality can therefore use all four test slots.

An all-gravity 31 quartet has a gravitational forced output at $|m|=1$. The preceding scalar proof does not remove its possible dipole constraint, origin or tilt issue. Its $+3$ response can be studied in the forward direction. A physical symmetric coefficient for that quartet needs additional control on the forced low gravitational output. For $Q\ne0$, a generic applied electromagnetic column also has a seed gravitational component. The pure-Maxwell argument applies only if the seed really has no such component.

## 2. The incident and induced Cartesian moments are dual

Use $u=ia$, $\psi=i\widetilde\phi$, $X_m=(r+m u)\sqrt S e^{m\psi}$ for $m=\pm1$, $Z_c=ry$, and $R^2=r^2-u^2 S$. At zero mass degree the solid harmonics are
$$
 \mathcal Y_{11}=X_m,\quad \mathcal Y_{21}=X_m Z_c,\quad
 \mathcal Y_{31}=X_m(Z_c^2-R^2/5).
$$
Write $H_{11}=\sqrt S$, $H_{21}=y\sqrt S$. With $\epsilon=\pm1$ for the two chiral potentials, the unit separated electric wave at zero mass degree is
$$
 Z_{\ell,\epsilon}
 =\frac{e^{m\psi}}{r+\epsilon u y}
 \left[H_{\ell1}P-\frac{\epsilon u}{\ell(\ell+1)}
 (S H_{\ell1}'+\epsilon m H_{\ell1})P'\right].
$$
Here $P$ solves $(r^2-u^2)P''+2umP'-\ell(\ell+1)P=0$. Its leading powers are $\ell+1$ and $-\ell$. The unit physical magnetic wave multiplies the two chiral components by $i\epsilon$. Recover $V=(Z_++Z_-)/2$ and $W=(Z_+-Z_-)/(2i)$.

Insertion of the monic growing polynomials gives
$$
 \boxed{\displaystyle V_{31}^{\rm solid}
 =V_{31}^{\rm sep}+\frac{8a}{15}W_{21}^{\rm sep}
 -\frac{8a^2}{25}V_{11}^{\rm sep}.}
$$
The intrinsic field on the left has no independent applied electric dipole or magnetic quadrupole. The lower separated waves are required by that condition. Their relative signs use $W=\operatorname{Im}\zeta$ in the chiral scalar convention. The raw code difference basis uses $8u/15$ and $8u^2/25$.

The angular weights are $\mu_{11}=2$, $\mu_{21}=2/3$, $\mu_{31}=16/75$, $\mu_{33}=16/5$. The flux-normalized $31$ test on the opposite-weight decay is therefore
$$
 -\frac{16}{75}
 \left[d^V_{3,-1}+\frac{5a}{3}d^W_{2,-1}-3a^2 d^V_{1,-1}\right].
$$
Independently expand the pure decays in the same oblate variables. Remove the full electric dipole term $d^V_{1,-1}\mathcal Y_{11}/R^3$, then read the coefficient of $\mathcal Y_{31}/R^7$. The result is exactly the bracket. [solid31.wl](solid31.wl) checks the two growth components and three independent electric decay conversions for each sign of $m$.

These particular triangular conversion coefficients hold at finite mass. To move between degrees differing by $n$ in exactly $n$ inverse-radius grades requires $n$ spin insertions. A positive power of mass cannot occur at that grade by the rank bound. The flat part therefore exhausts the coefficient. This argument does not suppress mass-dependent descendants at other powers. At $|m|=3$ the degree-three test already has no lower wave.

## 3. Ordered and fully symmetric answers

The monomial growth coefficient of the sectoral electric output is
$$
 \alpha_{33}=\frac{1024}{375375}M^6\,p(\chi),\qquad
 p(\chi)=1+\frac{100\chi^2-4553\chi^4}{288}.
$$
At zero spin $h_{3,1}=-16/525$. Thus the unpaired coefficient of $t^3$ in the decaying electric $33$ potential is $k_0=-16384\,M^{13}/197071875$. Include the test sign and the $3!$ for the labeled third derivative,
$$
 C_0=-6\mu_{33}k_0=\frac{524288}{328453125} M^{13}.
$$
Define
$$
 x=\frac{\pi\chi}{\sqrt{1-\chi^2}},\qquad T=\tanh x,\qquad
 P=(1+8\chi^2)(1+5\chi^2/4).
$$
The logarithmic slope measured against the $-3$ test is $\beta_4=6i\chi P\,p(\chi) C_0$. With the radial connection subtraction, the direct and the three equal crossed in-phase derivatives are
$$
 C_4^\parallel=C_0 pP\,3\pi\chi\coth(3x),\qquad
 C_1^\parallel=C_2^\parallel=C_3^\parallel=C_0 pP\,\pi\chi\coth x .
$$
The [ray and loop identities](WORK.md) give
$$
 \boxed{\displaystyle
 \bar C^\parallel=C_0 pP\,\frac{3\pi\chi}{4}
             \left[\coth(3x)+\coth x\right],\qquad
 \Delta_{\rm loop}^\parallel=C_0pP\,\frac{8\pi\chi T}{3+T^2}.}
$$
All formulas use the continuous limit at $\chi=0$. The ray has dimension length$^{13}$, as required by four rank-three potential amplitudes. At $\chi\ne0$ the factors outside $p$ are strictly positive. With $z=\chi^2$, the quadratic $288+100z-4553 z^2$ has one negative and one positive root. The physical sign changes at
$$
 \boxed{\displaystyle |\chi_*|=\sqrt{\frac{50+2\sqrt{328441}}{4553}}
          =0.5125688943663868614\ldots .}
$$
The derivative of $p$ at the positive root is about $-8.15978$. Both the projected finite in-phase response and the circulation cross zero there. The leading [horizon spin loss](TORQUE.md) remains nonzero. Individual lower separated channels in the crossed readout also remain nonzero.

For real cosine drives of amplitudes $A,B$ with angular factors $\cos\phi$ and $\cos(3\phi+\delta)$ take $t=A/2$ and $w=B e^{i\delta}/2$. The real mixed term of the ray primitive is
$$
 \frac{1}{3!}\big(\bar C\,t^3 w^*+\bar C^*(t^*)^3 w\big)
 =\frac{A^3B}{48}\operatorname{Re}(\bar C e^{-i\delta}).
$$
At $\delta=0$ it measures the in-phase coefficient. A phase scan separates that term from the quadrature. At this amplitude order a self-product $|t|^2$ or $|w|^2$ cannot produce the required signed monomial. In particular the selected derivative has no lower secular zero-weight insertion. A real tide as a whole still has the nonzero spin and area rates computed separately.

## 4. What survives at the node

The three projected pieces in a crossed $31$ test are weighted differently in the imaginary finite part. For the **labeled** crossed growth data at $M=1$ call their weighted contributions $F_\ell$, where $F_\ell=-\mu_{\ell 1}t_{\ell 1}K_{\ell 1,1}\,\alpha_{\ell,-1}$ in the real physical polarizations. At the positive node,
$$
 (F_1,F_2,F_3)/i\simeq
 (0.00371521634669,\ -0.00143138479050,\ -0.00228383155620).
$$
Their sum is zero. In fact $3\sum F_\ell+F_4=0$ identically in spin, checked as an exact polynomial with the supplied growth values. The common terms in the finite connection, including its length and digamma terms at fixed signed weight, therefore cancel at the node. The remaining term is
$$
 \operatorname{Im}\bar C(\chi_*)=
 -\frac{3}{4i}\sum_{\ell=1}^3 F_\ell
 \left[H_{\ell-1}+H_{\ell+1}-2H_{2\ell+1}-2H_{2\ell}
 +\sum_{k=1}^\ell\frac{2k}{k^2+\chi_*^2/(1-\chi_*^2)}\right]
 \simeq 0.00058173657982500946\, M^{13}.
$$
[ray31.wl](ray31.wl) checks that the numerator of this rational expression has constant polynomial gcd with $288p(\chi)$ and verifies it with the unsimplified digamma formula at $R/M=1,3$, using 72-digit input and tolerance $10^{-48}$. A separate centered difference of the original Gamma ratio at unit length, with step $10^{-32}$ and 100-digit evaluations on each side, agrees to the same absolute tolerance. The coefficient is nonzero even though the cosine projection vanishes. The signed $+3$ ordered output itself has vanishing connection in both phases at this node.

The result supplies a sign-changing normalized connection and a separately calibrated reciprocity defect. A general local finite contact assignment can move the symmetric ray value, as demonstrated in [WORK.md](WORK.md). The node fixes a combination of logarithmic observables and its associated radial connection. It alone does not set the entire cubic susceptibility or an independently matched worldline operator to zero.
