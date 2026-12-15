# Spin and area rates for a real stationary pair

Consider $b=\sqrt{M^2-Q^2}$, $d=\sqrt{b^2-a^2}>0$, $\chi=a/M$, $s=a/b$. Time and angle refer to the fixed stationary and axial generators of the comparison Kerr–Newman solution. A real applied potential contains
$$
 t_m H_{\ell m}(y)e^{im\phi}+\bar t_m H_{\ell m}(y)e^{-im\phi},\qquad m>0.
$$
The factor $r^\ell$ is suppressed. Thus a cosine of amplitude $A$ has $t_m=A/2$. At each $(\ell,m)$ and physical polarization $P$ (electric or magnetic), write $t_P$ as a column of gravitational and electromagnetic amplitudes. Magnetic means the actual imaginary part of the normalized potential before Fourier complexification. Let
$$
 B=\frac1b\begin{pmatrix} M&Q\\Q&M\end{pmatrix},\qquad
 \eta=\operatorname{diag}(1,-1),\qquad
 \hat t_P=B^{-1}t_P,\qquad
 \mu_{\ell m}=\frac{2\ell+1}{2}\int_{-1}^1 H_{\ell m}^2\,dy .
$$
Use complete separated waves and their dual readout. A Cartesian solid incident field can occupy several such waves. At $\ell=1$ the neutral seed has only a radiative Maxwell entry. An arbitrary charged two-vector at that degree cannot be prescribed by this formula.

## Canonical flux and its sign

Including $1/(16\pi)$ in the Einstein–Maxwell action, the [bridge Wronskian](../bridge/FLUX.md) gives the outward symplectic flux per unit stationary time
$$
 \Omega((t,D),(v,E))=\langle D,v\rangle-\langle E,t\rangle,\qquad
 \langle D,v\rangle=\sum_{\ell,m,P}\mu_{\ell m} D_{\ell m,P}^{T}\eta v_{\ell,-m,P}.
$$
The sum here includes both signs. At a fixed generator $X$, the canonical flux of its Hamiltonian into the hole through second order in the first-order wave $h$ is
$$
 \dot H_X^{(2)}=-\tfrac12\Omega(h,\mathcal L_X h).
$$
This is the coefficient of the physical quadratic term. The **second variation** is twice that coefficient. Indeed the second variational identity for a background symmetry has the bulk term $\omega(h,\mathcal L_X h)$ with constraints vanishing in the source-free near zone. Equivalently, in the quadratic perturbation action the antisymmetrized radial potential equals twice its Noether flux after discarding the integral of a Lie derivative over a closed sphere or a stationary time interval with equal first-order end data. The minus sign converts the outward cylinder to inward horizon flux. $H_t=M$ and $H_\phi=-J$. For a traveling mode of frequency $\omega$ the same signs give the ratio $\dot M_H/\dot J_H=\omega/m$ when the mode carries nonzero angular momentum. The stationary result follows directly from $\mathcal L_t h=0$.

The relevant covariant identities are in [Sorce and Wald, Eqs. (25)–(27)](https://arxiv.org/html/1707.05862#S2.E25) and their [gravitational](https://arxiv.org/html/1707.05862#S4.E100) and [electromagnetic](https://arxiv.org/html/1707.05862#S4.E106) horizon fluxes. Only the local source-free identity and the stationary or averaged cut prescription are used here. No identification of a growing tide with an asymptotically flat free solution is required. Use gauges preserving the generator normalization, the regular horizon and the same charge reference. A constant Maxwell gauge in the horizon generator couples to $\dot Q$, which vanishes for source-free perturbations by Gauss' law.

On the neutral seed
$$
 K_{\ell m,j}=-im a b^{2\ell} h_{\ell j}\mathscr P_{\ell m}(s),\quad
 h_{\ell j}=(-1)^j\frac{4^\ell(\ell+j)!(\ell-j)!(\ell!)^2}
 {(2\ell+1)!(2\ell)!},\quad
 \mathscr P_{\ell m}(s)=\prod_{k=1}^\ell [1+(m^2/k^2-1)s^2].
$$
Apply the real boost to both entries. Since $B^T\eta B=\eta$, the charged calculation reduces to the two seed modes. In one channel with signature $\eta_j=(-1)^j$, a single term in $\Omega(h,\mathcal L_\phi h)$ is $\mu\eta_j im (K_{-m}-K_m)|\hat t_m|^2$. The opposite sign gives the same contribution. This yields the physical pair rate
$$
 \boxed{\displaystyle
 \dot J_H=\frac12\Omega(h,\mathcal L_\phi h)
 =-2\mu_{\ell m}m^2 a b^{2\ell}\mathscr P_{\ell m}(s)
 \sum_{P,j}|h_{\ell j}|\,|\hat t_{P,j}|^2.}
$$
It is the axial spin rate. Orthogonal modes add in the separated basis. A fixed-origin, fixed-spin interpretation of a low-weight impact still needs the indicated support or a dynamical precession calculation.

## Area production

The leading stationary fluxes are
$$
 \dot M_H=0,\qquad \dot Q_H=0,\qquad
 \frac{\kappa \dot A_H}{8\pi}=-\Omega_H \dot J_H,\qquad
 \dot A_H=-\frac{8\pi a}{d}\dot J_H .
$$
Here $\Omega_H=a/(r_+^2+a^2)$ and $\kappa=d/(r_+^2+a^2)$. The relation uses the physical-process balance, with the transient end terms absent on the stationary plateau or averaged out. It also follows by differentiating $A_H=4\pi(2M^2-Q^2+2Md)$ at fixed $M,Q$. The two calculations agree. The area rate is nonnegative and strictly positive for a nonzero radiative pair when $a\ne0$. For $a>0$ the hole loses axial angular momentum while the stationary source supplies no Killing energy. Rotational energy feeds horizon area. This permits a stationary linear coefficient and rules out an indefinitely isolated fixed-parameter real state with the same pair. No extremal limit of the area-rate expansion is assumed.

## Independent checks

For a neutral Kerr hole and a symmetric trace-free quadrupole $X_{ij}$ take $U=X_{ij}x^ix^j/2$. In the spin-aligned axes the positive signed amplitudes are
$$
 t_1=(X_{13}-iX_{23})/2,\quad H_{21}=y\sqrt{1-y^2},\qquad
 t_2=(X_{11}-X_{22}-2iX_{12})/8,\quad H_{22}=1-y^2 .
$$
Their weights are $2/3$ and $8/3$. With $I_1=\operatorname{tr}X^2$, $I_2=(X^2)_{33}$ and $I_3=X_{33}^2$ the result is
$$
 \dot J_X=-\frac{2}{45}M^5\chi
 \big[8(1+3\chi^2)I_1-3(4+17\chi^2)I_2+15\chi^2 I_3\big].
$$
The electric and magnetic gravitational contributions add. This is the arbitrary-STF result in [Poisson, Eqs. (244)–(245)](https://arxiv.org/html/gr-qc/0407050#S9.E244) at leading order in a slowly varying environment. With $X=(m_c/R^3)\operatorname{diag}(2,-1,-1)$ it gives $-(8/5)M^5\chi(1+3\chi^2)m_c^2/R^6$. The charged boost was not used to predict a finite-frequency response.

For a test electromagnetic field on neutral Kerr with $H_{11}=\sqrt{1-y^2}$, $\mu_{11}=2$ and $h_{11}=-2/3$, the same calculation gives
$$
 \dot J_H=-\frac23 a M^2 (E_\perp^2+B_\perp^2).
$$
It agrees with the neutral specialization of [Frolov and Koek, Eq. (49)](https://arxiv.org/html/2407.08104v1#S5.E49). Their weak-charge approximation serves only as a neutral test.

For the [solid Maxwell octupoles](MAXWELL31.md), use $t$ and $w$ for the positive 31 and 33 amplitudes. The leading flux for their real sum is
$$
 \dot J_H=-aM^6\left[
 \frac{128}{39375}(4+9\chi^2+75\chi^4)|t|^2
 +\frac{1536}{875}(1+8\chi^2)(1+5\chi^2/4)|w|^2\right].
$$
In the first term one must include the separated magnetic quadrupole and electric dipole that synthesize the incident solid 31. Horizon area production persists at the zero of the in-phase cubic susceptibility. [torque.wl](torque.wl) gives zero exact residuals for all the checks above, including the angular decomposition and the factor of one half.
