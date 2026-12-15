# Finite Wilson matching and a fixed-observable change of prescription

## Claim and boundary of the claim

At fixed physical drives and fixed subtraction length, a finite renormalization of the cubic worldline operator can shift its Wilson coefficient while keeping the lower two-point data and the full observables unchanged. This is stronger than changing a radial master variable. It is a conventional finite local counterterm freedom. It does not imply that a contact insertion is zero on shell, or that the value in a fully fixed scheme cannot be calculated.

Here we match the real 02 response in one specified post-Minkowskian subtraction and exhibit five other boundary prescriptions. A single projected measurement does not by itself separate every nonreciprocal retarded contribution from a three-leg conservative action. We therefore denote the matched boundary parameter by $C_{02}$. The numerical representatives below are not a matching to dimensionally regularized gravitational scattering.

## Projected exterior matching

Use $G=c=M=1,\ B=ia,\ H=\ln(r/2)$. The independent exterior solver uses $+---$, $U=(1-g_{tt})/2$, and the ingoing computation uses the opposite signature. Fix the nonrotating axes and $m=2$ probe at zero frequency. Write the free quadrupolar coefficient as $U_Q=3Q_{22}Y_{22}/(2r^3)$, $Y_{22}=(1-\cos^2\theta)e^{2i\phi}$. For a real local contact
$$
 O_3=M^7\chi^2 F_3,\qquad F_3=\mathrm{tr}E^3-\tfrac12(sEs)\mathrm{tr}E^2
$$
with s the spin axis and physical $Q=2\delta L/\delta E$, one unit of the coefficient changes $Q_{22}$ by $-16M^7\chi^2 g_0g_2$. The ingoing metric source convention is described in [RING.md](RING.md).

The fields are transformed to Boyer-Lindquist time and azimuth, and the polar mixed components and trace-free angular part are eliminated in Regge-Wheeler angular gauge. The stationary azimuthal factor is $e^{mB\int dr/\Delta}$, with primitive zero at infinity. All powers through the relevant order are retained. The homogeneous incident degree-four and magnetic degree-three mixed moments are set to zero in this basis. At mixed order there is no extra incident quadrupole. The normalized mixed mode in the ingoing solver's variables requires the subtraction
$$
 h_{pq}\ \longmapsto\
 h_{pq}-\left[\frac{628}{315} B+
 \left(\frac{32}{945}-\frac{16\pi^2}{9}\right)B^2\right] h_q .
$$
It is important to include the absorptive spin-linear descendant of $h_q$ in this change. The unnormalized $B^2pq$ coefficient of $g_{tt}$ in $-+++$ at $r^{-3}$ is $-81662528/2083725-1024H/45$. The extra term is $-(628/315)(32/15)$. Since $g_0g_2=4pq/3,\ B^2=-\chi^2$, the measured ratio in this convention is
$$
 \left.\frac{Q_{22}}{M^7\chi^2 g_0g_2}\right|_{\rm even}
  =\frac{22631216}{2083725}+\frac{256}{45}\ln\frac{r}{2M}
$$
to the retained spin order. Equivalently the metric coefficient in units of the contact is $C_{\rm metric}=-1414451/2083725$ at $2M$ with slope $\beta_C=-16/45$. This intermediate quantity includes the particular solution.

[point_match.py](solver/point_match.py) constructs the independent exterior metric order by order in inverse radius. It takes as data the complete matched linear multipoles in the same gauge, the absence of additional mixed higher incident moments, and the separate imaginary-order response. The latter is held fixed and cannot enter the real coefficient at the same inverse-radius power. It then fixes the **real** mixed contact by the Green prescription below. The exterior recurrence includes the ordinary mass and spin iterations. Every component of both linear fields agrees. At mixed order the difference down to $r^{-3}$ before adding the fitted boundary term is precisely the conformal quadrupole. Adding the boundary coefficient reproduces every metric component and logarithm in all six checks. The latter comparison is in a common angular gauge. The actual geometrical observable is described separately in [RING.md](RING.md).

The independent [BL checks](solver/bl_verify.py) test ten vacuum equations at each of twelve perturbative grades. The additional unit-contact test uses the exact static Schwarzschild mode
$$
 H_{\rm RW}=\tfrac58\Delta Q_2''(r-1),\qquad
 K_{\rm RW}=H_{\rm RW}+\tfrac54 Q_2'(r-1),
$$
where $Q_2$ is the real Legendre function of the second kind on $r>2$. Its leading $h_{tt}$ power is $r^{-3}$. This exterior mode need not be horizon regular. It is a test of the point insertion. The shift in either calibrated ring coefficient is $-48$ for one unit of C. The regular black-hole field does satisfy the future boundary condition.

## Why a finite counterterm is allowed

Consider the primitive cubic projection after the lower amplitudes have already been matched. In an orthonormal rest space take $X^i=\rho n^i$. The resonant static term is a conformal mass perturbation, whose flat trace-reversal has only a time-time component. In this scalar sector the harmonic linearized equation is $\nabla^2U=-4\pi T^{00}$. Let $\beta_Q^{ij}=2\partial(\beta_C O_3)/\partial E_{ij}$ with STF projection. It has the measured 02 component. For $\rho>0$,
$$
 U_{\log}=\frac{3}{2}\frac{\beta_Q^{ij}n_i n_j}{\rho^3}\ln(\rho/R_*),
 \qquad
 T^{00}_{\rm res}=\frac{15}{8\pi}\frac{\beta_Q^{ij} n_i n_j}{\rho^5}.
$$
This is a representative of the singular term in the formal point expansion, not a physical matter density in the Kerr vacuum. The coefficient follows from $\nabla^2(\rho^{-3}Y_2\ln\rho)=-5\rho^{-5}Y_2$. A free mass moment contributes $\tfrac12 Q^{ij}\partial_{ij}\delta^{(3)}(X)$ to the source. A change in extension can therefore be tested in exactly this normalization.

Take a proper transverse regulator length $\epsilon$, $z=\rho/\epsilon,\ t=z^4/(1+z^4)$, and
$$
 p_\lambda(z)=t+\lambda t(1-t)(2t-1)^2,\qquad |\lambda|\le1 .
$$
All these profiles increase from zero to one, have identical half-height radius, and use the same subtraction length $R_*$. The finite logarithmic moment relative to $\lambda=0$ is
$$
 c_\lambda=\int_0^\infty\frac{dz}{z}\,(p_\lambda-p_0)=\frac{\lambda}{12}.
$$
Taylor expanding a smooth test function, the monopole and dipole vanish by angular projection and the Hessian contributes $4\pi\beta_Q^{ij}\partial_{ij}/15$. Consequently the difference of the smeared sources tends to
$$
 \frac{c_\lambda}{2}\beta_Q^{ij}\partial_{ij}\delta^{(3)}(X).
$$
The ordinary gradient-extended Green integral for this source contains two radial parts, from radii below and above the observation radius. Apart from a removable incident field they give
$$
 U_{\rm point}=\frac{3}{2}\frac{\beta_Q^{ij} n_i n_j}{\rho^3}
 \left[\ln(\rho/R_*)+c_\lambda+\frac15\right].
$$
Here the lower integral is $\int_0^\rho p_\lambda(r/\epsilon)dr/r$. Its divergence $\ln(R_*/\epsilon)$ is subtracted. The outer integral is $\rho^5\int_\rho^\infty dr/r^6=1/5$.

### A covariant action-level construction

Use a regular external background metric to define the exponential map from the worldline $z(\tau)$, the Euclidean measure in its instantaneous rest space, and parallel transport of the velocity and spin. At $x=\exp_{z(\tau)}X$ form the electric STF projection of the Riemann tensor with the transported velocity and evaluate $O_3(x)$. It agrees with the Weyl version on a vacuum external solution. The off-shell Riemann choice fixes a Ricci contact convention and makes the static lapse variation $\partial_{\langle i}\partial_{j\rangle}\delta U$ at leading order.

For the extension of the resonant functional use
$$
 S_{\lambda,\epsilon}=
 \int d\tau\int\frac{d^3X}{4\pi\rho^3}
 p_\lambda(\rho/\epsilon)\,W_{\rm out}(\rho)\,\beta_C O_3(x).
$$
The common smooth cutoff $W_{\rm out}$ is one near the line and vanishes outside a normal neighborhood. The rest-space angular integral is rotationally invariant. This is a subtraction for the short-distance singularity of the projected sector. The remainder of the metric action is unchanged. No continuation of the literal Kerr metric through the origin is used. One evaluates the distribution on smooth external fields of the matched theory.

Away from the cutoff, varying the two-derivative lapse term in the cubic action gives
$$
 T^{00}_{\rm res}=\frac{\beta_Q^{ij}}{8\pi}
        \partial_{ij}(p_\lambda/\rho^3),
$$
which reproduces the previous exterior residue since
$\partial_{\langle ij\rangle}\rho^{-3}=15n_{\langle i}n_{j\rangle}\rho^{-5}$.
The derivatives on the regulator matter. Convolution of $p_\lambda/(4\pi\rho^3)$ with the Newtonian Green function gives
$(\ln(\rho/R_*)+c_\lambda+1)/\rho$ in the overlap, up to a constant determined by the outer cutoff. Two STF derivatives change the $+1$ to $-1/3$ in the quadrupolar potential. Thus the two procedures differ by a finite local term even at identical scales.

More generally, on any smooth external configuration
$$
 \lim_{\epsilon\to0}(S_{\lambda,\epsilon}-S_{0,\epsilon})
 =c_\lambda\beta_C\int d\tau\,O_3(z).
$$
This follows by changing variables to $X=\epsilon Z$ and dominated convergence. The difference is integrable at both ends. In the flat local plane-wave test the residual form factor is bounded by $|\lambda|\pi|\mathbf k|^2\epsilon^2/96$, using $|1-\sin t/t|\le t^2/6$ and $\int_0^\infty z(p_\lambda-p_0)\,dz=\lambda\pi/16$. Hence the finite change is local for fixed asymptotic momenta. The compensating transformation is
$$
 \boxed{C_\lambda=C_0-\beta_C c_\lambda=C_0+4\lambda/135,\qquad D_\lambda=D_0 .}
$$
It preserves the full matched action at the order under consideration. Its gravitational variation, spin variation and changes of any associated charges cancel together. The primitive cubic term starts with three external curvatures and introduces no lower-order two-point insertion. This freedom shifts $C-2D$ as well as C. A common regulator for all operators is a possible additional convention.

This is not an equation-of-motion zero. For example take three transverse-traceless incident or outgoing perturbations of frequencies $\omega,\omega,-2\omega$ at a heavy worldline. The first two propagate on the z axis with polarization diag(1,-1,0). The third propagates on the x axis with polarization diag(0,1,-1). The spin axis is z. With electric amplitudes $\omega_i^2 e_i/2$, the mixed variation of $F_3$ is $4\omega^6$. The variation of the regulated functional cancels the coefficient shift on this nonzero scattering contact. The argument at arbitrary fixed momentum is the distributional identity above. It holds at a fixed observable, with no need to rotate the measuring axes or change the tidal calibration.

## The six checks and their interpretation

Set $R_*=2M$. In the point prescription all ordinary nonresonant powers are solved by the exterior hierarchy. The finite homogeneous coordinate at the mixed resonant mass entry is assigned to the displayed particular Green solution and an independent real boundary moment. All lower multipoles, as well as the imaginary part of the response, are held fixed. The two representatives are
$$
 \begin{aligned}
 C_{02}^{\rm differentiated\ source}(\lambda)
 &=C_{\rm metric}-\beta_C(1/5+c_\lambda)
 =-\frac{50651}{83349}+\frac{4\lambda}{135},\\
 C_{02}^{\rm action}(\lambda)
 &=C_{\rm metric}-\beta_C(-1/3+c_\lambda)
 =-\frac{1661411}{2083725}+\frac{4\lambda}{135}.
 \end{aligned}
$$
The action prescription is lower by $128/675$. The coefficient in the **sum** of the boundary and point contributions is identical in all cases, as checked at $\lambda=0,1,-1$ for both prescriptions. The point matching explicitly refers to the 02 projection. Its equivalence to any predetermined irreducible three-graviton Wilson number would require a complete scheme conversion and the retarded versus conservative projection. This is one reason the metric value, the cyclic degree-continuation value, the two representative boundary parameters and the two geometric readouts must be kept distinct.

The generic freedom of local extension is familiar in the [local distributional approach to renormalization](https://arxiv.org/abs/math-ph/9903028). The profile and angular computation above is specific to this classical tidal projection and does not use a quoted numerical coefficient from that framework. The [Kerr scattering match through fifth order in G](https://arxiv.org/abs/2611.31377) fixes lower-curvature interactions in a different prescription. It does not supply the three-curvature subtraction used here.
