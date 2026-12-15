# How to compute the two radial coefficients

This is a guide to the exact recurrence and to the analytical statement it tests. The scripts use geometric units and a neutral seed mass of one unless a physical charge is indicated. To incorporate charge the stationary solution-generating map acts on all the incident fields and the measured moment. A second calculation [solves the charged equations directly](physical/direct.py).

## What the recurrence stores

Write $x=r-b$ on the seed, $u=ia$, $y=\cos\theta$, $S=1-y^2$ and $w=i\phi$. A stationary metric of signature $-+++$ gives an orbit metric $\gamma=f g+k\otimes k$, where $k=g(\partial_t,\cdot)$ and $f=-g_{tt}$. Define $Z=(\xi,\zeta)$ using the normalized Ernst potentials and $\eta=\mathrm{diag}(1,-1)$. The equations implemented in [electro.py](series/electro.py) use
$$
 h=1-Z^\dagger\eta Z,\qquad
 J_i=h^{-1}Z^\dagger\eta\,\partial_i Z,\qquad
 D^2 Z+2J^i\partial_i Z=0,\qquad
 {\rm Ric}_{ij}=2{\rm Re}\!\left(h^{-1}\partial_i Z^\dagger\eta\,\partial_j Z
                  +\bar J_i J_j\right) .
$$
Here $D$ is the orbit connection. A bar is continued from the corresponding real field. Amplitudes on separate complex Fourier legs are independent. In particular the two real channels are first complexified into four fields, so a bar never flips the chosen azimuth of a coefficient.

In the diagonal orbit chart the background is
$$
 \Delta=x^2-b^2-u^2,\quad {\cal A}=x^2-b^2-u^2y^2,\quad
 \gamma={\rm diag}({\cal A}/\Delta,{\cal A}/S,-\Delta S),\qquad
 Z=\frac{1}{x+uy}\binom{M}{Q}.
$$
For three amplitude labels, the product at a subset of labels J sums all terms from its ordered decompositions into disjoint subsets. Each unknown is solved after its proper subsets. [orbit.py](series/orbit.py) stores a field with leading power $x^k$ as $x^k S^{e/2}$ times a polynomial in $1/x,y,u,\log x$. Add one power of x per lower angular index and subtract one per upper angular index. The power bound on $1/x$ is the deficit D. Derivatives, metric inverses and all nonlinear expressions are computed in this quotient ring, with rational coefficients. A prefix through D is exact, since all corrections to the flat operator lower the power. The logarithm scale in the polynomial representation does not change the first logarithmic coefficient.

## Invert a single grade

At each remaining power k, the new fields first enter the flat linear equations. An angular harmonic of degree $\ell$ has $\lambda=\ell(\ell+1)$. Put $p=k+\partial_{\ln x}$. The scalar solve divides by $p(p+1)-\lambda$ on polynomials in $\ln x$. At a root its constant is free and its next coefficient is fixed by the source. Growth and decay roots are k equal to $\ell$ and $-\ell-1$. Keep both roots separate even if their coefficients are complex.

Use the round gauge in which the trace-free angular metric and the polar radial-angular components vanish. At $\ell\ge2$ the three gauge shifts are $2b_1,2c_1,a_1+p b_1$, invertible at every power, where $a_1,b_1,c_1$ are the radial, polar and axial displacement coefficients. On the remaining fields take
$$
 h_{xx}=x^k H Y,\quad h_{xA}=x^{k+1}P X_A,\quad h_{AB}=x^{k+2}K q_{AB}Y,
 \qquad X_A=(mY/S,S Y').
$$
Here $q_{AB}$ is the metric on the angular coordinates $(y,w)$, and labels H, P and K are local to this paragraph. If $A,B,C,D,E$ denote respectively the radial, polar mixed, axial mixed, angular trace coefficient and polar trace-free Hessian coefficient in the required Ricci tensor, one inversion is
$$
 H=-2E,\quad P=\frac{2C}{\lambda-2},\qquad
 K=E+\frac{2[D-(p+3)B]}{\lambda-2}.
$$
The leading flat Bianchi equations supply the remaining relations. The script uses an equivalent inversion, with a separate angular trace solve at $k=0$. Its check substitutes into every equation, including the rows unused in the inversion. [indicial.wl](indicial.wl) derives the radial, vector and angular rows directly from the varied Christoffel symbols. [The flat existence check](../transport/extreme/README.md) uses an independent method.

At any fixed order the required terms of the growth calculation end at $D=L-\ell$, with L the sum of the applied degrees. The full decay calculation goes to $D=L+\ell+1$. These bounds require any auxiliary homogeneous applied data at intermediate stages to have degree no higher than the sum of the corresponding incident degrees. More general data are described as separate incident waves. The [low-mode examples](../low_modes/BASIS.md) keep the prescribed first-order support terms, even when a higher-order output is itself free of dipole ambiguities.

## Why the first stationary log has no second residue

The following argument is for the ingoing stationary family. On the neutral seed use complete first-order future waves. Impose $|m_J|\ge2$ on the pair and output blocks. In the purely Maxwell third-order problem at zero background charge, the final Maxwell block may have $|m_J|=1$ since no metric perturbation is sourced there. The second-order block still has high weight. See [the separate Maxwell proof](../work/MAXWELL31.md).

1. The [signed reflection](../reflection/README.md) splits the stationary linear solutions into applied T and decaying D of odd and even parity under $(x,\mathbf n,Z)\mapsto(-x,-\mathbf n,-Z)$. Products TT and DD cannot create an applied log. A term from $T_iD_j$ could do so only at grade $n=i-j-\ell-1$. This would require rank $i-j-\ell=n+1$ supplied by the spin vector at a grade containing at most n copies. Thus neither growth nor any dependence of the decay log on the incident free decays is possible at quadratic order. For decay, TD is odd and DD would need $\ell=i+j+1+n$, again one rank too many. The rank argument can be implemented on Cartesian tensors before selecting an azimuth. Only the TT decay test remains. The independent [angular identities](../quadratic/general/PROOF.md) directly verify its cancellation on ingoing waves.

2. Before angular projection the stripped spin $-j$ equation in the ingoing chart is polynomial in r. Its stationary source is rational at quadratic order with possible radial poles only at $r=\rho_\pm=\pm uy$. At a generic point of either divisor the **normalized orbit fields** above are analytic, and the defining covector has norm $\gamma^{-1}(d(r-\rho_\pm),d(r-\rho_\pm))=1$. In local normal gauge each tangential Einstein or scalar equation has invertible normal second derivative. A meromorphic lower-order solution is analytic there modulo a meromorphic gauge. Indeed a logarithmic gauge coefficient would have to preserve both background potentials and the orbit metric. At nonzero azimuth their two gradients and the azimuthal Killing equation force that coefficient to vanish. An aligned zero-azimuth incident wave instead has the explicit regular reflected representative of the linear calculation. The new local constraint data can be solved along y since the induced inverse metric has $yy$ entry $S\Delta/{\cal A}^2\ne0$ there. The equations then give a meromorphic particular solution at the next order after returning to the original variables. At nonzero m all closed-form primitives can be taken with $\iota_{\partial_\phi}/(im)$.

3. Take the sum V of the two radial principal parts of these particular solutions of the *extreme-field* equation. The coefficient of $(r-\rho_\pm)^{-n-2}$ in the operator applied to $v(y)(r-\rho_\pm)^{-n}$ is $-2b\rho_\pm n(n+1)v$. It is nonzero at both axes for nonzero spin. At the equator a pole of the combined V in y would create an unmatched second angular derivative. The singularity is therefore removable. The operator preserves both polynomial and strictly proper functions of r, so subtracting the operator on V leaves a polynomial. On angular projection this gives
$$
 {\cal S}_{\ell j}={\cal L}_{\ell j}V_{\ell j}+(2\ell+1)\alpha_{\ell j} U_{\ell j}.
$$
Here the remaining polynomial particular has been included in V. Its Laurent derivative and the polynomial source both give zero $r^{-1}$ term against the monic polynomial adjoint. The [radial integral](../horizon/extreme/README.md) gives the resulting response. In particular the full first log multiplies the *past*-regular solution. Its difference from the future solution with the same applied data is a pure decay.

4. The quadratic growth test has already vanished. To repeat step 2 for the cubic field one needs the **lower metric and Maxwell potential** in a rational gauge. Choose the rational particular for both helicities in step 3. The Hertz map from the two radial branches has nonzero leading factors at both indicial roots, so the homogeneous discrepancies with a formal full solution can be corrected. In affine radial gauge the [transport equations](../transport/TRANSPORT.md) then have a rational fundamental matrix with inverse, with poles only at the two divisors. A single variation-of-constants integral gives rational fields plus two logs. Their local increments are pure gauge by the regular quotient argument, and the residual gauge generators have at most simple radial poles. Subtract the full gauge of each generator times its log. Terms differentiating the log are rational. The remaining representative is single valued and regular at the future horizon.

5. For precision at the equator, the two rational log coefficients are meromorphic in y. This follows by matching finitely many infinity coefficients of the independent radial templates $r^k\Sigma^{-N}\{1,\log(r-\rho_+),\log(r-\rho_-)\}$. The finite determinant is a nonzero constant times a power of y. The sum of the generators is smooth since it comes from a single outer contour. The equatorial principal part of $\Sigma^N$ times the gauge shift therefore contains no $\log r$, and for sufficiently large N is a polynomial in r. Subtract it divided by $\Sigma^N$ from the gauge shift, with a smooth angular multiplier having the required unit Taylor jet at zero and sufficient vanishing at the axes. This leaves a smooth angular gauge and introduces no new radial poles. The cleared numerator is a polynomial with regular angular coefficients. The resulting comparison with the original power gauge is log-free because the leading generator of any remaining gauge log would be a nonzero-weight symmetry. This supplies the lower representatives for the next step.

The proof concerns the first log. It iterates on any finite set of labels if every nonlinear subset has high weight, the fields are retarded at **every** lower order, and no proper subset carries a physical logarithm. At cubic order any homogeneous change of a pair field drops out by the quadratic theorem. At fourth order a freely inserted nonretarded pair decay can change the answer. For example, with $b=1,a=0$, four unit $22$ inputs and an extra unit $D_{6,4}$ on one pair change the independent $88$ log by $194176/4497129$. Thus absence of lower logarithms alone is insufficient. No all-order convergence in the amplitudes is required.

## Independent crossing tests

The response and growth pair through the conserved radial symplectic form. In the calculations with all high weights, the cubic growth A is independent of the linear decay data. Reflection excludes the one-decay term, and angular rank excludes the two-decay term. The homogeneous log before subtraction has complementary decay $-(dA)^\dagger D$ by symmetry of the first logarithmic variation of the flux. The [paired current](../bridge/FLUX.md) reduces to the diagonal Wronskian weights $\mu_{\ell m}=(2\ell+1)\int H_{\ell m}^2dy/2$. Thus, on complete retarded incidences $v_i$, the signed sum of four numbers $\langle K v_i,A(v_j,v_k,v_l)\rangle$ vanishes. The 50 quartets test this independent implication. The separate script **python flow/crossings.py** does it for the physical solid $(2,2),(2,2),(6,2),(6,-6)$ quartet at zero charge and $Q/M=3/5$, retaining the two-species and angular changes of basis. See [the work calculation](../work/WORK.md) for what the finite crossed coefficients measure.
