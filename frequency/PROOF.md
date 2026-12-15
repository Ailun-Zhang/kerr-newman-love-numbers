# A mixed symplectic flux and its source dependence

## 1. Measurement

Use vacuum Einstein gravity with action $+\int \sqrt{-g}\,R/(16\pi)$, signature $(-+++)$, $G=c=1$, and $e^{im\phi-i\omega t}$. Set $M=1$. To restore units use $r/M,\ t/M,\ X=\chi=J/M^2,\ w=M\omega,\ E=M^2 E_{\rm phys},\ Q=Q_{\rm phys}/M^3$ in the dimensionless formulae. The symplectic flux here is per dimensionless time, with the overall action unit $M^2$ divided out.

Let $s=\hat z$, $e_\pm=(1,\pm i,0)$, $T_0=3ss^t-I$, $T_{\pm1}=se_\pm^t+e_\pm s^t$, $T_{\pm2}=e_\pm e_\pm^t$. The source convention is $h_{tt}=r^2 n^t E n+\cdots$, with $E_i=g_iT_{m_i}$. The leading mass-quadrupole tail is $3 n^t Q n/r^3$. Nonzero $m$ modes have $T_m:T_{-m}=4$. We use bilinear contractions on signed modes and recover real fields by adding conjugate modes.

| Leg | $m$ | $w$ | $d=w-mX/4$ |
|---|---:|---:|---:|
| Anchor $A$ | 1 | $p$ | $p-X/4$ |
| Probe $B$ | 1 | $q$ | $q-X/4$ |
| Probe $R$ | −2 | $-p-q$ | $-p-q+X/2$ |

In this table $q$ denotes a signed frequency, never the quadrupole. Assume $pq\ne0$. Count $X,p,q$ together as small with fixed ratios. The pole terms in the metric preclude uniform continuation through an $m=1$ zero-frequency limit. The detunings use the leading Kerr horizon rate $M\Omega_H=X/4+O(X^3)$.

Take the derivative with respect to $g_A$ of the radial symplectic flux of the two retarded variations $B,R$, evaluated at zero source. Fix the external axes, spin branch and incident normalization below. Equivalently use the coefficient of $g_Ag_Bg_R$. We order the variations as $B,R$ and take the outward radial current
$$
16\pi\,\omega^r(B,R)=
 \delta_B(\sqrt{-g}\,g^{ij})\,\delta_R\Gamma^r_{ij}
 -\delta_B(\sqrt{-g}\,g^{ri})\,\delta_R\Gamma^j_{ij}
 -(B\leftrightarrow R).
$$
This is a density. Its angular integral is radially constant by the linearized equations on the perturbed background. The total Fourier frequency and azimuthal number vanish. The code also differentiates the angular integral in $r$ and checks the result identically.

The weak-field symplectic convention is $\Theta=Q:\delta E/2$. One can fix both the factor and sign directly. The leading radial pairing of $r^2$ with $r^{-3}$ is $r^2(r^2\partial_r r^{-3}-r^{-3}\partial_r r^2)=-5$. The average of $(n^t E n)(n^t Q n)$ is $2E:Q/15$. With the tail multiplier 3 and $4\pi/(16\pi)$ this gives $-E:Q/2$ for a source variation followed by a decaying variation. The independently evaluated linear retarded current below fixes the same sign.

## 2. The solution and the lower spin

Use ingoing coordinates $v,r,z=\cos\theta,u=i\phi_{\rm in}$ for the equation solve. The angles continue analytically, with the physical integration measure $dz\,d\phi$. Introduce $\epsilon=i\,\tau$, so $ia=\epsilon X,\ i\omega=\epsilon w$ at $M=1$. The two source amplitudes in each solve are independent nilpotents. At grade $(j,b,c)$, the time derivative contributes $-(b w_1+c w_2)$ times the preceding slow grade. The two separate runs carry $(A,B)$ and $(A,R)$. Every metric component, including the anchor-dependent variation of the connection and determinant, enters the current.

A scalar mode uses $(1-z^2)^{|m|/2}e^{mu}$ times the monic associated-Legendre polynomial with that factor removed. For $\ell=2$ these give $Y_{21}=z\sqrt{1-z^2}\,e^{i\phi_{\rm in}}$ and $Y_{22}=(1-z^2)e^{2i\phi_{\rm in}}$. The code seeds $h_{vv}\sim-2r^2Y_{2m}$ per internal amplitude. Thus the three internal amplitudes for $A,B,R$ are $-g_A,-g_B,-g_R/2$.

[driven.py](solver/driven.py) expands the inverse metric, Christoffel symbols and Ricci tensor. [radial.py](solver/radial.py) uses monomials at the first two grades. At degree two the basis admits $\log(r/2)$, $\operatorname{Li}_2(1-r/2)$ and products of bounded weight, including regular differences divided by powers of $r-2$. Higher-weight primitives are allowed in intermediate columns. The code checks removability at $r=2$, full column rank for the completed solves, and the unreduced Ricci equations. The tracked branch is future regular. Time-reversed or arbitrary homogeneous additions are outside this prescription.

The axial dipole requires a further constraint. In the angular basis $X_A=(mY/(1-z^2),(1-z^2)\partial_zY)$, the static homogeneous branch $h_{vA}=\beta X_A/r$ has no equation for its coefficient at the grade where it appears. Project the curl of $R_{vA}+(1-2/r)R_{rA}$ onto $\ell=1$ at the **next** grade and multiply by $r^2$. A unit dipole at the previous grade changes this constraint by $3w$. The single-tide solutions for $|m|=1$ have
$$
\beta_0=0,\qquad
\beta_1=\frac{4X}{5}+\frac{2mX^2}{w},\qquad
\beta_2=\frac{88Xw}{15}+\frac{10mX^2}{3}.
$$
The $4X/5$ piece is specific to the unnormalized EF component. The pole is the precession of the transverse spin. The last formula uses the cubic Kerr coefficient $g_{vu}^{[3]}=2X^3 z^2(1-z^2)/r^3$. It is essential to insert $\beta_2$ **before** solving the mixed degree-two field. For example $X=4,\ w=1,\ m=1$ gives $384/5$. An arbitrary zero at this step would leave a spurious real current even at synchronization.

The same next-grade procedure fixes the two lower mixed dipole coefficients when the output is $m=-1$. Its last homogeneous dipole is set to zero. An $\ell=1$ change there would pair at this order only with a zeroth-order $\ell=2$ mode, whose angular integral vanishes. It also cannot change the mixed $h_{tt,\ell=2}$ at that grade.

## 3. The incident field

The source chart uses the nonlogarithmic $r^2$ coefficient of the electric $\ell=2$ field in Boyer–Lindquist coordinates with Regge–Wheeler angular gauge. Set $H=\log(r/2)$, $f=1-2/r$, and measure the coefficient of $H^0$. In changing the EF field to this chart, the first-grade phase is
$$
\tfrac12 m X\log f-w[r+2H+2\log f].
$$
The Jacobian and phase are expanded through degree two. The gauge transformation keeps the time derivative in each Lie derivative. The polar angular shifts, the tracefree angular metric and the $\ell=1$ axial radial shift are removed. At first degree the angular integration constant is $2X$ on each linear $|m|=1$ leg in the code's basis. This cancels the next-grade solid rotation. The gauge retains no free boundary rotation. [bl.py](solver/bl.py) checks the transformed Ricci tensor in the far expansion. No arbitrary boost of a normal frame is used to assign a spin.

Let $G=-[r^2 H^0]h_{tt,\ell=2}/2$ in the internal amplitudes. Each linear $G_i=1+4w_i\epsilon+O(\epsilon^2)$. Mixed $G_{AB}$ and $G_{AR}$ start at order $\epsilon$, with coefficients
$$
A_f=\frac{263X}{105}+\frac{40(p+q)}7,\qquad
A_r=-\frac{526X}{105}-\frac{160q}{7}.
$$
An applied pure quadrupole therefore requires subtracting the corresponding homogeneous output mode in each mixed solution. The linear normalization factors multiply to unity through first order because $p+q+w_R=0$. There is no independent magnetic octupole drive. A mixed $\ell=4$ growing coefficient at degree one has no overlap with $\ell=2$ at zeroth or first degree. A single spin insertion can change $\ell$ by at most one. No static mixed $\ell=4$ incident term is present. These angular selection statements apply to this projection.

## 4. Current identity

Define $W_j$ to be the coefficient of $\epsilon^j$ in the sphere **average** of $16\pi\,\omega^r$, per unit internal amplitudes. The linear pair at $m,-m$, in that order and with opposite frequencies, gives
$$
 W^{\rm lin}_0=W^{\rm lin}_2=0,\qquad
 W^{\rm lin}_1=\frac{512}{45}d_m
 \begin{cases}1,& |m|=1,\\4,& |m|=2.\end{cases}
$$
This agrees with $Q_{\rm lin}=i\lambda d_m E_m$ at leading order, $\lambda=32/45$. Indeed the physical linear flux is $4i\lambda d_m$ for either nonzero $|m|$, from the STF contraction. At degree one the nonzero $m=1$ spin pole enters the dipole, and cannot alter this linear quadrupole projection.

The mixed answer has $W_0=0$ and
$$
 W_1=\frac{512}{315}
 \left(104p+208q-134X+\frac{7X^2}{p}
       +\frac{14X^2}{q}-\frac{28Xp}{q}\right).
$$
The raw second coefficient contains the induced incident amplitudes. Combining the two lower linear pairings gives
$$
\begin{split}
W_2 &= W^{\rm raw}_2-\frac{512}{45}[-4 A_f d_R+A_r d_B]\\
    &=-\frac{4096}{27}\, d_A(d_B-d_R).
\end{split}
$$
For instance $X=4,p=1$ gives $4A_f+A_r=4504/105$. The entire raw $(2306048/4725)(q-1)$ is then the incident correction.

The three internal-amplitude factors multiply to $-1/2$. The angular integral of the action density contributes another $1/4$, and $\epsilon^2=-\tau^2$. The real physical trilinear coefficient of the integrated flux is consequently
$$
\boxed{\Omega^{[2]}_{A;B,R}=W_2/8=-\frac{512}{27}d_A(d_B-d_R).}
$$
The order-one coefficient is $-i W_1/8$. These signs refer to the stated ordering and outward orientation.

### Why the finite grid suffices

At fixed grade the Schwarzschild radial matrix is independent of $X,p,q$. Its basis, resonance conditions and regularity prescription are fixed. First-degree derivatives supply powers of $X,p,q$. The only frequency divisions come from the dipole constraints. Each single $|m|=1$ field through degree two carries at most one inverse frequency, by the displayed linear dipoles. No such pole occurs on the $m=-2$ leg. For clarity the degree-three constraint itself can be certified before using its simplified formula. Before its final division by $w$, the single-mode source contains at most $1/w$. Multiplication of the proposed identity by $w^2$ reduces it to a homogeneous polynomial of degree at most four in $X,w$, checked at more than five distinct ratios for $m=1$. Reversing the azimuth and spin supplies $m=-1$.

For the $AB$ solution the worst denominator is $p q$. For $AR$, two successive mixed dipole constraints divide by $-q$, giving at worst $p q^2$. Each term contains each source leg once. Multiplying by the remaining $B$ variation can therefore give at worst $p q^3$ in the trilinear current. The incident-amplitude correction obeys the same bound. After multiplication by $p q^3$, the differences from the proposed identities are homogeneous polynomials of degree at most six. The same argument bounds the first-degree amplitude identities and $W_1$. The solution matrices have no parameter-dependent entries at this stage. All upper and lower boundary choices in the radial solves are linear.

Set $p=1$ by homogeneity and evaluate at $X=0,\ldots,6$, $q=1,\ldots,7-X$. At $X=0$ a polynomial of degree at most six in $q$ with seven distinct zeros vanishes identically. Factor out $X$ and repeat at $X=1$ with six zeros, then continue. This proves the rational identities in the stated perturbative system. The six further signed-frequency evaluations in [grid.json](grid.json) are independent checks. Each row holds $(W_0,W_1,W^{\rm raw}_2,A_f,A_r,W_2)$. [regenerate.py](regenerate.py) also checks three additional rays with a second evaluation of the current in BL coordinates. No fitted floating-point coefficient enters this argument.

## 5. What can change at fixed exterior physics

Let $\mathcal T_{ij}$ denote the coefficient of $T_{m_i+m_j}$ in $Q^{(2)}/(2g_i g_j)$, with distinct input variations even for identical modes. The radial pairing determines the antisymmetrized response $4(\mathcal T_{AB}-\mathcal T_{AR})=\Omega_{A;B,R}$ when $Q/2$ is the momentum conjugate to the applied quadrupole and lower sectors are included in the pullback. This projection alone does not give either term separately.

For example write the two-derivative part of $Q/2$ as
$$
 a_1\{E,D^2 E\}_{\rm STF}+a_2[(DE)^2]_{\rm STF},\qquad
 D=\partial_t-\frac{X}{4}R_s,\quad R_s T_m=-im T_m.
$$
Here braces denote an anticommutator. In both channels $\{T_i,T_j\}_{\rm STF}=2T_{m_i+m_j}$, and $D_i=-i d_i$. The difference of the $\mathcal T$'s is $2(a_1-a_2)d_A(d_B-d_R)$. If represented in this form, the source chart above gives
$$
 a_1-a_2=-64/27=-(75/16)\lambda^2.
$$
This is a projection of the full retarded response. It includes the effects of lower fields.

### A local canonical change of source variables

Use dimensionless $U=Q-Q_{\rm Kerr}$, where $Q_{\rm Kerr}$ is the unperturbed permanent moment in the chosen spin ensemble. In the tidal sector take momentum $P=Q/2$ and the generating Hamiltonian
$$
 G_\alpha=\frac{\alpha}{2}\operatorname{tr}(E U^2).
$$
At quadratic order in the perturbations its canonical flow gives
$$
 E'=E+\alpha\{E,U\}_{\rm STF},\qquad
 Q'=Q-\alpha[U^2]_{\rm STF}.
$$
The factor of two in $U=2P-Q_{\rm Kerr}$ is essential. The generator is a local parity-even and time-even rotational scalar. The contractions can be made in an orthonormal rest frame with the spatial projector. It changes neither the zero-source background nor the linear response. At the orders displayed, a treatment of $Q_{\rm Kerr}\propto S_{\langle i}S_{j\rangle}$ as spin-dependent gives a spin Poisson variation of order $S^2 E U=O(\tau^3 E^2)$, beyond the calculation. The generator respects the total rotation moment. Its effect here requires no tilt of the prescribed axes. This is a change of the boundary variables used for matching. If the growing BL coefficient is held as the experimental control, its relation to $E'$ must be transformed as well.

On the linear solution $U_i=i\lambda d_i E_i+O(\tau^2)$. At fixed primed input the two contributions to the force are the explicit change of $Q$ and the change of the argument of $Q_{\rm lin}$. Together they give
$$
 \delta\mathcal T_{ij}^{[2]}=\alpha\lambda^2
 \big[d_i d_j+(d_i+d_j)^2\big].
$$
Thus
$$
 W'_2=W_2+64\alpha\lambda^2 d_A(d_B-d_R).
$$
The choice $\alpha=75/16$ sets $W'_2=0$ throughout this projection. The identical physical tangent vectors now have additional mixed source components $2i\alpha\lambda(-d_R)$ and $2i\alpha\lambda(-d_B)$ in the two slots. Their linear pairings contribute
$$
 (2i\alpha\lambda(-d_R))(4i\lambda(-d_R))+
 (2i\alpha\lambda(-d_B))(4i\lambda d_B)
 =8\alpha\lambda^2(d_B^2-d_R^2).
$$
Adding this term to $W'_2/8$ restores $W_2/8$ exactly. This test distinguishes a change of chart from a change of the experiment. The canonical map shifts the coefficient assigned to this tensor even while the pulled-back flux is fixed. It does not establish equivalence to every prescription for potential-mode subtraction in a binary.

### The potential remains unconstrained by this skew

At fixed spin one can add a local boundary primitive
$$
 \Lambda_\gamma=\gamma X^2
 \big[\operatorname{tr}E^3-\tfrac12(s^t E s)\operatorname{tr}E^2\big].
$$
The corresponding change $\Theta\mapsto\Theta+\delta\Lambda_\gamma$ leaves $\delta\Theta$ invariant. It shifts the real $02$ component of $Q/(2g_0g_2)$ by $-8\gamma X^2$. In a matching calculation the exterior contribution must be adjusted oppositely to preserve the full force. This illustrates exactly what the symplectic measurement cannot determine. A finite conservative $C$ requires a separate prescription for that primitive, a physical reference, and a match to the same measured quantity. No absolute value or vanishing of $C$ is inferred here.
