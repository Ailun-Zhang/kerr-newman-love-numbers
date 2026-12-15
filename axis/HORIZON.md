# Horizon data of arbitrary regular axisymmetric anchors

**Result.** Start with the neutral Kerr seed of mass $b>0$, spin length $a$, $d^2=b^2-a^2>0$. Take a first-order superposition of the stationary, axisymmetric, horizon-regular outgoing-radiation-gauge modes in [the general vertex conventions](../quadratic/general/PROOF.md). Allow gravitational degrees $\ell\ge2$ and Maxwell degrees $\ell\ge1$. Keep the reflection-symmetric real family, with even-degree electric and odd-degree magnetic amplitudes. No independent mass, spin, charge, NUT, time rescaling or rigid rotation mode is added. The horizon in this Killing chart has
$$
 \delta\mathcal A_H=\delta\kappa_H=\delta\Omega_H=\delta J_H
 =\delta Q_H=\delta P_H=0 .
$$
Here $P_H$ is magnetic charge. The seed electromagnetic field has zero stress to first order about vacuum. With the pole and twist gauge fixed below, the same equalities hold after the stationary electric charging transformation, with $J_H$ the **total** horizon angular momentum, including its electromagnetic term.

In nonrotating buffer axes the shift is consequently the rotation needed to remove the rigid dipole. If $\phi_{\rm nr}=\phi+\Omega_{\rm fr}t$ and the time is also rescaled by a perturbative constant, then
$$
 \kappa_K\delta(\Omega_H^{\rm nr}/\kappa_H)
 =\delta\Omega_H^{\rm nr}-(\Omega_K/\kappa_K)\delta\kappa_H
 =\Omega_{\rm fr}.
$$
This result concerns the near-zone comparison and the chosen field family. Determining $\Omega_{\rm fr}$ from a general set of physical applied multipoles is a separate calculation.

## 1. Notation and regular radial branch

For the seed calculation use $+---$, $u=ia,\ y=\cos\theta,\ \psi=i\widetilde\phi,\ S=1-y^2,\ t_\theta=\sqrt S$. Set
$$
 \Delta=r^2-2br-u^2,\quad A_r=r^2-u^2,\quad
 \Sigma=r^2-u^2y^2,\quad
 R=b+d,\quad A=R^2-u^2,\quad \Sigma_H=R^2-u^2 y^2 .
$$
The horizon generator in ingoing coordinates is $\chi=\partial_v+(u/A)\partial_\psi$, with physical $\Omega_H=a/A,\ \kappa_H=d/A$. The physical axial vector is $i\partial_\psi$. The analytic angular coordinate changes the coordinate determinant to $+\Sigma^2$, while the physical area factor in the $v,r,y,\widetilde\phi$ coordinates is $\Sigma$.

For $H=H_\ell(y)$ proportional to $P_\ell(y)$, $\lambda=\ell(\ell+1)$, write
$$
 J=S H_y,\qquad G=2yJ-\lambda S H=S^2 H_{yy}.
$$
The angular relations needed in the proof are
$$
 J_y=-\lambda H,\qquad G_y=(2-\lambda)J,\qquad
 J=O(S),\quad G=O(S^2).
$$
The symbol J without a subscript in this calculation is an angular function, distinct from $J_H$.

With $x=(r-b)/d$ the regular radial functions are proportional to
$$
 U=\Delta^2 P_\ell''(x),\qquad P=\Delta P_\ell'(x).
$$
Here the derivatives of the Legendre polynomial are in x. Primes on U and P below are in r. The identities $[(x^2-1)P_\ell']'=\lambda P_\ell$ and $[(x^2-1)^2P_\ell'']'=(\lambda-2)(x^2-1)P_\ell'$ prove both radial equations. These modes obey $U(R)=U'(R)=P(R)=0$. Only $c_g=U''(R)$ and $c_e=P'(R)$ enter below. In monic normalization, with $L_\ell=2^{-\ell}\binom{2\ell}{\ell}$,
$$
 c_g=d^\ell(\ell+1)(\ell+2)/L_\ell,\qquad
 c_e=d^\ell(\ell+1)/L_\ell .
$$

## 2. The gravitational Komar primitive

Take either helicity $\epsilon=\pm1$. Define $z=r-\epsilon u y,\ w=r+\epsilon u y$ and the covectors
$$
 N=(1,0,0,uS),\qquad B=(-\epsilon u,0,\Sigma/S,\epsilon A_r).
$$
The unnormalized metric of the general vertex has the coordinate form
$$
 h=\frac{1}{w^2}\left[D_{NN}NN+D_{NB}(NB+BN)+D_{BB}BB\right],
$$
$$
\begin{split}
 D_{NN}&=U\left[\lambda(\lambda-2)H-2\epsilon u(\lambda-2)J/z\right],\\
 D_{NB}&=(U'-U/z-U/w)(\lambda-2)J
       -\epsilon u(1/z-1/w)G U',\\
 D_{BB}&=G(U''-2U'/z).
\end{split}
$$
Products are ordinary dyads. In the null frame of the cited convention $N(e_0)=1,\ B(e_0)=N(e_{\rm opp})=0,\ B(e_{\rm opp})=-2z/t_\theta$. These pairings reproduce all three lower-frame components including their factors of two.

At the horizon $N(\chi)=\Sigma_H/A$ and $B(\chi)=\epsilon u(r^2-R^2)/A$. Only the BB term survives at $r=R$. Therefore
$$
 h_H(\chi,\cdot)=0,\qquad \partial_r h(\chi,\chi)|_H=0.
$$
The same surface and generator solve the linear Killing-horizon equations. The norm derivative relation gives $\delta\kappa=0$. The cross-section trace is zero because the restriction of B is null in the complexified two-metric,
$$
 -\frac{S}{\Sigma_H}h_{yy}+\frac{\Sigma_H}{A^2 S}h_{\psi\psi}=0.
$$
This gives fixed area pointwise, without assuming that the intrinsic shape is unchanged.

Let $m_\psi=\partial_\psi$. At the horizon $g^{r\mu}=-(A/\Sigma_H)\chi^\mu$, $g^{vy}=0$, and $\delta g^{r\mu}=0$. In the variation of $\Sigma(dm_\psi^\flat)^{vr}$ the determinant term vanishes by tracelessness. The term from $\delta g^{v\mu}$ also vanishes, since $\iota_\chi dm_\psi^\flat=-d(\chi\cdot m_\psi)$ has no tangent component and $\delta g^{vr}=0$. Thus, with z and w now evaluated at R,
$$
\begin{split}
 \delta[\Sigma(dm_\psi^\flat)^{vr}]_H
 &=\frac{A^2}{\Sigma_H}\partial_r h(\chi,m_\psi)|_H\\
 &=\frac{A^2 c_g}{w^2}
       \left[\epsilon(\lambda-2)J+\frac{2uG}{w}\right]\\
 &=-\epsilon A^2 c_g\,\partial_y\!\left(\frac{G}{w^2}\right).
\end{split}
$$
In the second line the two G terms combine using $2uR-u\Sigma_H(1/z-1/w)=2uz$. The primitive vanishes at both poles. Therefore $\delta J_H=0$ for each helicity separately, and hence for any real superposition. The normalization from $i\partial_\psi$ and the Komar prefactor cannot change a zero. The vacuum Smarr relation then gives $\delta M_K=0$ for the time charge in this chart.

The apparent factors $1/S$ in B are harmless. The angular metric has $h_{yy}=O(1), h_{y\psi}=O(S), h_{\psi\psi}=O(S^2)$ near either axis. The remaining azimuthal component $h_{v\psi}=O(S)$. The modes introduce neither a conical defect nor a time-string singularity.

## 3. Maxwell charge and gauge

For the same helicity the unnormalized potential is
$$
 A_v=-\frac{\lambda H P+\epsilon u J P'}{z},\qquad A_r=0,\qquad
 A_y=-J(wP'-P)/S,\qquad A_\psi=uS A_v-\epsilon S A_y .
$$
An exact identity is
$$
 A_r^{\rm geom} A_v+u A_\psi=-(\lambda w H+\epsilon uJ)P ,
 \qquad A_r^{\rm geom}=r^2-u^2.
$$
It is divisible by $\Delta$ and yields $A(\chi)=0$ at the horizon. There,
$$
 (A_\psi)_H=\epsilon A c_e J/z .
$$
The potential is smooth at either pole and $A_\phi=i A_\psi$ vanishes there. Thus its magnetic flux vanishes. For the electric flux, axisymmetry and stationarity give
$$
\begin{split}
 [\Sigma F^{vr}]_H
 &=\frac{A^2}{\Sigma_H}\partial_r(A_v+u A_\psi/A)|_H\\
 &=A c_e\,\left(-\frac{\lambda H}{z}+\frac{\epsilon u J}{z^2}\right)
 =A c_e\,\partial_y\!\left(\frac{J}{z}\right).
\end{split}
$$
The terms in $P''$ have canceled. Since $J=O(S)$, the net electric charge is zero for each helicity. In the real $\ell=1$ magnetic combination, taking $H=y,\ P=\Delta$, the Killing components of $(A_+-A_-)/(2i)$ coincide with the charge-free Wald field $m^\flat+2a K^\flat$ in the mostly-plus convention, of uniform magnetic strength two.

## 4. Endpoint data, parity and the charged horizon

Switch to the real $-+++$ convention of [the charging proof](../quadratic/charging/CONVENTIONS.md), without changing the real Maxwell one-form. Use the orientation $dv\wedge dr\wedge d\theta\wedge d\widetilde\phi>0$. Write $K=\partial_v,\ m=\partial_{\widetilde\phi},\ k=K^\flat$. The potentials are
$$
 d\Phi=\iota_K(F+i*F),\qquad
 d\mathcal E=\iota_K(dk+i*dk)-2\bar\Phi\,d\Phi,\qquad
 \mathcal E=-K^2-|\Phi|^2+i\tau .
$$
Reflection $y\mapsto-y$ pulls each helicity into its opposite times $(-1)^\ell$. This follows directly from $J(-y)=(-1)^{\ell+1}J(y)$, $G(-y)=(-1)^\ell G(y)$, and reflection of the covectors. Thus the real sum of the two helicities at even degree and the real difference divided by i at odd degree are reflection invariant. The orientation changes sign. Set $\operatorname{Im}\Phi=\tau=0$ on the equator. Both are then odd. Take $\operatorname{Re}\Phi=-A_v$ in the regular gauge above, without an extra constant. A constant electric potential shift before charging would change the lower-mode convention.

On a regular invariant horizon the pullbacks of $\iota_\chi F,\iota_\chi *F,\iota_\chi dk,\iota_\chi *dk$ vanish. For the linear seed fields this follows from $A(\chi)=0$, $K\cdot\chi=0$ there and the null intersection identity for the dual. On a real electrovac Killing horizon it also follows from regularity and the horizon field equations. On a horizon sphere, writing $\varphi=\operatorname{Re}\Phi,\ \psi_m=\operatorname{Im}\Phi$, one obtains
$$
 \varphi=\varphi_N+\Omega A_\phi,\qquad
 \partial_\theta\psi_m=\Omega(*F)_{\theta\phi},\qquad
 \partial_\theta\tau=\Omega(*dk)_{\theta\phi}
    -2(\varphi\,\partial_\theta\psi_m-\psi_m\,\partial_\theta\varphi).
$$
Integrating from north to south using odd imaginary potentials and a smooth, string-free gauge gives
$$
 \psi_{m,N}=-\Omega Q_H,\qquad
 \tau_N=2\Omega\left[\kappa\mathcal A_H/(4\pi)+2\Omega J_H+Q_H\varphi_N\right].
$$
Here $J_H=J_K+\int_H A_\phi *F/(4\pi)$, with $J_K=\int_H *dm^\flat/(16\pi)$. For clarity, integrating the last parenthesis in the differential equation gives $2\Omega Q_H\varphi_N+4\Omega^2J_{\rm em}$. The remaining term uses $-\int_H*dk/(8\pi)=\kappa\mathcal A_H/(4\pi)+2\Omega J_K$. This is why dropping the electromagnetic angular momentum is generally incorrect.

At each pole $K=\chi$ is null. The previous results imply for the neutral seed
$$
 \Phi_N=0,\qquad \mathcal E_N=i a/R
$$
through first order in all allowed anchors. In particular no separate integration of a high-degree twist potential is needed. These are north-pole values on the **future horizon**, not a claim about entire axis potentials.

Put $c=M/b,\ s=Q/b,\ c^2-s^2=1$ and $D=[1+c+(1-c)\mathcal E+2s\Phi]/2,\ C=|D|^2$. By the regular stationary charging map, $g'=C L^*g,\ L=1+K\otimes\beta/C,\ \beta(K)=1-C$. The two-form $d\beta$ is the real combination of $dk,*dk,F,*F$ displayed in the charging proof, and its contraction with $\chi$ pulls back to zero. A stationary, axisymmetric primitive can be chosen locally about the entire regular future horizon. In a spherical collar reflection preserves the closed base two-form but reverses the sphere orientation, so the only possible sphere period vanishes. The axial average of a regular primitive is regular and invariant. The argument does not require a global bifurcation-sphere extension or a choice at a distant material source.

Cartan's identity gives constant $\beta(\chi)$ on the horizon. Evaluating at a pole gives $1-\beta(\chi)=C_N$. Consequently
$$
 \Omega'=\frac{\Omega}{C_N},\qquad
 \kappa'=\frac{\kappa}{C_N},\qquad
 \mathcal A'_H=C_N\mathcal A_H .
$$
Indeed $L(K+\Omega' m)=\chi/C_N$ on the horizon. The derivative of the squared norm receives no extra contribution from varying the coefficient of K, since $g(K,\chi)=0$. The transformed normal one-form has factor $C/C_N$. On a spatial section modulo $\chi$, the axial direction gains a factor $C_N/C$ under L and the latitude direction differs by an axial shift. Multiplying by the conformal factor gives the area scaling above.

Since the seed endpoints are unchanged, the map gives
$$
 C_N=\frac{(M+d)^2+a^2}{R^2+a^2},\quad
 \Phi_N'=\frac{Q}{M+d+ia},\quad
 \mathcal E_N'=1-\frac{2M}{M+d+ia}.
$$
The pole formulas then fix the electric charge and total angular momentum at their unperturbed values $Q,Ma$ for $a\ne0$. Reflection excludes a net magnetic charge. For $a=0$ use smooth continuation from $a\ne0$ for bounded regular mode amplitudes. The direct quotient solving for $J_H$ by dividing by $\Omega$ is invalid at exactly zero spin. The rational horizon data, regular fields, charge integrals and boost have smooth limits there for $d>0$.

## 5. Checks and limits

[arbitrary.wl](arbitrary.wl) checks the inverse metric, complex determinant, two horizon jets, the lower-frame reconstruction, the full variation of the inverse-metric Komar density, the Maxwell flux, the pole potential, area and normal derivative. Each helicity is tested separately at symbolic spin, degree eigenvalue and arbitrary regular radial jets. [endpoints.wl](endpoints.wl) checks the boost and both pole charge relations as rational identities, the axis magnetic dipole normalization and 192 explicit Legendre tests. Use Get on each file in Wolfram Language. Both returned zero symbolic residuals.

The physical conclusion applies to the linear stationary axisymmetric family and its first-order charged image. For an infinite superposition the series and needed derivatives must converge regularly on the horizon. The proof does not cover freely added low-mode charges, conical or NUT strings, odd electric or even magnetic multipoles without the equatorial gauge, unbounded mode scalings in a singular limit, generic nonaxisymmetric retarded products, or a freely chosen normalization of time and axes at infinity.
