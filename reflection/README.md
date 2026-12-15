# Signed reflection of complete stationary Kerr modes

For a separated future horizon mode $R$ and the corresponding past solution $A$ with the same unit growing amplitude, the signed reflection obeys
$$
 {\cal I} R \simeq -A,\qquad
 T=(R+A)/2,\qquad R=T+K D,\qquad
 {\cal I}T\simeq -T,\quad {\cal I}D\simeq D .
$$
Here $D$ starts at pure decay, and $\simeq$ allows a stationary gauge with no logarithm at infinity. These are identities of the full linear orbit metric and potentials. In particular they hold for $|m|=1$ when the incident mode is the actual outgoing radiation gauge (ORG) Hertz reconstruction, with all induced lower multipoles retained. We assume $0<|a|<b$, $m\ne0$, $\ell\ge\max(j,|m|)$, and $j=2$ for gravity or $1$ for Maxwell. The statements about the finite large-radius coefficients have a continuous zero-spin limit.

The proof works on a matching annulus and does not need a uniqueness theorem with an asymptotic decay condition. A stationary change of spatial coordinates is allowed. Changing the stationary generator, setting a transverse rotation or acceleration to zero, or imposing independent dipole data would define a different boundary problem.

## 1. Put both radial solutions in the same reconstruction

Use neutral seed mass $b$, $x=r-b$, $d^2=b^2-a^2$, $\Delta=x^2-d^2$, $u=ia$, $q=um$, $p=q/d$, $\lambda=\ell(\ell+1)$, $n=\ell+j$, and $N=(\ell+j)!/(\ell-j)!$. The ingoing Fourier factor is $\exp(mw+q I)$, where $w=i\phi$ and
$$
 I=\frac{1}{2d}\log\frac{x-d}{x+d},\qquad I'=\Delta^{-1}.
$$
Use the Laurent germ with $I(\infty)=0$. For the [ORG fields](../quadratic/general/PROOF.md), the radial input solves
$$
 L_j(q)U=\Delta U''+[2(1-j)x+2q]U'-
 [\lambda-j(j-1)]U=0 .
$$
Write $U_R$ for its monic degree-$n$ polynomial and $W_0(x)=U_R(-x)$. Define a second ORG input
$$
 U_A=\frac{(-1)^n}{N}e^{-2q I}\Delta^j W_0^{(2j)}.
$$
The reflected polynomial solves $L_j(-q)W_0=0$. Differentiating $2j$ times and conjugating gives
$$
 L_j(q)U_A=0,\qquad
 U_A^{(2j)}=(-1)^n N e^{-2q I}W_0/\Delta^j .
$$
Both identities are checked on independent $W_0,W_0'$ data below. In the two [normalized projections](../bridge/PROJECTORS.md) the radial functions are $e^{qI}U/\Delta^j$ and $e^{qI}U^{(2j)}/N$. Thus the map swaps the projections with reflection factor $(-1)^{\ell+j}$, opposite to that of $\mathcal I$. It gives the outgoing phase of the past branch. The past representative of the **full** solution may be taken to be $-{\cal I}R$ by the identity below. This does not require a particular ORG gauge vector to be regular on a horizon.

## 2. Fix the normalization without degree continuation

The leading powers of $L_j$ are $n$ and $j-\ell-1$. Since $U_R$ and $U_A$ are both monic at growth, their difference is a multiple of the pure decaying solution $U_D$ with unit leading coefficient. The Wronskian
$$
 U_R U_A'-U_R'U_A=C\Delta^{j-1} e^{-2q I}
$$
has $C=(2\ell+1)c$ if $U_R-U_A=c U_D$. Factoring out the displayed phase and evaluating at $x=d$ gives
$$
 C=2(jd-q)(-1)^n U_R(d)\, U_R^{(2j)}(-d)/N .
$$
The $k$th derivative of $L_j(q)U_R=0$ at either root gives
$$
 2[(1-j+k)(\pm d)+q]\, U_R^{(k+1)}(\pm d)
 = (n-k)(\ell-j+k+1)U_R^{(k)}(\pm d).
$$
Iterate down from $U_R^{(n)}=n!$ to get
$$
 U_R(d)=(2d)^n\frac{(\ell-j)!}{(2\ell)!}
 \prod_{s=1-j}^{\ell}(s+p),\qquad
 \frac{U_R^{(2j)}(-d)}{N}=(-2d)^{\ell-j}
 \frac{(\ell+j)!}{(2\ell)!}\prod_{s=j+1}^{\ell}(s-p).
$$
Consequently $c=2K$, with
$$
 K=-p\,(-1)^j
 \frac{4^\ell(\ell+j)!(\ell-j)!(\ell!)^2}{(2\ell+1)!(2\ell)!}
 d^{2\ell+1}\prod_{s=1}^{\ell}\left(1-\frac{p^2}{s^2}\right).
$$
The radial derivative factor $N$ is the same on both indicial powers. The leading ORG potential amplitudes on growth and decay also use the same normalization. In particular $K$ has length degree $2\ell+1$ and is purely imaginary for real spin.

## 3. Verify the quotient, including the possible dipoles

Use $b=1$ in this section, $y=\cos\theta$, $S=1-y^2$, $Z=r-uy$, $\bar Z=r+uy$, $X=Z-1=1/\bar\xi$, and $\bar X=\bar Z-1=1/\xi$. The bars denote the independent conjugate variables after complexification. The quotient metric in $(x,y,w)$ is
$$
 \gamma=\operatorname{diag}({\cal A}/\Delta,{\cal A}/S,-\Delta S),
 \qquad {\cal A}=\Delta+u^2 S.
$$
The signed involution pulls back by $(x,y,\phi)\mapsto(-x,-y,\phi+\pi)$ and changes the sign of both normalized scalar pairs. The minus sign applies also to $X,\bar X$.

For gravity first compute $\delta f=h_{vv}$ in the $+---$ code convention of [gravity_projectors.py](../bridge/gravity_projectors.py). On an ORG helicity $\epsilon$ the two components of the Ernst primitive are particularly simple,
$$
 \delta X={\bf 1}_{\epsilon=-1}Z^2\delta f,\qquad
 \delta\bar X={\bf 1}_{\epsilon=1}\bar Z^2\delta f .
$$
Indeed the varied curl and Hodge star give $\delta(d\bar{\cal E})=2{\bf 1}_{\epsilon=-1}d\delta f$ on the radial and angular equations. The other gradient follows from $\delta({\cal E}+\bar{\cal E})=2\delta f$. Nonzero $m$ fixes the potentials uniquely. The verification computes all three spatial components on two independent radial data for each helicity.

For $F={\cal I}R+A$ let its quotient perturbation be $(h,v,\bar v)=(\delta\gamma,\delta X,\delta\bar X)$. Define
$$
 Y^x=\frac{v+\bar v}{2},\qquad
 Y^y=\frac{\bar v-v}{2u},\qquad
 Y^w=\frac{h_{ww}-Y^x\partial_x\gamma_{ww}-Y^y\partial_y\gamma_{ww}}
 {2m\gamma_{ww}} .
$$
Then $\delta X=Y X$, $\delta\bar X=Y\bar X$ and
$$
 h_{ij}=Y^k\partial_k\gamma_{ij}+\gamma_{kj}\partial_iY^k
                     +\gamma_{ik}\partial_jY^k .
$$
[The exact calculation](gauge.py) checks the last six equations for each helicity over the full polynomial ring. The two terms of $F$ have common factor $(-1)^\ell e^{mw-qI}$. In the reflected term each radial derivative and $J=S H'$ pick up an additional minus sign relative to $W_0^{(k)}$ and $H$. In the pulled-back metric use $d(i\widetilde\phi)=dw\pm u\,dx/\Delta$ with the minus sign on the reflected term. The remaining basis is $(W_0,W_0')\otimes(H,J)$, with $J'=(m^2/S-\lambda)H$. Thus the cancellations are identities for arbitrary on-shell jets. They impose no restriction on a dipole through a gauge condition at infinity.

In the simplified result $Y^x=\epsilon uY^y$. The three coefficients $Y^x,Y^y,SY^w$ have no denominator $m,u$ or $S$. Axis smoothness of the vector still requires an extra check. At $y=e=\pm1$ the regular harmonic obeys $J=-|m|eH+O(S^{1+|m|/2})$. With $\sigma=\operatorname{sgn}m$, the coefficient of $-yY^y+\sigma S Y^w$ vanishes under this substitution at both poles. Consequently $Y$ acting on $\sqrt S\,e^{\pm w}$ has the proper smooth powers $S^{|m\pm1|/2}$ times regular functions. This includes the case $|m|=1$. All rational radial factors and the phase have Laurent expansions at infinity without logs.

For Maxwell the chiral scalar is proportional to
$$
 \frac{e^{mw+qI}}{x-\epsilon uy}
 \left[H U+\epsilon u (J-\epsilon mH)U'/\lambda\right].
$$
The two terms of $F$ cancel directly by $L_1(-q)W_0=0$. The neutral Maxwell background vanishes, so the quotient needs no spatial gauge in this case. The formula includes $\ell=1$.

These quotient identities imply the four-dimensional gauge equivalence on the annulus. Once the scalar and spatial variations agree, any remaining stationary time shift and Maxwell gauge are given by closed one-forms of weight $m$. Contraction by $\partial_\phi/(im)$ gives their log-free primitives. The real stationary charging boost acts linearly on the normalized pair, fixes $\gamma$ and commutes with the involution. It therefore transports the identities for the complete legs.

## 4. Large-radius angular bound

In asymptotically Cartesian components the leading powers of the reconstructed legs are $\ell$ for $T$ and $-\ell-1$ for $D$. A correction $k$ powers lower contains at most $k$ insertions of the spin vector and belongs to angular ranks between $|\ell-k|$ and $\ell+k$ when $k\le\ell$, with lower bound zero for $k>\ell$. Here the bound refers to the full tensor under spatial rotations, including its indices. It applies to the explicit ORG representatives on which the radial calculation can be performed.

To see this, the downward radial recurrence for a leading power $p_0$ reads
$$
 [p_0-k-n][p_0-k-(j-\ell-1)]c_k
 = d^2(p_0-k+2)(p_0-k+1)c_{k-2}
   -2q(p_0-k+1)c_{k-1}.
$$
For $U_D$ the denominator is nonzero at every $k>0$. Use the polynomial $U_R$ through $k=n$ and zero thereafter. The phase expansion has the same bound since $q=um$ represents the spin contracted with the rotation generator and $d^2=b^2-a^2$. Multiplication by $K$ costs $2\ell+1$ grades and contains at most that many spin factors, so $U_T=U_R-KU_D$ obeys the same filtration.

For the angular factors set $t=\sqrt S$, $\psi=i\widetilde\phi$, $\Sigma=r^2-u^2y^2$, $N_0=dv+uS\,d\psi$. The one-form $b_\epsilon$ in the metric code satisfies
$$
 t b_\epsilon=\Sigma (dy/t+\epsilon t\,d\psi)-\epsilon ut N_0.
$$
The paired factors $(J+\epsilon mH)/t$ and $[2(y+\epsilon m)(J+\epsilon mH)-\lambda S H]/S$ are the complementary dyad components of the sphere gradient and trace-free Hessian of $H e^{m\psi}$. The term $ut$ is a dyad projection of $d(uy)$ and $uS\,d\psi$ is its sphere dual up to a constant. The Maxwell one-form uses $A_v N_0+A_y(dy-\epsilon S\,d\psi)$ with the corresponding gradient projection. No unweighted preferred vector remains after the dyads are paired. The ingoing-to-stationary chart change is a radial time shift and a radius-dependent rotation by $aI$, with the same length counting. The rational denominators expand in inverse radius with $uy$ or mass at first order and $a^2$ at second. These facts give the asserted rank bound by rotation covariance.

In particular the strictly decaying ORG representative has no independent leading translation or tilt. A low incident azimuth is compatible with the rank argument when its complete ORG leg is used. This linear statement does not resolve a forced monopole or dipole output, a real conjugate-pair flux, or a change to unsupported inertial motion.

## Reproduction

With Python 3.12 and python-flint 0.9.0, from the repository root run

~~~sh
python -B reflection/gauge.py
~~~

The script imports the neighboring bridge and uses one FLINT thread. It checks both radial maps, twelve Ernst-gradient coefficients, twelve gravitational metric components, eight endpoint identities and both Maxwell potentials. It ends with **PASS signed quotient reflection, arbitrary on-shell jets**.

An independent radial calculation in the Wolfram Language uses

~~~wolfram
Get[FileNameJoin[{Directory[], "reflection", "reflection.wl"}]]
~~~

The expected result has eight zero symbolic residuals and 38 successful exact Laurent comparisons for $b=1$, $a=3/5$, $m=\pm1$, $j=1,2$ and $\ell=j,\ldots,10$. The finite tests check the sign and factor of two in the Wronskian result.
