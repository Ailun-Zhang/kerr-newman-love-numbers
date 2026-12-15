# Orbit-space projectors for stationary Kerr and the separated radial flux

## Result

Use signature $(-+++)$, orientation $dt\wedge dr\wedge d\theta\wedge d\phi>0$, $\varepsilon_{0123}=+1$ in an oriented orthonormal coframe, and the Weyl convention $\Psi_0=C(l,m,l,m)$. The $+---$ implementation has the same projector after the compensating Weyl sign. Let $K=\partial_t$, $k=K^\flat$, $f=-K^2$, $\theta=-k/f$, $h=f g+k\otimes k$, and let $D$ denote the Levi-Civita connection of $h$ on the quotient. Bars are conjugate field variables before complexification. A bar does not conjugate the coefficient of a single selected Fourier mode.

In units of the neutral seed mass, set
$$
 x=r-1,\quad y=\cos\vartheta,\quad w=i\phi,\quad u=ia,\quad
 S=1-y^2,\quad \Delta=x^2-1-u^2,\quad A=\Delta+u^2 S,\quad
 \Sigma=r^2-u^2 y^2.
$$
Write ${\cal E}=f+i\chi$ on the vacuum background, $d\chi=i_K*dk$, $\xi=(1-{\cal E})/(1+{\cal E})$, $d\Phi=i_K(F+i*F)$ and $\zeta=2\Phi/(1+{\cal E})$. The complex coordinates and null directions are
$$
 X=1/\bar\xi=x-u y,\quad Z=1+X=r-u y,\qquad
 N_\eta=(u,1,\eta A/(\Delta S)),\qquad\eta=\pm1 .
$$
For a vacuum perturbation and a Maxwell perturbation of the neutral seed, the two positive-chirality projections are
$$
 \boxed{
 \begin{aligned}
 \Pi_{1,+,\eta}&=-\frac{\sqrt{S}\,X}{\sqrt2 A}\,N_\eta^i\partial_i\delta\bar\zeta ,\\
 \Pi_{2,+,\eta}&=\frac{S}{A^2}N_\eta^i N_\eta^j
 \left[\delta(D_iD_jX)-\frac{x+uy}{A}\delta h_{ij}\right].
 \end{aligned}}
$$
The four quantities, in order of radial sign $+,-$, are
$$
 (\Pi_{1,+,+},\Pi_{1,+,-})=
 \left(\Phi_0,-\frac{2Z^2}{\Delta}\Phi_2\right),\quad
 (\Pi_{2,+,+},\Pi_{2,+,-})=
 \left(\Psi_0,\frac{4Z^4}{\Delta^2}\Psi_4\right).
$$
Here $\Phi_0=F(l,m),\ \Phi_2=F(\bar m,n)$, $\Psi_4=C(\bar m,n,\bar m,n)$. To obtain chirality $\sigma=-1$, interchange the barred and unbarred variables and send $u,w$ to $-u,-w$ in the operators. Thus $X_\sigma=x-\sigma uy$, $N_{\sigma,\eta}=(\sigma u,1,\sigma\eta A/(\Delta S))$. The signed azimuth $m$ in $e^{mw}$ is kept fixed. The parameter $\eta$ specifies a projection, not a choice of ingoing or outgoing boundary condition.

In a convention with the opposite Weyl sign the scalar projection uses $-\Pi_2$, while a scalar-normalized Maxwell projection can use $-\sqrt2\,\Pi_1$. The angular normalizations below compensate for these factors. The formulas first hold in a non-null stationary chart. When fields come from smooth four-dimensional perturbations, the apparent ergosurface denominators cancel in the four-dimensional fields. The unrescaled Kinnersley components retain their usual horizon behavior.

## 1. Derivation before separation

### Algebraic reduction of the two null contractions

For any tetrad pair $(a,b)=(l,m)$ or $(\bar m,n)$, set $p=\theta(a)b-\theta(b)a$. This vector is horizontal and null. Since these simple bivectors have the same duality, the exact algebraic identities are
$$
 F(a,b)=p^i[i_K(F-i*F)]_i,\qquad
 C(a,b,a,b)=2{\cal Q}_{ij}p^i p^j,\qquad
 {\cal Q}_{ij}=(C-i*C)_{iKjK}.
$$
One proof is to choose a rest frame of timelike $K$ and write the six two-form indices as $01,02,03,23,31,12$. The Weyl matrix is $\left(\begin{smallmatrix}E&B\\B&-E\end{smallmatrix}\right)$, with $E,B$ symmetric and trace free. The matrix of $*C$ is $\left(\begin{smallmatrix}B&-E\\-E&-B\end{smallmatrix}\right)$. Contracting the two null wedges gives the displayed factors. [local_frame.wl](local_frame.wl) checks both identities after clearing $f$, using arbitrary real $K$, all six Faraday components and all ten Weyl components. Thus this check imposes no alignment between the stationary vector and the principal frame.

In BL components with $w=i\phi$, the standard Kinnersley tetrad is
$$
 \begin{aligned}
 l&=((r^2-u^2)/\Delta,1,0,u/\Delta),&
 n&=(r^2-u^2,-\Delta,0,u)/(2\Sigma),\\
 m&=(u\sqrt S,0,-\sqrt S,-1/\sqrt S)/[\sqrt2(r+uy)],&
 \bar m&=(-u\sqrt S,0,-\sqrt S,1/\sqrt S)/(\sqrt2 Z).
 \end{aligned}
$$
Using $k=(-A/\Sigma,0,0,2ruS/\Sigma)$ gives the orbit projections
$$
 p(l,m)=-\frac{\sqrt S Z}{\sqrt2 A}N_+,\qquad
 p(\bar m,n)=\frac{\sqrt S\Delta}{2\sqrt2 Z A}N_-.
$$
On the neutral seed $\delta\bar\Phi=X\,\delta\bar\zeta/(1+X)$, and $N_\eta X=0$, proving the Maxwell formula immediately.

### Exact electric Weyl tensor in quotient variables

Put $P=dk,\ P^- = P-i*P,\ v=d\bar{\cal E}=i_K P^-$. The vacuum Killing identity and $\nabla_i K_\mu=P_{i\mu}/2$ imply
$$
 \nabla_i v_j=\tfrac12 P_i{}^\mu P^-_{\mu j}+2{\cal Q}_{ij}
$$
for horizontal arguments. The algebraic contraction equals
$$
 fP_i{}^\mu P^-_{\mu j}
 = f_i v_j+f_j v_i-v_i v_j-h_{ij}(df-v)\cdot_h v.
$$
This follows from $P_{0i}=f_i/\sqrt f$ and the magnetic part of $dk$ in the rest frame. The horizontal covariant derivative on basic forms uses the metric $h/f$. Its conformal connection gives
$$
 \nabla_i v_j=D_i v_j+
 \frac{f_i v_j+f_j v_i-h_{ij}df\cdot_h v}{2f}.
$$
Subtracting,
$$
 2{\cal Q}_{ij}=D_i v_j+\frac{v_i v_j-h_{ij}v\cdot_h v}{2f}.
$$
The trace is the vacuum Ernst equation. The algebra was derived in a timelike box and extends by the local tensor identities onto either non-null branch.

### The term from the varying null vector

In vacuum $\bar{\cal E}=(X-1)/(X+1)$. Contracting the preceding identity twice with $p$ yields
$$
 C(a,b,a,b)=\frac{2}{(1+X)^2}
 \left\{D^2X(p,p)+
 \left[\frac1{f(1+X)^2}-\frac{2}{1+X}\right]\,(pX)^2\right\}.
$$
For Kerr,
$$
 h={\rm diag}(A/\Delta,A/S,-\Delta S),\qquad
 V=\operatorname{grad}_h X=(\Delta/A,-uS/A,0),\quad
 D_iD_jX=\frac{x+uy}{A}(h_{ij}-X_iX_j).
$$
In particular $V^2=1,\ N_\eta^2=N_\eta X=0$. The background expression vanishes. The square of $pX$ starts at second order, so the variation of the prefactor and that square contribute nothing. But $2h(p,\delta p)=-\delta h(p,p)$ by nullity. This produces exactly the metric term $-(x+uy)\delta h_{ij}/A$ inside the boxed formula. Varying only the scalar Hessian without varying the null direction would give an incorrect curvature projector.

In the boxed expression $\delta(D_iD_jX)=D_iD_j(-X^2\delta\bar\xi)-\delta\Gamma^k{}_{ij}X_k$. An equivalent implementation needs only two contractions of the metric. Define
$$
 \kappa_N=2uX/A,\qquad
 \omega_N=X(\Delta-u^2 S)/A^2.
$$
Direct differentiation gives $D_N V=(x+uy)N/A,\ D_N N=\kappa_N N,\ D_V N=\omega_N N$. Then
$$
 N^iN^j[\cdots]=(N-\kappa_N)[N\delta X-\delta h(V,N)]
 +\tfrac12(V-2\omega_N)\delta h(N,N).
$$
These coefficients are connection components, not horizon angular velocity or surface gravity. The version on the right avoids computing every perturbed connection coefficient.

A stationary spatial gauge vector $Y$ gives $\delta X={\cal L}_Y X,\ \delta h={\cal L}_Yh$. Naturality of the Hessian and the background identity show that its contribution vanishes upon contracting with $NN$. The terms from $\delta[(x+uy)/A]$ multiply either $h(N,N)$ or $NX$. A stationary time redefinition changes the connection one-form by a gradient while leaving $X,h$ invariant. The neutral Maxwell perturbation is invariant under such a diffeomorphism and under electromagnetic gauge shifts with fixed potential constants. These observations do not assert invariance under a change of the physical stationary time generator.

## 2. Explicit separation and the involution

Let $H$ be a real associated spherical harmonic with the exponential removed, $J=S H'$, $\lambda=\ell(\ell+1)$. In the next formulas primes on $H$ denote angular derivatives, those on a radial field denote $d/dx$. Define angular factors
$$
 {\cal D}_{1,s}H=-\sqrt S\,H'-s m H/\sqrt S,\qquad
 {\cal D}_{2,s}H=(-\sqrt S\,\partial_y-(y+s m)/\sqrt S){\cal D}_{1,s}H.
$$
For $I'=\Delta^{-1}, I(\infty)=0$, use one Maxwell helicity with positive-spin ingoing radial function $P$. With its own opposite helicity set to zero, the chiral quotient potential is
$$
 \delta\bar\zeta=e^{mw+um I}
 [H P+u(J-mH)P'/\lambda]/X,\quad \Delta P''+2umP'-\lambda P=0 .
$$
Since $(\partial_y+m/S)(J-mH)=-\lambda H$, the two projections reduce to
$$
 \Pi_{1,+,+}=\frac{e^{mw+um I}}{\sqrt2}\,{\cal D}_{1,+}H\,P/\Delta,\qquad
 \Pi_{1,+,-}=\frac{e^{mw+um I}}{\sqrt2}\,{\cal D}_{1,-}H\,P''/\lambda .
$$
For gravity let ${\cal N}_\ell=\lambda(\lambda-2)$ and $U$ solve $\Delta U''+(2um-\Delta')U'-(\lambda-2)U=0$. In the per-helicity ORG normalization with code $h_{vv}\sim-\lambda(\lambda-2)r^k H$, the negative-helicity metric generates
$$
 \Pi_{2,+,+}=-e^{mw+um I}{\cal D}_{2,+}H\,{\cal N}_\ell U/\Delta^2,\qquad
 \Pi_{2,+,-}=-e^{mw+um I}{\cal D}_{2,-}H\,U^{(4)} .
$$
The positive-helicity metric gives zero in these two components. [gravity_projectors.py](gravity_projectors.py) independently builds the quotient variation from the four-dimensional metric, including $\delta(i_K *dk)$, and verifies these formulas for arbitrary $r,u,y,\lambda,m$ using only the two field ODEs. All eight radial-basis residuals vanish. For the normalized angular-amplitude test used in the trilinear calculation, divide this raw metric by $2{\cal N}_\ell$. A unit **chiral potential** uses division by ${\cal N}_\ell$. This factor of two matters in the flux.

Write the branch-normalized radial functions by stripping $e^{mw}$ and the angular factor via $\Pi_1={\cal D}_{1,\sigma\eta}H F_1/\sqrt2,\ \Pi_2=-{\cal D}_{2,\sigma\eta}H F_2$. For radial sign $\eta=\pm1$ they obey
$$
 \Delta F_j''+2(j+1)x F_j'
 +\left[\frac{2j\eta umx-(um)^2}{\Delta}-(\ell-j)(\ell+j+1)\right]F_j=0.
$$
The leading powers are $x^{\ell-j}$ and $x^{-\ell-1-j}$ for $j=1,2$. This is the BL equation in the quotient projection convention. Both projection signs are available for either physical solution.

Let $\mathcal R:(x,y,\phi)\mapsto(-x,-y,\phi+\pi)$. The signed involution sends $(\delta h,\delta\xi,\delta\zeta)$ to $(\mathcal R^*\delta h,-\mathcal R^*\delta\xi,-\mathcal R^*\delta\zeta)$, with the same rule for the barred variables. Since $X$ changes sign and $\mathcal R_*N_{\sigma,\eta}=-N_{\sigma,-\eta}$, the projectors satisfy
$$
 \Pi_{j,\sigma,\eta}[\mathcal I\delta]
 =-\mathcal R^*\Pi_{j,\sigma,-\eta}[\delta].
$$
With the raw angular convention above, the harmonic factor under $\mathcal R$ carries $(-1)^{\ell+j}$ and reverses the angular sign. Consequently
$$
 F^{\mathcal I}_{j,\sigma,\eta}(x)
 =(-1)^{\ell+j+1}F_{j,\sigma,-\eta}(-x).
$$
There is no reversal of $m$ in this formula. If the azimuthal shift by $\pi$ is omitted, multiply the right side by $(-1)^m$. The growing basis is odd and the decaying basis is even. The identity applies to both helicities and is compatible with a real constant charging boost on $(\xi,\zeta)$.

## 3. Verification commands

Evaluation of [local_frame.wl](local_frame.wl) gives a zero $3\times3$ horizontal tensor and two pairs of zero contractions. [kerr_projection.wl](kerr_projection.wl) gives zero Hessian residual, fifteen zeros for each null direction, and two Maxwell angular identities. Run **python -B gravity_projectors.py** with Python 3.12 and python-flint 0.9.0 for the four-dimensional metric-to-quotient calculation. See [FLUX.md](FLUX.md) for the Green identity, flux normalization and the explicit angular primitives. All formulas concern a perturbation of the neutral stationary seed. A charged response is obtained by transforming the complete stationary data, not by treating a generic charged mode as a decoupled vacuum Weyl perturbation.
