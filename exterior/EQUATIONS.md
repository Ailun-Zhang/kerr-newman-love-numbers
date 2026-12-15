# A stationary exterior calculation in Boyer–Lindquist coordinates

This proof uses the Einstein–Maxwell equations at infinity alone. It does not assume separation, a neutral seed, a frequency derivative, a normalization of the absorptive coefficient or a boundary condition at the event horizon. Notation here has signature +---, curvature $R_{ij}=\partial_k\Gamma^k_{ij}-\partial_j\Gamma^k_{ik}+\Gamma^k_{kl}\Gamma^l_{ij}-\Gamma^k_{jl}\Gamma^l_{ik}$. The spacetime equations are
$$
R_{ij}-2(Fg^{-1}F)_{ij}+\tfrac12g_{ij}\mathrm{tr}(g^{-1}Fg^{-1}F)=0,
\qquad \partial_i F^{ij}+\Gamma^i_{ik} F^{kj}=0 .
$$
Here $F=dA$. Set $M=1$ temporarily, $z=1/r,\ u=i a,\ q=Q,\ y=\cos\theta,\ w=i\phi,\ S=1-y^2,\ \sigma=1-u^2z^2y^2,\ \delta=1-2z+(q^2-u^2)z^2,\ P=(2z-q^2z^2)/\sigma$. Scale each covariant angular index by $1/r$ and each contravariant angular index by $r$. In the order $t,r,y,w$ the scaled background is
$$
g_{tt}=1-P,\quad g_{tw}=-P u z S,\quad
g_{rr}=-\sigma/\delta,\quad g_{yy}=-\sigma/S,\quad
g_{ww}=S(1-u^2z^2-Pu^2z^2 S),\qquad
A=-qz(1,0,0,u z S)/\sigma .
$$
The growing quadrupoles in $U=(1-g_{tt})/2$ and $V=-A_t$ are normalized to $r^2 (Z_0Y_0+Z_2Y_2)/2$ for $Z=(g,e)^T$, $Y_0=3y^2-1,\ Y_2=S e^{2w}$. Here $g,e$ denote gravitoelectric and electric Hessians. The label 02 denotes the coefficient of the product, with no extra factorial. No applied uniform magnetic field, electric or gravitational dipole, or rotation of the buffer axes. Keep the Killing time, charge signs and normalization of applied fields fixed.

## How many terms are needed?

At first order start at Cartesian power $r^2$, at mixed order at $r^4$. The mixed response of interest is $r^{-3}\ln(r/R)$. Seven descending powers suffice, including the linear fields through $r^{-5}$. Negative powers beyond this cannot feed the equations at the desired order. Free higher applied moments are excluded by the definition of this experiment. No small charge or small spin approximation is made. For a coefficient with $p$ lower angular indices minus upper angular indices the physical component is $r^{k+p}f(z,y)$, so one radial derivative is $(k+p-z\partial_z)f$ after removing $r^{k+p-1}$. A derivative with respect to $w$ multiplies by m. Work modulo $z^8$ over $\mathbb Q[u,q,y,S^{-1}]$.

Use the scalar harmonics $H_{\ell m}=S^{m/2}P_\ell^{(m)}(y)$ divided by their leading polynomial coefficient. The superscript means an ordinary derivative. The axial vector has components $(mH/S,S\partial_y H)$. For $m=2$ the even-$\ell$ metric coefficients are $tt,tr,rr$ and the conformal two-sphere coefficient K. The even Maxwell components are $t,r$. Odd $\ell$ use axial vectors in $tA,rA,A$. In the circular $m=0$ sector use $tt,rr,K,A_t$ and $tA,A$ of opposite parity. Omit the monopole K by the radius gauge. This is Regge–Wheeler angular gauge. At descent n the trial harmonics extend through $\ell=d+n$, $d=2,4$, with additional columns up to 4 if needed. The full residual is set to zero as a function of y, not at collocation points. No omitted spherical mode can change the result. A first difference would solve the stationary flat equations at its highest degree and therefore be a residual gauge or one of the homogeneous columns classified below.

## A reproducible coefficient certificate

1. **bl.py** constructs the background and its inverse, connection and fields. For formal parameters A and B with $A^2=B^2=0$, products at grade AB are $X_{AB}Y_0+X_0Y_{AB}+X_A Y_B+X_B Y_A$. Obtain the inverse recursively by imposing $g g^{-1}=1$. All terms are rational-polynomial. Compute the Ricci tensor and Maxwell divergence as written above.
2. **stationary.py** solves the full component equations one power at a time. At degree k insert a unit harmonic in turn, keep the leading equations and row-reduce the overdetermined coefficient matrix over the rationals. This matrix has no spin or charge. The higher terms form the source for the next step. All powers of $u,q$ are simultaneous right-hand sides. At $k=-3$ allow an independent logarithmic free quadrupole in each field. The log vectors are the harmonic $H_{22}$ times the flat conformal mass perturbation $(tt,rr,K)=(1,1,1)$ or the time component of the Maxwell potential. The nonlogarithmic contribution of a log column is the derivative of the indicial operator in k. Since the equations are second order the centered difference with step one is exact.
3. **certificate.py** gives a shorter extraction from the two scalar residuals and verifies all fourteen component equations at every retained degree. Write these residuals at $r^{-5}$, before solving for $r^{-3}$, as $(s_g,s_e)$ on $Y_2$, projecting with $\int S^2dy=16/15$. The flat $tt$ field equation uses $\tfrac12\nabla^2 h_{tt}$; the Maxwell equation with upper time index uses $-\nabla^2 A_t$. Since $\nabla^2(Y_2r^{-3}\ln r)=-5Y_2r^{-5}$, the fields have log coefficients $2s_g/5,-s_e/5$. The nonlinear source evaluation gives, with dimensions restored,
$$
\binom{s_g}{-s_e}
=-\frac{128}{3}Ma^2(b^2+3a^2)(g_0-q e_0)
 \begin{pmatrix}M^2+Q^2/4&-5MQ/4\\5MQ/4&-Q^2-M^2/4\end{pmatrix}
 \binom{g_2}{e_2},
\qquad b^2=M^2-Q^2,\quad q=Q/M .
$$
Thus the ratio in the $(U,V)$ basis is $-2(s_g,-s_e)/5$. This calculation starts with all free moments set to zero. The displayed formula is used only after solving the equations.
4. **check.py** verifies that none of the allowed homogeneous data alters this residue. The $m=0$ linear leg admits two free amplitudes for each of $k=-1,-2,-3,-4,-5$ (monopoles through $\ell=4$); the $m=2$ leg admits two for each of $k=-3,-4,-5$. Each column can be varied independently against either incident field, giving 32 changes. No product of two such variations contributes above $k=-4$. Mixed growing homogeneous data at $\ell=3,2$, gravity and electromagnetism, give four more. All 36 variations leave both residues unchanged. An independent mixed growing $\ell=4$ moment is held at zero, and a mixed free decaying quadrupole is not fixed by the calculation. The linear indicial ranks and free columns can also be read off with verbose=1 in stationary.py.

The serial file bl_fields.json records each coefficient as a sparse polynomial of $(z,y,u,q)$ after multiplication by $S^4$, with 16 lower metric components (row-major) then four Maxwell components. Strip $r^2$ for linear and $r^4$ for mixed before the index rescaling. It is possible to verify the entire result simply by substitution. In the code, the signed powers $u^2=-a^2$ are kept until the last comparison.

## What it does and does not measure

The logarithm is present even if the decaying linear moments are changed. In particular local exterior data can determine this slope without the global choice of a horizon. For a Kerr–Newman black hole the slope equals the static horizon dissipation matrix times the frame shift and a universal propagation factor. There is a useful cross-check from a calculation in the opposite order, starting with the regular horizon, in [the horizon and frequency calculation](../horizon/README.md). A measurement of the slope alone is not a direct test of horizon absorption in an arbitrary object. A finite response at one matching radius requires a choice of point-source subtraction and a global boundary condition.

The stationary cross term only uses the horizon-axisymmetric distortion and a single power of a nonaxisymmetric probe. A real probe is recovered by polarization. No physical stationary solution is postulated at second order in a real probe by itself. The formal conservative $2,-2$ crossing in [axis.py](solver/axis.py) uses a flux-free real standing sector to check the origin of the response. Its accompanying spin and magnetic dipole logs are important for comparison at fixed total spin.
