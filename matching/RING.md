# What the finite measurement is

## Setup and scales

Use $G=c=1$, a neutral subextremal comparison hole of mass M and spin $J=Ma$, and signed $\chi=a/M$. The calculation is a small-spin expansion through $\chi^2$. The regular axisymmetric background is the first variation of Kerr at fixed horizon area and angular momentum. Remove any applied rigid rotation in the weak-field buffer and hold the comparison mass and origin fixed. The probe is a complex linear perturbation with phase $e^{-i\omega t+2i\phi}$. A real probe is obtained by adding the conjugate after extracting its linear coefficient. Do not retain the square of a real drive in a strictly stationary absorbing geometry.

In asymptotically Cartesian matching coordinates let the independent applied Newtonian potential be
$$
 U=\frac{r_{\rm phys}^2}{2}\left[g_0(3\cos^2\theta-1)
       +g_2\sin^2\theta\,e^{-i\omega t+2i\phi}\right].
$$
The coordinates label the leading fields, not the measuring radius. In a local orthonormal frame the external electric Hessian has signs $E=(3nn-I)e$. We differentiate at fixed finite comparison radius before going to the buffer, with $M\ll R,\ |g_i|R^3\ll M,\ |\omega|R\ll1$. The stronger tide condition ensures that the background curvature still fixes a smooth radius. Spatial angular origins and the time origin are free. A constant change of the exterior clock requires changing the frequency correspondingly. The calibrated clock is the one with the isolated surface gravity. Equivalently, the compensated direction is defined by keeping $(\omega-2\Omega_H)/\kappa_H$ fixed about $\omega=0$.

Put $s=M^2g_0,\ w=M\omega$. The nonrotating-axis angular-velocity change at fixed clock is $2a g_0$. In the spin-following chart the m=2 frequency is $\omega-4a g_0$. Consequently the directions called static and compensated below are $dw/ds=0$ and $dw/ds=4\chi$, respectively.

## Relational readout

Use signature $-+++$ and $R^\alpha{}_{\beta\mu\nu}=\partial_\mu\Gamma^\alpha_{\nu\beta}-\partial_\nu\Gamma^\alpha_{\mu\beta}+\cdots$. Both drives respect reflection in the equatorial plane. On that plane, take the reflection normal $N$ and outward unit vector $n=\nabla R/\sqrt{\nabla R\cdot\nabla R}$ with
$$
 L=\sqrt{C_{\alpha\beta\gamma\delta}C^{\alpha\beta\gamma\delta}/48}
   =M/R^3,\qquad
 X=-2C(n,N,n,N)-2L .
$$
The positive branch of L is used. On Kerr, X vanishes on the entire equator. On the deformed axisymmetric background it is constant on each ring. Use the unperturbed axial Killing angle with period $2\pi$ and the anchor time to obtain the complex linear Fourier coefficient $X_2$. The transition amplitude is $A=X_2/g_2$ with the weak drive taken to zero. Its leading real value is one. Define
$$
 I=\tfrac12|A|^2,\qquad
 W=(1-2M/R)^2\ln|A| .
$$
A radial-dependent phase of the shell, including a clock resynchronization, cancels in either modulus. The construction uses the ring in the perturbed geometry. Using the same coordinate r on two geometries without the ring displacement fails.

For two auxiliary amplitudes p and q, denote the coefficients of p, q and pq by subscripts. Because $X_0=0$, the coefficient at fixed R is
$$
 (X_{pq})_R=X_{pq}-\frac{L_p X_q'+L_q X_p'}{L_0'} .
$$
The background values at the equator are $L_0=M/r_{\rm phys}^3$ and $R=r_{\rm phys}$. A mixed-order radial gauge displacement multiplies $X_0'$ and thus vanishes. A first-order radial displacement of either leg cancels against the corresponding subtraction. The residual phase freedom is handled by the modulus.

There are two independent curvature implementations. In vacuum the equator is totally geodesic. The mixed-normal curvature vanishes and the remaining Riemann tensor is determined by $B_{ij}=C_{iN jN}$ on the tangent three-plane. Hence $L^2=\mathrm{tr}[(g^{-1}B)^2]/6$. This is used by [ring_field.py](solver/ring_field.py). A separate [four-dimensional check](solver/full_curvature.py) starts with just the metric and its local Taylor expansion. It verifies all Ricci components and computes $C^2$ by contraction on the six-dimensional bivector space. At three rational radii, two frame choices and three gauges the 18 results agree exactly. This includes the mixed radial change proportional to $Y_{22}\ln(r/2M)/r$ and a first-order logarithmic change of the axisymmetric background acting also on the probe. Arbitrary real rational substitutes for the logarithm and dilogarithm at the Taylor center test algebraic identities, with their exact differential rules retained.

## Metric, free data and clock

[The EF solver](solver/ef.py) uses $M=1$, ingoing coordinates $v,r,c=\cos\theta,y=i\phi_{\rm in}$, and $B=ia,\ p=-3g_0/2,\ q=-g_2/2$. The auxiliary harmonics in the metric are $c^2-1/3$ and $(1-c^2)e^{2y}$. The regular polynomial modes have leading $h_{vv}=-2r^2$ times those harmonics. The radial solve imposes the full vacuum equations with the analytic future branch. The particular solution sets nonlogarithmic free higher applied multipoles to zero in its angular basis. The mixed order permits polynomials, Laurent terms, horizon-regular combinations of $\ln(r/2)$ and inverse powers of $r-2$, and the homogeneous radial polynomial times $\operatorname{Li}_2(1-r/2)$. All components are substituted back into the field equations.

The physical axial dipole at $B p$ requires the freely decaying coefficient $16/15$ in the EF-RW vector harmonic. The rigid-frame slot is $\alpha_0=4/3$ for the compensated calculation and zero in nonrotating coordinates. The monopole coefficient of $B^2p/r$ must be
$$
 4-\frac{8}{3}\alpha_0 .
$$
In the rotating representative the gauge transformation of the regular zero-Komar-shift axis mode gives $4/9$, after removing an ordinary time rescaling. Changing the axes by $2ag_0$ changes $g_{tt}$ by $-2(2ag_0)g_{t\phi}$, with $g_{t\phi}=-2Ma\sin^2\theta/r+\cdots$. In the stated p convention the monopole change is $32/9$. The inertial coefficient is therefore 4. Treating this slot as fixed under the rotation spoils the equality of the full radial functions by an ordinary power term, though the requested fifth inverse power remains unchanged. The time rescaling at order $B^2p$ cannot affect the calibrated derivative at the orders retained.

The comparison covers the two prescribed quadrupolar first-order inputs. Independent incident higher multipoles are excluded. The tested shifts of free data include the mass and axial spin slots, a free electric quadrupole at each of three spin grades, an electric degree-four tide, a degree-three magnetic tide at linear spin, and a fourth-degree deformation of the anchor at quadratic spin. The target fifth inverse power of both I and W is unchanged in both frames. This does not make arbitrary external forcing equivalent to the specified experiment.

## Extraction and checks

Write $r=R/M,\ H=\ln(r/2),\ P=\operatorname{Li}_2(1-r/2)$. [ring_fields.json](data/ring_fields.json) contains the complete radial expressions. The entries base0, base2 are the coefficients at orders 1 and $\chi^2$ of $|A|^2$ on the comparison hole. The entries intensity0 and intensity2 are those of $\partial_s I$ on the respective path. weighted2 is the $\chi^2$ term of $\partial_s W$. The frequency entry is the $\chi$ term of $\partial_w I$. In particular,
$$
 |A|^2=f^2+\chi^2 B_2+\cdots,\quad f=1-2/r,\quad
 B_2=-\frac{2(9r^6-54r^5+102r^4-48r^3-8r^2-32r-8)}{9r^6(r-2)^2}.
$$
Using a common time or phase reference does not require a numerical cancellation of an unobservable phase. The exact expansions use
$$
 P=-\frac{\pi^2}{6}-\frac{H^2}{2}
    +\sum_{j\ge1}(2/r)^j\left(\frac{H}{j}+\frac1{j^2}\right),\qquad r>2 .
$$
Let brackets select a power while retaining any H at that power. Then

| Variation | $[r^{-5}]$ on I | $[r^{-5}]$ on W |
|---|---:|---:|
| $\partial_s$, order $\chi^0$ | 0 | 0 |
| $\partial_s$, order $\chi^2$, inertial | $256H/15-17096/675$ | $256H/15+9104/675$ |
| $\partial_w$, order $\chi$ | $-64H/15-752/225$ | $-64H/15-752/225$ |
| $\partial_s+4\chi\partial_w$, order $\chi^2$ | $-5224/135$ | $16/135$ |

The independent frequency solve uses $p=iM\omega/2$ and the infinitesimal helical metric $h_{ab}=p(\delta_a^v g_{by}+\delta_b^v g_{ay})$ without any tidal anchor. The exact affine relation between the full functions holds before the large-r expansion. The difference between the two readouts is determined entirely by $B_2(\partial_s I)_0/f^2$. Thus a finite null of the log is compatible with a nonzero, observable-dependent finite part. Neither column alone gives a Wilson coefficient.

The [closed radial check](solver/closed_bridge.py) reads $x=ia/r$ and the seven rational-plus-atanh terms $r^{2-j}(A_j(x)+B_j(x)\operatorname{atanh}x)$ of the independent compensated spin -2 projection. For real a this also has an arctangent representation. Its expansion through second spin order is $(-15r^2/14,-40r/21,0)$ in B. Correcting the reconstructed metric for the nonlinear gauge term $\tfrac12\mathcal L_{\xi}(h_1+h'_1)$, its projected curvature differs from $4/3$ times the closed expression by the regular constants $(-16/21,-544/105,8116/6615)$. The factor $4/3$ converts pq to $g_0g_2$. An extra decaying Schwarzschild mode of unit contact strength changes the $B^2pq$ coefficient by $-16/r^5$, which would contradict the closed solution. The exact projection consequently fixes that free mode. The projection alone does not supply the higher harmonics, constraint fields and nonlinear products needed for X.

## Finite annulus experiment

At the compensated order the log cancels. After differentiating at zero applied amplitudes, use $F(r)=r^5(\partial_s+4\chi\partial_w)I$. The ordinary powers to remove are $r^1,\ldots,r^8$. On nine geometric radii $r_j=r_0 h^j,\ h>1$, define $T F_j=F_{j+1}$, $\Pi(t)=\prod_{j=1}^{8}(t-h^j)$. The combination $\Pi(T)F_0/\Pi(1)$ selects the requested finite coefficient up to the higher inverse powers. A remaining $1/r$ term is multiplied by $(1-h^{-9})/(1-h^{-1})$. The cancellation is verified exactly in [verify.py](verify.py). An inertial fit must include a logarithm or first remove its known coefficient. These are ideal near-zone field measurements. Neither a detectability estimate nor a binary waveform follows from this stencil.
