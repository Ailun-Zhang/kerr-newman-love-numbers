# Smooth stationary reconstruction at a rotating extremal horizon

## Statement and domain

Use the conventions and numbered formulas of [Affine radial transport on Kerr](../TRANSPORT.md), with $x=r-b$ on neutral Kerr of mass $b=|a|>0$, and $x=r_{\rm KN}-M$ on the charged image $M^2=b^2+Q^2$. Work at a fixed perturbative order, frequency zero, and fixed total azimuthal weight $|m|\ge2$ on regular angular spheres.

Assume that the lower-order solutions are jointly analytic in regular ingoing coordinates on a two-sided horizon neighborhood. At the order under consideration the lower terms give conserved stationary Einstein and Maxwell sources. Supply the two **ingoing** helicities for each field, with the lower-order terms in their definitions already taken out. Use affine or horizon-stripped normalization. Assume the targets obey the corresponding sourced neutral Teukolsky equations. Set $j=2$ for gravity and $j=1$ for Maxwell. In the separated angular channel $l$ the stripped radial operator is
$$
 L_l=x^2\partial_x^2+[2(j+1)x+2iam]\partial_x-(l-j)(l+j+1).
$$
The two helicities here are the projections on opposite null screen vectors with the same ingoing principal radial vector.

For existence of a compatible exterior solution use the following sufficient hypotheses. The sources and target projections are smooth on the exterior, radially analytic there through the required angular derivatives, and have convergent Laurent expansions with a finite principal part and finitely many log powers near infinity. Convergence is locally uniform with those angular derivatives. In particular rational terms regular on the real exterior and a finite set of separated corrections with regular-singular expansions at infinity satisfy this condition. If a compatible full exterior solution is already given, these far-zone hypotheses are unnecessary.

Then a solution of **all** the order's field equations realizing both helicities exists in the exterior. It extends smoothly up to the future horizon when the targets extend jointly smoothly there. Lemma 5 constructs smooth two-sided extensions for the degree-derivative family. Lemma 9 gives a second proof of propagation when smooth two-sided scalar solutions are already supplied. No analyticity through the horizon is used in either continuation.

For the charged statement the prescribed extreme fields refer to the neutral seed, obtained by the inverse regular stationary transformation with matching potential constants. A nonzero separated coefficient multiplying the degree derivative in Lemma 5, with only analytic additional terms in that projection, obstructs an analytic perturbation through this order on both backgrounds. The result does not calculate that coefficient for any particular source. It concerns a perturbative sector at the background future horizon and does not assert a global stationary spacetime with a dissipative real zero mode.

## Lemma 1. A full exterior solution extends smoothly from its affine inputs

Suppose the stationary field equations hold on an open collar $0<x<\epsilon$. Choose radial gauge on that open collar. Suppose both ingoing stripped helicities for each field and the lower-order sources extend jointly smoothly through $x=0$ in regular angular charts. Then all radial-gauge fields extend jointly smoothly up to $x=0$, and the full equations hold there by continuity. The same statement is true for real-analytic inputs and analytic radial integration data. If inputs have a two-sided smooth extension, the transport ODE gives a two-sided smooth extension of the fields. The other equations on $x<0$ require a separate argument.

Proof. On real angles the Kerr screen factor is $(b+x)^2+a^2 y^2$, bounded away from zero near $x=0$. The coordinate metric, inverse metric and the principal affine frame are regular there. The transport equations (3), (6), (7), (8) contain no inverse power of $\Delta$. Their homogeneous fundamental matrices and inverse matrices have no pole on the collar, including $x=0$. Integrate successively from a positive $x_0$. Angular derivatives commute with smooth parameter-dependent integration over a compact radial interval. Equivalent regular screen patches cover the axis. The only extra requirement for a full solution is compatibility of the radial data with the remaining equations in the open collar. Vanishing of the remaining equations on the exterior implies vanishing of all their exterior jets at the horizon. It does not imply vanishing on a smooth interior extension merely from equality of those jets.

Scope. This extension lemma requires a compatible exterior solution. A generic member of the zero-input homogeneous family of transport alone need not obey all field equations.

## Lemma 2. Formal exterior existence from conservation in the |m| >= 2 sector

Take a neutral Kerr seed and stationary Einstein and Maxwell sources satisfying the background divergence identities. Assume Laurent-log expansions at infinity with smooth angular coefficients, a finite upper power of $r$, and polynomial logarithms at each degree. For each azimuthal weight $|m|\ge2$ there is an all-orders formal stationary solution of the full linearized equations. No finite truncation or decay condition is used.

Use asymptotically Cartesian coordinates and the total azimuthal action on tensor components. Work downwards in the homogeneous power $k$ of a Cartesian metric perturbation or vector potential. The leading order acting on the unknown coefficient is the flat stationary Einstein or Maxwell operator. Kerr corrections cost at least one further inverse power. The uncorrected leading residual of degree $k-2$ is spatially divergence free by the exact background identities, since all higher coefficients have been solved. In the gravity case use the Einstein tensor before this step, not the Ricci tensor. Work in a flat trace-reversed variable $q_{\mu\nu}$ at this single degree. Solve the component Poisson equations in the formal harmonic-gauge reduction for $q_{\mu\nu}$, or in the Lorenz reduction for $A_\mu$.

For a scalar harmonic of degree $l$, the radial polynomial operator on the log coefficient is
$$
 (\partial_t+k)(\partial_t+k+1)-l(l+1), \qquad t=\log r .
$$
This acts surjectively on polynomials, allowing the degree to increase by one at the simple resonance. Degrees of log terms remain finite at every fixed radial power. Inverse coefficients grow at most polynomially in $l$, preserving smooth angular data. By divergence freedom the gauge defects $\partial^i q_{i\mu}$ and $\partial^i A_i$ are harmonic homogeneous functions of power $k-1$ without logarithms. Correct them by adding homogeneous harmonic fields of power $k$.

Here is the range proof for that last assertion. Use $H_l$ for solid harmonic polynomials of degree $l$, with the rotation-invariant Fischer inner product. Signs from the spatial metric can be absorbed in the chosen correction. The scalar-defect map is divergence of a vector, the spatial gravity defect map is divergence of a symmetric tensor. Their domains are independent since the time-space and space-space components of the trace-reversed metric can be set independently.

* For $k\ge1$, differentiation maps $H_k$ into $H_{k-1}$. Its adjoint is multiplication by $x_i$ followed by harmonic projection. If the adjoint to symmetric divergence kills a target $C_j$, each $x_i C_i$ (no sum) is divisible by $|x|^2$ from its zero harmonic part. The quadratic is coprime to $x_i$, and a harmonic polynomial divisible by $|x|^2$ vanishes. Thus each $C_i=0$. The scalar-defect argument is identical.
* For $k=-L-1\le-1$, use the representation $r^{-2L-1}H_L$. Differentiation acts as $-(2L+1)$ times harmonic projection of $x_i H_L$ into degree $L+1$, with the new radial weight. Indeed $\operatorname{pr}_{L+1}(x_iP)=x_iP-r^2\partial_iP/(2L+1)$. Thus the adjoint of symmetric divergence is a nonzero multiple of the symmetrized derivative of a degree-$L+1$ harmonic polynomial vector. Its kernel consists only of Euclidean Killing fields, since differentiating the Killing equation and cycling the indices gives zero second derivative. At positive degree only linear rotations survive, of weights $|m|\le1$. The scalar derivative has no kernel at positive degree.
* For $k=0$ the target has angular degree zero. Scalars or vectors of that degree have $|m|\le1$.

All maps are rotation equivariant, so the stated surjectivity on the desired azimuthal sector follows. Correcting the gauge defects now solves the full leading flat field equations at power $k-2$. Repeating yields the all-orders formal solution. There is no claim of convergence in this particular gauge. A formal change to a regular-at-horizon ingoing chart is permitted at infinity because stationary azimuthal shifts have Laurent expansions there. Formal radial gauge fixing uses the integrations in transport (19) and stays within Laurent-log series.

## Lemma 3. Formal matching of both extreme helicities without a sourced Hertz completeness assumption

Assume in addition that the target pair of stripped extreme components for each spin $j=1,2$ satisfies the correct sourced, stationary linear Teukolsky equations and has a formal Laurent-log expansion with smooth spin-weighted angular coefficients and finite highest power. Use the affine components in a spin dyad, multiplied by the regular factors of transport's tetrad conversion. For gravity the stripped component has leading behavior a nonzero constant times $r^{-2} S\delta C(k,e_\sigma,k,e_\sigma)$, for electromagnetism a nonzero constant times $r^{-1}\sqrt S\,F(k,e_\sigma)$. Keep the standard $r-\sigma iay$ factors in the exact definition. For second and higher perturbative orders subtract all known lower-order terms in the scalar definitions and source equations before applying this lemma.

The formal solution of Lemma 2 can be chosen to match **both** prescribed extremes to all orders. At each Cartesian power $k_*$, first solve the full equations at that degree by Lemma 2. Extend these data provisionally to all lower orders by the same lemma. The difference of its stripped extremes and the targets obeys the homogeneous Teukolsky equations. The coefficient at radial degree $k_*-j$ depends only on Cartesian field coefficients at $k_*$ and above. Assume that higher radial degrees have already been matched. The angular projection of the top unmatched coefficient on degree $l$ is killed by
$$
  (\partial_t+k_*-l)(\partial_t+k_*+l+1),\qquad t=\log r,
$$
as follows from the leading stationary radial operator in the statement. The only polynomial kernel consists of constants at $k_*=l,-l-1$. Thus the discrepancy at this degree is log-free and has that one harmonic degree. Start the downward induction above the highest radial degrees of the source and targets. If both gravity and Maxwell are present at this order they decouple on the neutral seed.

To see that the harmonic freedom surjects onto the two top coefficients, evaluate the flat limit in signature +---. At the point of evaluation let $n$ be the unit radial spatial vector and $m_\sigma=e_\theta+i\sigma e_\phi$. Then $n\times m_\sigma=-i\sigma m_\sigma$, $k=-\partial_t+n$, and $e_\sigma=-(r/\sqrt S)m_\sigma+O(1)$. The following potentials are ordinary homogeneous scalar harmonics of degree $k_*$ and angular degree $l$. For gravity choose
$$
 h_{tt}=2U,\qquad h_{ij}=2U\delta_{ij},\qquad
 h_{ti}=W_i,\qquad \vec W=-\frac{2\,\vec x\times\nabla V}{k_*+1}.
$$
The denominator is nonzero in these modes. The vector has zero divergence, harmonic components and curl $2\nabla V$, since
$\nabla\times(\vec x\times\nabla V)=-(k_*+1)\nabla V$. These fields satisfy the homogeneous linearized vacuum equations. The flat first-kind Riemann formula gives
$$
 R^{(1)}(k,m_\sigma,k,m_\sigma)
   =-2\,m_\sigma^i m_\sigma^j\partial_i\partial_j(U-i\sigma V).
$$
The two scalar terms are the time-time and spatial sectional curvatures. The mixed term is $-2R^{(1)}(t,m_\sigma,n,m_\sigma)$ with $R^{(1)}(t,m_\sigma,n,m_\sigma)=\tfrac12\partial_{m_\sigma}[(n\times m_\sigma)\cdot\nabla\times \vec W]$, holding the evaluating vectors fixed. For Maxwell take
$$
 A_t=\Phi,\qquad \vec A=-\frac{\vec x\times\nabla\Psi}{k_*+1}.
 \qquad F(k,m_\sigma)=m_\sigma^i\partial_i(\Phi-i\sigma\Psi).
$$
These are component formulas for covariant spatial potentials with the Euclidean gradient and curl. The trace in the tangential Cartesian Hessian vanishes upon contraction with $m_\sigma m_\sigma$. Up to the factors $r^{-j}$, the angular operators are the spin-raising or spin-lowering operators iterated $j$ times on a scalar, with nonzero factors of magnitude $\sqrt{(l+j)!/(l-j)!}$ for the indicated unnormalized dyad. Equivalently use the squared gradient norm $l(l+1)$ and the integrated tracefree Hessian norm $(l-1)l(l+1)(l+2)/2$ on the unit sphere. The two maps have equal nonzero norms by rotation covariance and complex conjugation on the scalar harmonic representation. The complex combinations $U-i\sigma V$ and $\Phi-i\sigma\Psi$ are independently specifiable for both signs. For real fields impose the paired $-m$ reality condition afterwards.

This freedom changes neither a previously matched degree nor the already solved equations at this degree. Continue downward. The leading scalar extracted after a diffeomorphism is unchanged since Kerr is type D and the seed Maxwell field is zero. This matching is entirely formal with triangular dependence on previously chosen coefficients. No infinite mode sum of radial homogeneous Hertz potentials and no uniform inverse-Starobinsky estimate is needed. The assumption $|m|\ge2$ excludes the mass, spin, charge and force sectors in the range proof, including the Maxwell dipole.

## Lemma 4. Realization on the exterior and continuation to the horizon

Assume the prescribed affine data and Ricci/Maxwell sources are jointly smooth on $r>b$, real analytic in $r$ there including the needed angular derivatives, and admit convergent Laurent-log expansions near infinity with finitely many log powers, locally uniformly through those derivatives. This holds for rational inputs with poles away from the exterior, plus a finite sum of separated, radially analytic corrections with regular-singular expansions at infinity. It must be checked anew for infinite angular sums.

Apply Lemmas 2 and 3 and formally fix the radial gauge. Caution about regularity of angular variables at the axes is addressed below. The all-orders formal transport solution is a convergent one near infinity. Indeed transport (16) uses a finite rational fundamental matrix and its inverse, so integrating convergent Laurent-log forcing with a finite principal part again gives convergent Laurent-log expansions near infinity. Constants are fixed by the formal solution. Differentiation through a finite number of angular derivatives is valid by the same argument, extending the finite jet system as needed. Alternatively construct successive actual fields by integrating the triangular equations at a fixed angular parameter with their chosen formal constants and differentiate the result. All full-equation residuals have convergent Laurent-log expansions and their formal coefficients vanish identically. Hence the full equations hold on an open exterior annulus. For fixed angle the fields and the angular derivatives needed in those residuals are analytic throughout the connected exterior by transport with analytic radial data and no real exterior pole. The identity theorem now gives the full equations throughout. Lemma 1 gives the smooth future-horizon limit, and Lemma 5 gives a full two-sided solution when its stronger input conditions are met.

Angular patches. The one-form $n_A dx^A$ on the screen and its exterior derivative are regular on the sphere. In the $w=i\phi$ notation the singular chart coefficients are those of the polar basis. Tensor reconstruction of the two tracefree components and the trace uses the nonsingular round metric and complex null dyads chosen on smooth patches. The radial equations are tensorial in this angular data, and all free formal data in the Cartesian construction are smooth tensors. Thus uniqueness of the solution with the chosen formal coefficients, applied on angular overlaps, gives a smooth global sphere. The tensor form also avoids assigning an independent value to a polar basis at its coordinate singularity.

Scope. If only local analytic lower orders near $x=0$ are assumed with no exterior behavior, Lemmas 2-4 as stated need extra input. Likewise absence of a compatible sourced Teukolsky identity, nonconservation of the prescribed source, or omission of one helicity prevents this particular inference.

## Lemma 5. Two-sided continuation by a common complex half-disk

Let $p=iam\ne0,\ j=1,2,\ n=\nu-j,\ \mu=\nu+j,\ z=2p+xt$, and put
$$
 U_\nu(x)=\Gamma(2\nu+1)^{-1}\int_0^\infty e^{-t}t^\mu z^n\,dt .
$$
For ${\rm Im}\,p>0$ use the upper half-plane for $x$, reversing both signs when ${\rm Im}\,p<0$. Use the determination of the logarithm with argument in $(0,\pi)$ for the upper case and $(-\pi,0)$ for the lower. On the closed half-disk one has $|z|\ge 2|p|$. On bounded $x$ sets one also has $|z|\le C(1+t)$. For $\nu$ in a small complex disk about any integer $l\ge j$, $k$ radial derivatives insert $n^{\underline{k}} t^k z^{-k}$; degree derivatives insert powers of $\log t,\log z$ and derivatives of the inverse gamma factor. For each fixed derivative order there is an integrable majorant uniform on that closed half-disk. The integrals are holomorphic in its interior and smooth up to the diameter including 0 with all derivative limits independent of the approach. Away from the origin both real rays have holomorphic neighborhoods by taking an angular sector avoiding the cut ray $-p\,\mathbb R_+$. At a fixed negative real $x$ the same determination extends locally, by continuity and ${\rm Re}\,x\ne0$. In particular no singular oscillatory homogeneous branch is introduced on the negative ray.

The explicit verification is
$$
 L_\nu(e^{-t}t^\mu z^n)
 = -2pn\,\partial_t(e^{-t}t^{\mu+1}z^{n-1}),
\quad L_\nu=x^2\partial_x^2+[2(j+1)x+2p]\partial_x-(\nu-j)(\nu+j+1).
$$
The endpoints vanish. Differentiating in $\nu$ at $l$ gives $L_l\,\partial_\nu U_\nu|_l=(2l+1)U_l$. The leading coefficient of the polynomial $U_l$ is 1.

Now suppose the remaining terms of the prescribed input have a common holomorphic extension to a neighborhood of $x=0$, or more generally the same half-disk regularity through the needed angular derivatives. Take the disk small enough to avoid the screen poles and any other radial singularities. All the ingoing helicities at fixed $m$ use the same $p$, since complex conjugating the equations and replacing $m$ by $-m$ leaves $iam$ unchanged. Opposite total Fourier modes are continued separately before forming real fields. In particular no illicit holomorphic continuation of complex conjugation of a nonanalytic solution is needed. At a fixed perturbative order all lower-order products have been placed in the prescribed sources.

Start transport at a positive real point with data of the compatible full exterior solution. Its fundamental matrices are holomorphic and invertible on this disk. Integrate on the simply connected open half-disk using the chosen continuation of the prescribed data. The integral over an arc of radius $\epsilon$ is $O(\epsilon)$ by uniform boundedness, so the two real limits at zero agree. More directly, integration along straight segments on the convex closed half-disk yields the same continuous primitive, smooth to its boundary by differentiating the integrand and using the ODE. The same holds for all needed angular derivatives locally uniformly. Each remaining full field-equation residual is holomorphic in the interior and extends to a neighborhood of the positive real interval where it is zero. Hence the identity theorem gives zero throughout the open half-disk. Smooth boundary values give a common two-sided full solution. This argument avoids an inference of analytic continuation through the point $x=0$ itself.

A convenient determination of the logarithm has cut along $-p\,\mathbb R_+$ in the $z$-plane. Thus at the negative real $x$-ray one uses the continuation across the negative real $z$-axis when required. A fixed principal-log cut on that axis would introduce a spurious discontinuity outside the open half-disk.

## Lemma 6. What factorial divergence proves

Use the background analytic atlas of regular ingoing coordinates, with analytic nonsingular angular charts at the poles. By a factorially divergent transverse series mean a series for which the Taylor coefficients, after dividing the derivatives by $n!$, have unbounded $n$-th root along a subsequence. Growth of the derivatives like $C^n n!$ alone is compatible with analyticity. With this distinction, a divergent transverse Taylor series in one nonzero regular neutral-seed extreme scalar rules out an analytic representative for the perturbative fields through that order, under the gauge conditions below.

The neutral order-$N$ affine extreme Weyl projection is a linear analytic-coefficient differential expression of order two in $h_N$ plus analytic lower-order terms. Its first variation kills ${\cal L}_{X_N}g_0$ for arbitrary smooth $X_N$. Indeed a diffeomorphism changes the background Weyl tensor by a Lie derivative. In evaluating the derivative on two copies of each principal null vector and the same null screen vector, all single-leg replacements vanish. The potentially boost-weight-zero terms have two identical screen helicities and vanish on type D. The derivative of the identically zero background projection also vanishes. Maxwell on a neutral background has the same property because $F_0=0$, and $d\lambda_N$ drops out. A possible tetrad extension at order $N$ likewise contributes no new extreme component at that order. The ingoing affine normalization must be related to the tested scalar by analytic nonzero weights at the point considered. A bare Kinnersley boost needs its known powers of $\Delta$ removed.

If *all coefficients of the transformed fields through order N* were analytic, an arbitrary smooth lower-order diffeomorphism relating their original analytic lower orders to the transformed ones is forced to be analytic at each order below N. To see this, let ${\cal L}_X g_0=H$ be analytic after subtracting previously identified analytic terms. The naturality of the Levi-Civita connection gives
$$
 ({\cal L}_X\Gamma)^a{}_{bc}
  =\tfrac12g_0^{ad}(\nabla_b H_{cd}+\nabla_c H_{bd}-\nabla_d H_{bc}).
$$
In coordinates the left side is $\partial_b\partial_c X^a$ plus a linear combination of $X,\partial X$ with analytic coefficients. Thus $X,\partial X$ satisfy a first-order analytic affine system in every coordinate direction. Integrate along short straight segments from a fixed point to conclude analyticity by analytic dependence of ODEs. This works in Lorentz signature without ellipticity. Use the formal product of exponentials of gauge generators order by order, or equivalently the Taylor coefficients of an identification map with the lower coefficients removed. The zeroth-order transition between analytic descriptions of the same background is analytic by the same argument applied to its connection-transformation equation. Maxwell potential ambiguities can be avoided by working directly with the field strength.

Hence every change in the tested order-$N$ scalar from lower-order gauge or analytic frame choices is analytic. It cannot cancel factorial divergence. If a full analytic field existed, evaluation on the chosen background analytic frame and a transverse analytic curve would have a convergent series. This contradiction also applies when the reported divergent series is a projection onto a fixed nontrivial spherical harmonic on the entire compact sphere. A jointly analytic field on a neighborhood of that sphere admits uniform radial Cauchy bounds by a finite chart cover. Projection against a fixed smooth weight preserves such bounds. For a nonzero finite sum, at least one angular location has a nonanalytic transverse series if the only nonanalytic terms are finitely many separated functions times analytic angular factors. One may choose a finite set of sampling points that separates the linearly independent angular functions. No assertion of divergence at every nodal point is made.

Limits. An arbitrary nonanalytic tetrad, a nonanalytic reparametrization of the transverse curve on an otherwise analytic manifold, or a lower-order gauge making the lower fields nonanalytic can spoil a bare component test. Here the analytic atlas and analytic lower orders are part of the test. The conclusion concerns the perturbation coefficients through order N in an admissible smooth identification. It is not a theorem that no exact finite-amplitude family can be analytic in space for each nonzero amplitude without analytic or sufficiently uniform dependence on that amplitude.

## Lemma 7. The smooth and analytic categories survive charging in both directions

For this section only use signature $(-+++)$, the orientation ${\rm vol}_{tr\theta\phi}>0$, and the four-dimensional stationary electrovac map for the equations derived from $R-F^2$. Write $K=\partial_v,\ k=K^\flat,\ f=-K^2,\ \mathcal F=F+i*F,\ \mathcal K=dk+i*dk$. On a flow box take
$$
 d\Phi=i_K\mathcal F,\qquad d\mathcal E=i_K\mathcal K-2\bar\Phi\,d\Phi,\quad
 D=H+A\mathcal E+s\Phi,\quad C=D\bar D,
$$
with $c_H=M/b,\ s=Q/b,\ A=(1-c_H)/2,\ H=(1+c_H)/2$. The symbol $s$ in this section denotes the boost parameter. It is unrelated to screen notation. For the neutral seed at $r=b+x$, $D_0=(M+x+iay)/(b+x+iay)$. Thus the forward and inverse background denominators are nonzero in a common neighborhood of the extremal horizon, since $M,b>0$. The transformation leaves $x$ and the ingoing azimuth unchanged. It has no division by the surface gravity and does not require $K$ to be timelike. In particular $K$ is nonvanishing even where it is null.

For clarity the charging prescription uses
$$
 \mathcal E'=(A+H\mathcal E-s\Phi)/D,\quad
 \Phi'=[s(1-\mathcal E)/2+c_H\Phi]/D,\quad
 \mathcal Z=A\mathcal K+(s-2A\bar\Phi)\mathcal F,\quad
 W=2\operatorname{Re}(\bar D\mathcal Z).
$$
Take $\beta$ invariant with $d\beta=W,\ \beta(K)=1-C$. The Einstein-Maxwell equations give $dW=0,\ i_KW=dC$. Hence $W-d[(1-C)dv]$ is closed and basic. A primitive on a contractible base is obtained by an ordinary straight-segment homotopy, preserving joint smoothness and real analyticity. The same holds for the Ernst potentials. Then, for the pointwise linear map $L=I+K\otimes\beta/C$,
$$
 g'=C L^*g,\qquad
 \mathcal F'=C L^*\left[
   \frac{-s\mathcal K/2+(c_H+s\bar\Phi)\mathcal F-\Phi'\mathcal Z}{D}
 \right].
$$
Electrovac preservation follows from the stationary orbit-space sigma-model isometry where $f\ne0$, together with the regular four-dimensional lift and continuity at its zero set. Specifically $(\xi,\zeta)=(1-\mathcal E,2\Phi)/(1+\mathcal E)$ transforms by the matrix with diagonal entries $c_H$ and off-diagonal entries $s$, preserving $\mathrm{diag}(1,-1)$. The orbit metric $fg+k\otimes k$ is unchanged. The lift follows from $C(d\mathcal E'+2\bar\Phi' d\Phi')=d\mathcal E+2\bar\Phi d\Phi-2f\,dD/D$ and $d\beta=W$. To check closure, use $d\mathcal K=2d\bar\Phi\wedge\mathcal F$ from Einstein-Maxwell and $d\mathcal F=0$. Thus $d\mathcal Z=0,\ i_K\mathcal Z=dD$. Opposite dualities give $\overline{\mathcal Z}\wedge\mathcal Z=0$, whose contraction implies $2{\rm Re}(d\bar D\wedge\mathcal Z)=0$ and hence $dW=0$. The background $f\ne0$ set is dense in the collar. A nonzero Fourier weight also removes the angular two-form period obstruction for that coefficient. Indeed a stationary closed differential form of azimuthal weight $im$ on a sphere collar is exact by Cartan's formula with primitive $\iota_{\partial_\phi}\omega/(im)$. If lower orders contain zero modes, their periods must already have been fixed consistently. This is a perturbative statement in a specified sector.

**Explicit inverse.** Reverse $s$, keeping the same potential normalization. Then $D_b=1/D,\ C_b=1/C$, and $\mathcal E,\Phi$ are recovered algebraically. The admissible inverse one-form is exactly $\beta_b=-\beta/C$. To see this, $L K=K/C$, and self-dual forms are uniquely determined by contraction with a non-null $K$. Consequently
$$
 \mathcal Z_b=-(C/D^2)L^*\mathcal Z,\qquad
 W_b=-C^{-1}L^*W=-W/C+dC\wedge\beta/C^2=d(-\beta/C).
$$
The identities extend by density where $K$ is null. Also $\beta_b(K)=1-C_b$, and $L_b=L^{-1}=I-K\otimes\beta$. Thus the metric is recovered exactly. The Maxwell field follows from the recovered $\Phi$, self-duality and the same density argument. Other local choices of primitive give a stationary time shift. Accordingly if the charged field through order $N$ admitted an analytic representative, the inverse boost with analytic local primitives would give an analytic neutral representative. The potential constants have to match the inverse map, but changing the integration path of an exact form is irrelevant locally. Even if a candidate analytic representative uses a nonstationary identification, its transported Killing field obeys an analytic inhomogeneous Killing equation order by order by Lemma 6. It is therefore analytic and can be rectified in analytic coordinates near this nonzero vector field. This proves the neutral obstruction survives charging. No claim is made that one raw charged NP component in an independently varied tetrad is gauge invariant.

Future character is local here. For stationary normals $n$, $g'^{-1}n=C^{-1}[g^{-1}n-\beta(g^{-1}n)K]$. On the extremal background this maps the generator with angular velocity $a/(b^2+a^2)$ to a positive multiple of the one with angular velocity $a/(M^2+a^2)$. It gives the same regular future-crossing chart, with $x=0$ the common background horizon. The conclusion concerns smooth perturbative coefficients across that horizon. It neither constructs a teleological perturbed event horizon nor guarantees stationarity of a real dissipative zero mode.

## Lemma 8. Explicit transverse growth and angular cancellations

From Lemma 5 the Taylor coefficient of order $k$ in $U_\nu$ is
$$
 \binom{\nu-j}{k}(2p)^{\nu-j-k}\Gamma(\nu+j+k+1)/\Gamma(2\nu+1).
$$
This is a statement about derivatives at the boundary, without interchanging the integral with an infinite Taylor sum. For $n=l-j$ and $k>n$ the coefficient $b_k$ of $\partial_\nu U_\nu|_l$ equals
$$
 b_k=(-1)^{k-n-1}\frac{n!(k-n-1)!}{k!}(2p)^{n-k}
                   \frac{(l+j+k)!}{(2l)!},
 \qquad \frac{b_{k+1}}{b_k}
   =-\frac{(k-n)(k+l+j+1)}{2p(k+1)}.
$$
No analytic local summand cancels this growth. Distinct separated angular projections on a compact sphere cannot mask it by summation if an individual projection is known to have this growth. For a single radial mode the smooth homogeneous ambiguity is polynomial. Indeed the second homogeneous mode has Wronskian proportional to $x^{-2(j+1)}e^{2p/x}$ with the nonzero-at-zero polynomial $U_l$. Two smooth solutions would have bounded Wronskian on the real axis, impossible for a nonzero constant multiplier of this expression when $p$ is imaginary. Thus the homogeneous freedom cannot alter the divergent coefficient sequence.

## Lemma 9. Direct propagation of the remaining equations for arbitrary smooth two-sided targets

There is a further independent way to close the characteristic issue. It uses the off-shell sourced Teukolsky identities and conservation. In particular it does not require finite mode sums or holomorphy in a common half-plane if the actual target scalars already solve the equations smoothly on both sides.

Write $P_{\mu\nu}$ for the remaining Ricci residual, using prescribed trace-reversed Einstein source, and $J^\mu$ for the Maxwell residual. Affine transport ensures $P_{k\mu}=0$, $J_k=0$. Lemma 4 supplies a compatible full exterior germ. The background identities imply
$$
 \nabla^a P_{ab}=\tfrac12\partial_b P,\qquad
 \nabla_a J^a=0,\qquad P={\rm tr}_g P_{ab}.
$$
The difference between the target and reconstructed extreme scalars is identically zero by transport. Applying the off-shell Teukolsky identities therefore leaves a homogeneous condition on each projected residual.

For gravity use the spin-two Teukolsky source in an ingoing principal tetrad. Set $u=ia,\ c=uy,\ d=\sigma c,\ \rho=-1/(r-d),\ \bar\rho=-1/(r+d)$ with the bar at fixed helicity. Let $B_\sigma=P(\hat b_\sigma,\hat b_\sigma)$, where $\hat b_\sigma=-\sqrt S\, e_{-\sigma}/(r-d)$. The $nn$ and $n\bar m$ source slots vanish identically since $n$ is proportional to $k$. Trace reversal does not affect these slots. The remaining spin-two source, up to nonzero regular multipliers on the real collar, is
$$
 0=(-\partial_r+7\rho)\left[
       \frac{1}{2\Sigma}(\partial_r-2\rho+\bar\rho)B_\sigma\right].
$$
This is an ordinary nonsingular radial equation also at $\Delta=0$. In deriving it on either punctured side one can first divide by the $\Delta^2$ tetrad factor and then extend the regular coefficients. Both $B_\sigma$ vanish identically, since the exterior data do. This disposes of the screen tracefree residual.

The trace obeys $P'+(2r/\Sigma)P=0$, obtained by taking the divergence of $P^a{}_b k^b=0$. Indeed the symmetric derivative of $k$ is $g'/2$, and the only contributing part is the angular block $q'=(2r/\Sigma)q$ since $P_{k\mu}=0$. Hence the trace vanishes and $P_{AB}=0$ on the screen. The remaining residual has the form $zN^2+2p_A N\,dx^A$, with new letters denoting residual components. Use the coordinate divergence formula $0=\Sigma^{-1}\partial_a(\Sigma P^a{}_b)-(\partial_b g_{ac})P^{ac}/2$ and project on $E_A$. It yields
$$
 (\partial_r+2r/\Sigma)p+D Q_0p=0,\quad
 \text{or}\quad p_\sigma'+\frac{2}{r+d}\,p_\sigma=0 .
$$
Here $D=dN$ as in transport, and $Q_0$ is the inverse screen metric. Specifically $P^a{}_{E_A}=-k^a p_A$, and projection of the divergence contributes $(\partial_B n_A)(Q_0p)^B$ while the metric derivative contributes $-(\partial_A n_B)(Q_0p)^B$. With $p=0$, the $T$ component gives $(\Sigma z)'=0$. All remaining gravitational components therefore vanish.

For Maxwell use the spin-one source identity, verified directly in propagate.wl. Define the density $j^\mu=\Sigma J^\mu$. The radial slot $J_k=0$ implies $j^v+u S j^w=0$. The remaining spin-one equations are
$$
 (r-d)\partial_r(j^y+\sigma S j^w)+2(j^y+\sigma S j^w)=0 .
$$
Both transverse densities then vanish. The same follows for $j^v$ and current conservation gives $(j^r)'=0$. This closes the Maxwell equations. The argument works on regular angular patches and then globally by smoothness.

This shows exactly what is imposed by the remaining equations. Arbitrary choices of radial integration data can have nonzero residuals at the initial sphere. Once a full germ has been selected and both extreme identities hold, the residuals propagate by regular radial equations through the extremal horizon. The complex half-disk construction is useful to supply the smooth two-sided scalars, but no Cauchy uniqueness theorem on a null surface is used.

## Verification record

All checks were run on the files accompanying this note. The first two use Wolfram Language. The symbolic residuals use polynomial or rational cancellation, away from displayed denominators. For the integral check $t>0,\ z\ne0$ and one continuous log branch are understood. For the nonzero tail use $k>l-j,\ l\ge j,\ p\ne0$. The physical branch sets $p=iam$ with real $a\ne0$, integer $m\ne0$. For the coordinate checks use $S\Sigma\ne0$, followed by tensorial continuation to other angular charts. No numerical tolerance is involved.

* **verify_extreme.wl** passed 13 symbolic checks. These include the integral total derivative, indicial and degree identities, tail recurrence, Wronskian, both flat Weyl and Maxwell signs, inverse Ernst transform and background generator normalization.
* **propagate.wl** passed 7 checks. These independently derive the last Ricci divergence equations in coordinates, reduce the Kinnersley $nn,\ n\bar m$-free gravity source after its powers of $\Delta$ are stripped, and check the off-shell Maxwell source equation for an arbitrary stationary Fourier potential of four arbitrary functions of $r,y$.
* **check_range.py** uses only exact rational arithmetic and independently constructs differentiated ordinary and Kelvin-transformed solid harmonics. It passed 1,716 pairs of radial degree and azimuthal weight, for $-26\le k\le25$ and $|m|\le |k|+3$. The only scalar defect was $k=m=0$. The three vector deficits at each of $k=-1,0$ were precisely $m=-1,0,1$. This finite check is separate from the representation-theoretic proof in Lemma 2.

For reproduction use Get on each Wolfram file and inspect the association of Boolean residuals. The range check runs with Python 3 and no packages. These checks concern the algebraic parts of the proof.

## Mathematical inputs

The scalar equations and separation used above are [Teukolsky's gravitational and electromagnetic perturbation equations](https://doi.org/10.1086/152444). The angular normalization in Lemma 3 follows the [spin-harmonic construction of Goldberg et al.](https://doi.org/10.1063/1.1705135). Related sourced reconstructions are described by Hollands and Toomani for the [metric](https://arxiv.org/abs/2405.18604) and [Maxwell potential](https://arxiv.org/abs/2008.08550). The formal range argument here uses the neutral equations and both helicities directly.

For related spacetime transformations see [Mars on the Ehlers group](https://arxiv.org/abs/gr-qc/0101020), [Radu's vacuum-to-electrovac construction](https://arxiv.org/abs/2610.09729) and [Huang, Li, Li and Zhu on the Harrison transformation](https://arxiv.org/abs/2611.16853). The inverse calculation in Lemma 7 concerns a local regular flow box. It uses no global black-hole uniqueness theorem.
