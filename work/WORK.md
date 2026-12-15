# What a finite cubic Love coefficient can measure

**Result.** The fixed-parameter in-phase connection has a well-defined symmetric fourth derivative obtained by integrating a specified induced-moment one-form along each radial loading path. Its mixed coefficient can also be inferred from the logarithmic slopes alone. This provides a calibrated nonlinear susceptibility, or a *ray Love coefficient in the radial connection convention*. The linear symplectic form fixes the units and the dual readout. It cannot determine a general finite local subtraction or prove that this susceptibility is a unique conservative Wilson coefficient. The mixed circulation of the same one-form tests reciprocity independently of gradient counterterms.

Use the [torque and flux conventions](TORQUE.md) and the resonant Green subtraction defined below. Assume the direct log law, the vanishing quadratic obstructions, and a complete choice of first-order waves. The scope is **every direction needed for the polarized experiment**, including the four choices of output. Reversing a low input into an unproved low output would invalidate a symmetric conclusion. The high-weight theorem below has no such exchange. The [neutral Maxwell 31 proof](MAXWELL31.md) handles the exceptional low test.

## 1. Normalize before symmetrizing

For real fields in the physical electric and magnetic convention, the response coordinate $D$ is paired with a source variation by
$$
 \langle D,\delta t\rangle
 =\sum_{\ell,m,P}\mu_{\ell m} D_{\ell m,P}^T\eta\,\delta t_{\ell,-m,P},
 \qquad\eta=\operatorname{diag}(1,-1),\qquad
 \mu_{\ell m}=\frac{2\ell+1}{2}\int_{-1}^1 H_{\ell m}^2 dy .
$$
This is the bilinear coefficient in the physical symplectic flux. The sum is over **both** signed weights. In a real spherical tensor basis the same formula is the pairing with the physical multipoles. For example let a leading solid potential be $t(n)=\mathcal E_L n^L/\ell!$ and the decay be $D(n)=(2\ell-1)!! I_L n^L/\ell!$. The STF angular integral gives
$$
 \frac{2\ell+1}{4\pi}\int D(n)\,\delta t(n)\,d\Omega
 = I_L\,\delta\mathcal E_L/\ell!.
$$
Use the opposite sign for the electric Maxwell potential $V=-A_t$. This convention follows from the couplings $+MU-QV$. In a real basis made from the **formal difference** of two chiral coefficients, first restore the physical factor of $i$ for each magnetic polarization.

If the source described by a physical column $v$ is the full separated incidence $t=S v$, the test on a separated decay is $S^T\mathcal G D$, where $\mathcal G$ implements the preceding pairing, including the reversal of the Fourier weight. Thus $D_{\rm phys}=\mathcal G_{\rm phys}^{-1}S^T\mathcal G D$ in the dual source coordinates. A single coefficient at the same $\ell$ in a chosen coordinate potential generally misses terms. The charging boost obeys $B^T\eta B=\eta$, hence either use charged signed pairs throughout or pull both source and test through $B^{-1}$. Keep $M,J,Q$, the spin direction, the clock and the source basis fixed during the derivative.

### Radial convention used here

Use a neutral separated output with spin magnitude $j$, signed weight $m_{\rm out}$ and degree $\ell$. Put $p=i m_{\rm out}a/d$, $d=\sqrt{M^2-Q^2-a^2}>0$. At generic radial degree $\nu$, choose unit pure Frobenius powers $x^{\nu-j}$ and $x^{-\nu-j-1}$ with $x=r-b$ on the seed. The regular solution has connection
$$
 {\cal R}_\nu=(2d)^{2\nu+1}
 \frac{\Gamma(-2\nu-1)\Gamma(\nu+1+j)\Gamma(\nu+1+p)}
 {\Gamma(2\nu+1)\Gamma(j-\nu)\Gamma(p-\nu)} .
$$
At integer $\ell$ take the two Gamma poles together. Write $K={\cal R}_\ell$. For a first growing log $\alpha$, subtract the meromorphic forced particular solution, the free regular applied wave and the degree derivatives of the two reference branches with the coefficient of the decay held at $K$. With length $R$ the remaining contribution is
$$
 k_{\rm conn}=\alpha\,\partial_\nu[R^{2(\ell-\nu)}{\cal R}_\nu]_{\nu=\ell},
 \qquad \partial_{\log R} k_{\rm conn}=\beta=-2K\alpha.
$$
Only the radial Green solution is differentiated. The angular harmonic stays at its physical integer degree. Expanding the Gamma ratio gives
$$
 k_{\rm conn}=\frac{\beta}{2}
 \left[\frac1p-2\log\frac{2d}{R}-H_{\ell-j}-H_{\ell+j}
 +2H_{2\ell+1}+2H_{2\ell}-2(\gamma_{\rm E}+\psi(1+p))
 -\sum_{k=1}^{\ell}\frac{2k}{k^2-p^2}\right],
$$
where $H_n$ is a harmonic number and $\psi$ is the digamma function. For nonzero real $m_{\rm out}a$ the reflection formula for $\psi$ gives the even connection factor times the applied log, $\pi\coth(\pi m_{\rm out}a/d)\,\beta/(2i)$. Take the continuous limit of the product at zero spin. These formulas are used **before** combining different degrees in a physical test.

## 2. Which work and which factorial?

Let $\mathcal D$ be the **third derivative** at zero source of the specified finite response in the homogeneous decay coordinates. Thus its cubic term is $\mathcal D(t,t,t)/3!$. Define the connection part of the induced-moment one-form and its straight-path primitive by
$$
 \vartheta_t(\delta t)=\frac{1}{3!}\langle\mathcal D(t,t,t),\delta t\rangle,
 \qquad
 L_{\rm ray}(t)=\int_0^1\vartheta_{\lambda t}(t)d\lambda
 =\frac{1}{4!}\langle\mathcal D(t,t,t),t\rangle .
$$
For four labeled vectors $v_i$ in the fixed source coordinates let
$$
 C_i=\langle \mathcal D(v_j,v_k,v_l),v_i\rangle,\qquad
 \boxed{\ \bar C=\partial_1\partial_2\partial_3\partial_4 L_{\rm ray}(0)
           =\frac14\sum_i C_i\ } .
$$
If an ordered computation gave a coefficient of $\epsilon^2\eta$ multiply it by $2!$, and multiply a coefficient of $\epsilon^3$ by $3!$, before taking the pairing. Equivalently, compute all labeled mixed derivatives from the start. The division by four then follows because there are four choices of test leg and $3!$ permutations of the other three.

This convention integrates **moment times source variation** in Lagrangian sign. For a Hamiltonian with explicit coupling $-\langle D,t\rangle$, the corresponding external parameter work has the opposite sign. Mechanical work written with **source times moment variation** differs by an endpoint term. The product rule gives $\int\langle dD,t\rangle=\langle D,t\rangle_{\rm end}-\int\langle D,dt\rangle$. Along this ray a homogeneous cubic response gives $3 L_{\rm ray}$ for the first integral. Thus sign, Legendre convention and endpoint bookkeeping must accompany a claimed work measurement. The distinction already occurs in the quadrupole problem treated by [Favata](https://arxiv.org/abs/gr-qc/0008061). The stationary calculation does not evaluate all mechanical work of the external supports.

For any smooth homogeneous cubic one-form the quartic $L_{\rm ray}$ is the unique homogeneous scalar for which $(\vartheta-dL_{\rm ray})_t(t)=0$. This follows from Euler's identity $t\cdot\partial L_{\rm ray}=4L_{\rm ray}$. It is the projection onto the fully symmetric component. Closure of $\vartheta$ is stronger and requires equality of the four $C_i$ on each quartet. Even a force with a nonzero curl can have a nonzero fully symmetric part.

## 3. Growth, crossing and the common scale

Use a signed quartet with $\sum m_i=0$. Write $A_{\hat i}$ for the third derivative of the growing log produced by the three other incident legs. Define
$$
 F_i=\langle K v_i,A_{\hat i}\rangle,\qquad
 \beta_i=\langle-2K A_{\hat i},v_i\rangle=2F_i .
$$
In these formulas $v_i$ stands for its complete separated representative. The last equality follows from skewness in the **signed** pairing. Here $\beta_i$ denotes the paired logarithm and carries its full factorial.

For clarity, the needed quartic identity can be derived within the admitted sectors. The first logs are cubic and the second-order representatives can be chosen log-free. Write the cubic growth and decay logs before subtracting the running applied field as $(A(t),B(t,D))$. Parity and the rank bound make $A$ independent of $D$ and give $B(t,0)=0$. Take one variation in an applied mode and the other in a free decay. The first log of their radial symplectic flux has to vanish. At that order no variation of the coefficients of the current contributes a log, so $\partial_D B=-(dA_t)^\dagger$. On the future graph $D=Kt$, the direct opposite-branch law gives $B=-K A$. Thus $(dA_t)^\dagger Kt=K A$. Pair with $t$ and use cubic homogeneity and skewness to get $3\langle Kt,A\rangle=-\langle Kt,A\rangle$. All steps can be read coefficientwise with the four distinct labels, yielding
$$
 \sum_i F_i=0,\qquad \partial_{\log R}\bar C=\tfrac14\sum_i\beta_i=0.
$$
This uses a **common** reference length. It applies to the full complex radial connection when all four directions are available. It does not identify independent finite changes of the four channel subtractions.

For real unit polarizations in the scalar potential convention the growth coefficients are real in the usual monic Fourier basis. A useful proof is to reflect $\phi\mapsto-\phi$ in the reduced equations. The diagonal orbit metric and the background scalars are fixed. Equivalently use $(t,\phi)\mapsto(-t,-\phi)$ and reverse the Maxwell field in four dimensions, preserving the charged background. Both electric and magnetic stationary potentials pull back as scalars in this combined operation. The two normalized radial projection signs interchange with $m\to-m$, so the fixed parity growing wave maps to the corresponding growing wave at $-m$ with unchanged leading coefficient. The cubic growth depends only on those waves. Simultaneous reversal of all signed weights therefore leaves the growth matrix unchanged, while reality conjugates it. This also holds for real linear combinations of the two physical polarizations in a reflection-compatible incidence dictionary. In a complex polarization basis one must first resolve the physical real directions or explicitly take the even part of the **connection factor** before multiplying the growth coefficient.

The in-phase signed projection of a real unit response is
$$
 C_i^\parallel=-\frac{\pi}{2i}\coth x_i\,\beta_i,\qquad
 x_i=\frac{\pi m_i a}{d}.
$$
The minus sign comes from the output weight $-m_i$. The factor multiplying the slope is common to every degree, species and polarization at that weight. It therefore passes through the entire dual test, including lower harmonics. In a phase scan use the cosine coefficient of the aligned real directions for this in-phase projection. A general complex contraction also includes a sine coefficient.

## 4. A universal reduction for three equal incident weights

Let the four signed legs have weights $(m,m,m,-3m)$ with $m>0$. Set $x=\pi ma/d$ and $T=\tanh x$. Every pair sum has absolute value $2m$. With the four high channels or the Maxwell exception, $\sum_{i=1}^3\beta_i=-\beta_4$, hence
$$
 \boxed{\displaystyle
 \bar C^\parallel
 =\frac{\pi}{8i}\big(\coth 3x+\coth x\big)\beta_4
 =\frac{1+T^2}{1+3T^2} C_4^\parallel .}
$$
No equality of degrees, species or the first three polarizations was used. The factor tends to one at zero spin and to one half on approach to extremality. For nonzero real spin it is positive and strictly less than one. Any nonzero $C_4^\parallel$ already proves failure of the four-way reciprocity of this connection. A zero of the ordered in-phase response gives a zero of its symmetric projection. Cancellation of the individual crossed responses need not follow when the three inputs differ.

One can measure the curl as well. Let the first three fields be in a single source space $U$, the fourth in the test space $W$, and take the difference between loading $U$ first then $W$ and the opposite loading order. In the term with all three $U$ labels and one $W$ label this difference has derivative
$$
 \Delta_{\rm loop}^\parallel
 =C_4^\parallel-\tfrac13(C_1^\parallel+C_2^\parallel+C_3^\parallel)
 =\frac{8T^2}{3(1+3T^2)}C_4^\parallel .
$$
Indeed the second path integrates the three possible final $U$ slots with $\int_0^1\lambda^2d\lambda=1/3$. A finite shift by a gradient cancels in this closed integral. When the first three fields coincide, the one-form is $C_1 t^2w\,dt/2+C_4t^3\,dw/6$ on the selected polarized monomial. Its integral counterclockwise around the rectangle is $(C_4-C_1)t^3w/6$.

## 5. Every high-weight charged experiment with $(2,2,2,-6)$

Take arbitrary degrees $\ell_i\ge |m_i|$ and real leading physical columns in an electromagnetic and gravitational pair at a fixed choice of parity. Include the lower applied harmonics in $S v_i$ before solving and in the opposite test. For every polarization and output degree at $+6$ the same factor $\pi\coth(6\pi a/d)/(2i)$ multiplies the corresponding slope. All terms in the physical $-6$ test are paired with this common factor. Each crossed test has output $-2$ and common factor $-\pi\coth(2\pi a/d)/(2i)$. The boost is a real isometry of the signed pairing. Thus the preceding expressions give both the symmetric derivative and loop for **any such charged quartet**, including 2266 in a Cartesian dictionary. One must use its actual spin-dependent $A_{\hat 4}$. There is no hypothesis that its growth equals a static result.

For example take $v_1=v_2=(22,\mathbf v)$, $v_3=(42,\mathbf w)$ and $v_4=(6,-6,\mathbf z)$ with the [monic electric reference](../cubic/DERIVATION.md). Let $\mathbf k_0=b^{15} h_{62}B\,\operatorname{diag}(1,-5/8)\,A(B^{-1}\mathbf v)B^{-1}\mathbf w$ be the coefficient of $\epsilon^2\eta$. Then
$$
 C_{4,0}=2\mu_{66}\,\mathbf z^T\eta\,\mathbf k_0,\qquad
 \boxed{\displaystyle
 \bar C^\parallel_{2246}= C_{4,0}\,\mathscr P_{66}(s)
 \frac{6\pi s}{4}\left[\coth(6\pi a/d)+\coth(2\pi a/d)\right].}
$$
The normalized pure-gravity value at $Q=a=0$ is $C_{4,0}/M^{15}=-67108864/22319572275$. The angular weight is $\mu_{66}=1024/231$ and $h_{62}=1024/1486485$. A pure electric Maxwell test uses the opposite sign of $\eta$. For 2266 the same formula uses $2\mu_{66}\mathbf z^T\eta\,b^{13}h_{62}B\,\operatorname{diag}(1,-5/8)B^{-1}\boldsymbol\alpha_{\hat 4}(s)$ in place of $C_{4,0}$ if $\boldsymbol\alpha_{\hat 4}$ denotes the **monomial** coefficient in the physical $+6$ output. A nonsectoral test needs the whole dual sum.

## 6. What the experiment does and does not establish

For a real weak source vary the relative phase and amplitudes and read the coefficient with three positive $m$ legs and one negative $3m$ leg, plus its conjugate. The intermediate weights of the specified term are nonzero. A lower order shift of a background charge or spin from a self-product has zero weight and a different amplitude and phase signature. It cannot enter this selected derivative. Keep the initial comparison parameters fixed and take the weak-field derivative before a long-time limit. One operational version uses matched near-zone multipole readings in separate preparations and fits the log coefficients to the same large-radius basis. The boxed relation then infers the in-phase projection without a finite polynomial fit. Calling this observable a *connection Love coefficient* states the normalization and the subtraction explicitly.

An eternally stationary real nonaxisymmetric tide on an isolated rotating hole is excluded by [the quadratic torque](TORQUE.md). For a quasi-static implementation, the ramp time would have to be long compared with the field relaxation times and short compared with secular evolution, or the background must be externally held and the work of that apparatus specified separately. A dynamical adiabatic theorem for all the mixed modes, all support work, and a complete nonlinear Dirichlet momentum in a finite cavity have not been derived here. The linear symplectic form calibrates the isolated homogeneous response after the stated subtraction. Nonlinear lower-field boundary terms require a separate prescription for a literal mechanical work measurement.

A finite redefinition $D\mapsto D+\mathcal G^{-1}\partial V_4$ preserves the canonical flux because the Hessian of $V_4$ is symmetric. It changes $L_{\rm ray}$ by $V_4$ and changes all $C_i$ by the same fourth derivative. For example for an electric Maxwell octupole with angular leading polynomial $v_3(n)$ an allowed rotational scalar is
$$
 \lambda\chi^2 M^{13}\int v_3(n)^4\,\frac{d\Omega}{4\pi}.
$$
Its $31,31,31,3{-}3$ angular average before the multinomial factor is $-1024/1876875$, so it shifts the ray result while preserving its static limit. Analogous products of the leading solid fields for 2246 and 2266 have averages $-8192/315315$ and $16384/8423415$ before symmetrization. A change in how the full field is divided between the point-source reference and the assigned moment can therefore move a finite Love number. It cannot move the logarithm or the specified connection *inferred from that logarithm*. The mixed circulation is also unchanged by this class of gradient shifts. Arbitrary nonpotential finite prescriptions have no such protection.

Finally a retarded induced one-form can include a dissipative contribution with its own fully symmetric projection. In a doubled description, a term linear in a difference source times a cubic force has just that freedom. The static ray alone cannot separate it from a term generated by a conservative potential. In-out matching or an independently specified conservative subtraction remains necessary for a unique local Wilson coefficient. The nonzero curl excludes a single scalar potential generating the **whole** retarded in-phase connection in general.

[work.wl](work.wl) checks the ray and loop factorials, hyperbolic ratios, boost, contact terms and static normalizations.
