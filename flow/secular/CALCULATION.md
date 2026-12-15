# A secular pair and its independent octupole log

## The question

Take a Kerr hole with $M=1$ and $0<|\chi|<1$. Let $u=i\chi$ and use Boyer–Lindquist $(t,r,y,w)$ with $y=\cos\theta$ and $w=i\phi$. The four-dimensional code uses signature $+---$ and $g_{tw}=-2u(1-y^2)/r+\cdots$. The applied potential is $-\delta g_{tt}/2$. Denote by $H_{lm}$ the **entire** future-regular, stationary, unit-amplitude linear mass wave, including its metric completion. The angular harmonics are monic as in the paper. The global stationary problem for a real tide is obstructed by the torque. Here we construct its local first secular variation.

Give independent labels to $G_{22},G_{2,-2},G_{33}$, subsequently setting $G_{2,-2}=\bar G_{22}$ on the real section. Write $P=G_{22}G_{2,-2}$ and $B=G_{33}$. The probes and the reference axes have a prescribed orientation. Their amplitudes are held fixed. The first-order data are future waves. The zero-azimuth pair is allowed to change the spin linearly in time, with constant mass. This sector has zero Killing-energy flux at zero pattern frequency. It has no polar force dipole by parity. There is no independent changing mass, applied wave, acceleration or changing spin direction in this pair. The $m=1$ mass pair with the octupole has a polar force completion, and is centered by the [transverse prescription](../transverse/README.md).

The expansion is a derivative at vanishing amplitudes at finite time and radius. For actual small amplitudes one needs $|G_{lm}|r^{l+1}\ll1$ and a change in spin small on the time interval and annulus considered. The result is local in the matching region. Transient data, existence over a secular time, a fully matched horizon solution at every order and transport to a radiation detector are separate problems.

## Determination of the changing spin

Set $L=\ln(r/R)$ and reserve two terms with unknown coefficients $A,C$ in the pair,
$$
 P\,D\,\partial_u g_{\rm Kerr},\qquad D=At+CL .
$$
All derivatives in $u$ are taken at fixed $M$ and fixed chart, **before** numerical evaluation of the spin. At cubic order include the corresponding term $PB\,D\,\partial_u H_{33}$. The derivative acts on the entire wave at fixed applied amplitude, including the coefficients that decay at infinity. Acting only on the background would leave an uncanceled time-dependent cubic equation.

The metric grading assigns $d=2,2,3$ to the three first-order fields. On each product the nominal radial degree is the sum of those numbers. An ordinary metric coefficient at descent $n$ has power $r^{d-n}$ in Cartesian components. Each covariant angular index contributes an extra power of $r$. An explicit time derivative of $D$ therefore enters the metric recursion one grade earlier than its radial derivative. The terms multiplying $t$ and $L$ from the parameter variation alone cancel by differentiation of the Kerr and first-order equations. Derivatives of $D$ survive. They must be kept in the ordinary equations.

Use the angular tensor gauge of [the four-dimensional metric solver](../physical/kerr_metric.py). In the monopole set the angular radius perturbation and the mixed time-radial perturbation to zero. Set the axial degree-one $h_{rw}$ to zero at each grade, allowing a separate test of the radial rotation at grade zero. For a covariant axisymmetric angular component define its projection onto the axial dipole by
$$
 {\cal P}F=\frac34\int_{-1}^1 F_w\,dy,\qquad
 X_w=1-y^2,\qquad {\cal P}X=1 .
$$
The flat stationary indicial equations have two successive missing axial rows. The first is the degree-one $r w$ equation at Cartesian power $k=-1$. The second is the $t w$ equation at $k=-2$, where the homogeneous spin wave occurs. The projected Ricci residuals from the previous grades plus the new commutator columns are
$$
 \begin{aligned}
 {\cal P}[r^{-2}] R_{rw}&=\frac{512}{15}u(1-3u^2)+3A,\\
 {\cal P}[r^{-3}] R_{tw}&=\frac{1024}{15}u(1-3u^2)+3C .
 \end{aligned}
$$
The first equation is imposed before evaluating the second. The label product $P$ is suppressed. For example the leading time-linear perturbation has $h_{tw}=-2At(1-y^2)/r$. The flat mixed Ricci variation gives $3A(1-y^2)/r^2$. The code obtains both pivot coefficients by applying the field operator to the unit variations independently of the ordinary sources. All the ordinary indicial equations are then solved and checked, including the two rows used for the pivots.

Thus $A=-512u(1-3u^2)/45$ and $C=2A$. In physical variables
$$
 \dot J_H/P=-\frac{512}{45}\chi(1+3\chi^2).
$$
This is also the rate from [the linear horizon calculation](../../work/TORQUE.md) with $\mu_{22}=8/3$, $h_{22}=8/15$ and $m=2$. The product of the two conjugate amplitudes is counted once. A real cosine of peak amplitude $A_c$ has $P=A_c^2/4$.

The two pivots fix the change in spin in this calculation. The separation between its time and radial parts depends on the clock. Restoring $M$ gives the combination $t+2M\ln(r/R)$ up to an ordinary choice of epoch in Boyer–Lindquist coordinates. A shift $T=t+\kappa L$ changes $D$ to $A T+(2-\kappa)A L$ in mass units. At $\kappa=2$ the entire change in spin is proportional to $T$. The derivative of $L$ supplies ordinary terms when a tensor is pulled back. The Jacobian must also act on all other waves.

## A second extraction of the lower log

The orbit calculation in [orbit_pair.py](orbit_pair.py) uses the shifted radial coordinate $x_{\rm rad}=r-1$. The leading nontrivial test stops at $x_{\rm rad}^0$ on the pair. The obstruction in the next grade is the axial curl of the required mixed Ricci coefficient, $1024u(1-3u^2)/15=-6A$. For the two aligned quadrupoles it vanishes.

One can continue the part even under simultaneous reversal of time and azimuth on the zero-azimuth pair. This is the circular sector. A single time derivative of the circular Kerr metric is odd under the reversal. The linear commutator of $t$ with the spin variation thus affects the complementary sector. In the circular sector the stationary calculation already shows the log in the twist dipole,
$$
 [x_{\rm rad}^{-2} L]\,\delta\xi
  =\frac{1024}{45}u(1-3u^2)y,\qquad
 \xi=\frac1{x_{\rm rad}+uy}.
$$
To identify the whole log, call the pair variations of $1/\xi$ and $1/\bar\xi$ multiplying $L$ by $a,b$. A meridional displacement with $X^x=(a+b)/2$ and $X^y=(a-b-2Cy)/(2u)$ accounts for the departure from $C\partial_u$ in the potentials. The script then checks the log of the orbit metric against $C\partial_u\gamma+\mathcal L_X\gamma$ in every component. The check reaches grade 13 for the potentials and grade 11 for the metric, the latter bound allowing the two descending powers used in solving for $X^y$. It gives $C=2A$ for the conjugate pair and zero for the aligned pair. This projection by itself does not solve the odd sector. The four-dimensional calculation does.

## Cubic field equations and readout

The secular contribution can be implemented by ordinary differentiation. Let $g=g_{\rm Kerr}+B H_{33}$ to first order in $B$ and $h=\partial_u g$. After the explicit multiple of $D$ is removed, the residual change in the connection is
$$
 C^k{}_{ij}=\frac12 g^{kn}
 \left[D_{,i}h_{jn}+D_{,j}h_{in}-D_{,n}h_{ij}\right].
$$
The source that remains in the Ricci tensor per unit $P$ is
$$
 \nabla_k C^k{}_{ij}-\nabla_j C^k{}_{ik}
 +D_{,k}\,\partial_u\Gamma^k{}_{ij}
 -D_{,j}\,\partial_u\Gamma^k{}_{ik}.
$$
The covariant derivatives include the connection of the probe to first order. The ordinary pair and all other products of the first-order waves are included by the polarized vacuum solver. In particular, the spin derivative of the probe is retained wherever the metric, inverse metric or connection is differentiated. This prescription is tested independently below.

Remove the parameter variation $PB\, D\,\partial_u H_{33}$ in the same angular and time convention used on the pair. The remaining cubic log obeys the **homogeneous stationary equations**. This follows from the cancellation of all explicit $D$ terms and the absence of other lower logarithms in the comparison frame. Read the coefficients of the *complete* future waves at degrees five, four and three in succession. The independent unit decay at degree three is left over at $r^{-4}$. Denote its coefficient by $\beta_*$. This gives an operational definition that also works on a resliced metric. The asterisk indicates removal of the measured change of spin before decomposing the log.

With all remaining ordinary homogeneous slots of the forced axisymmetric pair set to zero in the four-dimensional solver and $P B$ removed, the equations give
$$
 \begin{aligned}
 \alpha_5&=\frac{3136}{715},\qquad
 \alpha_4=\frac{30464}{2475}u,\qquad
 \alpha_3=\frac{896+155072u^2}{1485}-\frac{512}{315}u^3,\\
 K&=-\frac8{35}u(1-8u^2)(1-5u^2/4),\\
 \beta_*&=K\left[-2\frac{896+155072u^2}{1485}
          +\frac{64u(45360+132277u^2)}{33075}\right].
 \end{aligned}
$$
The coefficient at degree four uses the helicity-difference basis of the code. The degree-five and degree-three mass coefficients and the decay use the physical mass potential convention. In the orbit radial gauge with its own zero transverse shift, $\alpha_3$ instead has imaginary part supplied by $256u^3/105$. The common even part agrees. The real radial chart change of azimuth can shift the phase by a multiple of the applied wave.

In particular, for fixed real input amplitudes,
$$
 \boxed{\ \beta_*^{\rm odd}=-2K\operatorname{Re}\alpha_3,\qquad
 \beta_*^{\rm odd}=\tfrac12\big[\beta_*(u)-\beta_*(-u)\big]\ } .
$$
This equation is established by the direct field calculation for the stated monomial. A forced zero azimuth lies outside the stationary transfer theorem. The extra term in the displayed exact $\beta_*$ illustrates the need to specify which component is compared. For a real fixed-profile source the odd part here is its purely imaginary coefficient. Arbitrarily retuning a phase drive separately at different spins would define another family of experiments.

## What needs to be held fixed?

The zero of the isolated growing coefficient alone does not settle what happens when the incident tide or its identification is changed. The following tests separate several such changes.

* **Clock.** With $T=t+\kappa L$ remove the full variation $A[T+(2-\kappa)L]\,\partial_u(g_{\rm Kerr}+B H_{33})$ in the transformed chart. The residual log is the same tensor pulled back by the log-free stationary Jacobian. The basis waves receive the same pullback and their coefficients agree. If only the piece proportional to $T$ were removed, the log would still contain $(2-\kappa)A\partial_u H_{33}$. Even the explicit connection coefficient of that varying wave contains $(2-\kappa)A\,\partial_u K$. Such a log fails the stationary homogeneous readout test in general. A time anchor, the angular axes and the normalization of the applied amplitude must remain the same when converting between charts.
* **Angular identification.** At second order a real radial shift of the azimuth can be written $w_{\rm old}=w_{\rm new}+\lambda PL$ with $\lambda$ imaginary. Its logarithmic action on the third wave is $3\lambda H_{33}$. The ordinary term from $dL$ supplies the axisymmetric $rw$ perturbation. The direct solve gives $\Delta\alpha_3=3\lambda$, and the independent decay is unchanged after the additional future wave is removed.
* **Centre.** The pair $G_{2,-2}G_{33}$ has azimuth one and odd parity. Only a polar dipole is allowed. Solve the force condition and remove logarithmic translations of the mass centre consistently. For a generator $X L$ on this pair, that removal acts on both $\mathcal L_{XL}g_{\rm Kerr}$ and $\mathcal L_{XL}H_{22}$. Although the translation cannot move a growing degree-three term on a degree-two incident wave, it acts on the quadrupole decay at the same power as the octupole decay. Reading a single raw metric component at $r^{-4}$ can therefore give a spurious change.
* **Ordinary input and response columns.** At zero azimuth [freedom.py](freedom.py) varies the twelve free homogeneous coefficients, one at each Cartesian power from 4 to $-7$. The $k=4,3,2,1$ columns change $\beta_*/K$ by $-2336u^3/735,-576u^3/25,-8u,-12u$ in order. The basis normalization is unit real for even angular degree and $u$ for odd degree in the code. Thus for real amplitudes all four shifts change only the real decay at fixed spin. The last one is rigid rotation. Clock, mass, spin and the remaining ordinary decays have zero effect. The two nonaxisymmetric pairs supply ten accessible radiative columns. At $m=5$ the degree is five. At $m=1$ the degrees run from two through five. Each admits a growing and a decaying wave. None changes either log. Higher homogeneous multipoles would either change the imposed boundary data or begin below the final resonance.
* **Changing the amplitude.** Retain the same probe at $t=0$ but allow its coefficient to vary as $B(1+\sigma Pt)$. Solving the extra time-derivative source gives $\Delta\alpha_3=0$ and $\Delta\beta_*=4\sigma K$ in the original clock. A real $\sigma$ changes the odd response. A purely imaginary $\sigma$ is a phase drift and shifts the real component. This is the low-frequency linear log evaluated on the extra drive. The held-amplitude assumption is essential. The local experiment prescribes the secular spin change and holds the external amplitudes fixed. Free radiative transients or another lower time dependence would require new data.

The time and radial parameters entering the spin subtraction are both determined by the same pair calculation. Assigning an arbitrary multiple of an applied or decaying homogeneous wave to the derivative $\partial_u H_{33}$ would alter the comparison. The derivative here is taken on the exact, unit-normalized future solution in the specified chart. A convention that also changes the input normalization must transform the held input along with the basis.

## Independent field check

[timed.py](timed.py) stores each metric component as $r^d(p+t a/r+L b)$ with one extra power for each covariant angular index, before any differentiation. It forms the inverse and constructs the four-index Riemann tensor from ordinary derivatives and lower Christoffel symbols. Contraction with the inverse gives the ten Ricci components at all eight label subsets. No commutator routine enters this second evaluation. It verifies the ordinary, logarithmic and time-linear residuals separately through grade 11 as polynomials in $u$ and the arbitrary slicing parameter $\kappa$. The fourth formal algebra variable is free for this test since the charge is exactly zero.

The same calculation includes the angular transformation with $\lambda=5u/7$ and a logarithmic translation on the $m=1$ pair of amplitude $-2/3$ along $\mathbf e_1+i\mathbf e_2$. A second full test combines these transformations with a changed centre, rigid rotation and envelope rate $\sigma=1+u$. This is a check of the transformation of the full fields. The recovered coefficients are always quoted after returning to common axes and a common centre.

## Four products

The real part of the growing coefficient for each term is given below. Normalize by the product of applied amplitudes with **no** factorial. The inputs $G_{lm}$ are written as $(l,m)$. Put $z=\chi^2$.

| Inputs | $\operatorname{Re}\alpha_3$ | Weight |
|---|---|---|
| $(2,0)^2(3,3)$ | $(1568-6032z)/1485$ | $c_{20}^2c_{33}$ |
| $(2,2)(2,-2)(3,3)$ | $(896-155072z)/1485$ | $c_{22}^2c_{33}$ |
| $(2,0)(2,2)(3,1)$ | $-128(7+44z)/1485$ | $c_{20}c_{22}c_{31}$ |
| $(2,2)^2(3,-1)$ | $128(14-443z)/4455$ | $c_{22}^2c_{31}$ |

Only the second row needs the secular subtraction. The first row uses the aligned quadrupolar distortion with the area and angular momentum held fixed. The last two rows use the supported nonzero-azimuth inputs of [the low-multipole table](../low_mass/low_mass.csv). The monic weights follow by expanding $P_l(\sin\theta\cos\phi)$. Their sum gives $-37z/8$. The spin-odd independent coefficient of each row has the same ratio to its real growth, so that the weighted result is $-(37i/70)\chi^3(4+5\chi^2)(1+8\chi^2)$. The measured log is defined for this particular pattern and channel. Changing the relative weights changes the result.
