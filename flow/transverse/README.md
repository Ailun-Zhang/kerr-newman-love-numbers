# A forced transverse dipole on a rotating hole

Consider a stationary polarized coefficient of Einstein–Maxwell theory at $b=\sqrt{M^2-Q^2}>|a|>0$. A **forced block** is the product of two or more distinct amplitude labels. Its azimuth is the sum of their signed weights. The radiative first-log argument extends to forced blocks of absolute azimuth one, subject to two additional choices.

* The transverse acceleration and precession of the stationary frame are **determined** by force and torque balance. Their two gravitational dipole amplitudes cannot be imposed independently.
* Compare all lower fields in one frame with power expansions at infinity. A radial logarithm in the identification of the center or spin axis must be removed on the entire lower solution before the next interaction. The [frame examples](FRAME.md) give a nonzero effect even with purely electric incident fields.

Require $m_J\ne0$ for **every** forced block used in the calculation. Use the complete linear waves of the [stationary hierarchy](../HIERARCHY.md), with [their lower components](../../reflection/README.md) fixed. An aligned incident field still requires its own normalization and regular representative. No forced zero mode or arbitrary change of the stationary generator is covered. Fix the finite center and orientation in the matching problem.

In these conventions, on each radiative separated channel at the first physical log,
$$
 \beta_{\ell m}=-2K_{\ell m}\alpha_{\ell m}.
$$
The definition subtracts the complete future wave with growing amplitude $\alpha_{\ell m}$. Use the future prescription at every proper block and require vanishing lower growing obstructions, as in [the finite-order induction](../../induction/README.md). Here $\ell\ge2$ in gravity and $\ell\ge1$ in Maxwell. A charged dipole has only the spin-one radiative channel. In normalized Ernst variables its clean seed component is $(M\zeta-Q\xi)/b$, whose background is identically zero. Remove the complete higher modes when extracting this component. The gravitational dipole supplies a frame completion.

The extension concerns the two radial tests in the specified stationary comparison. The [high-weight reciprocity](../../work/WORK.md) and [upper-family formulas](../LOVE.md) retain their own hypotheses. No inference about a real dissipative stationary equilibrium or the zero-spin boundary problem is required.

## 1. The two missing rows

Work on the neutral seed in the shifted orbit coordinate $x=r-b$, with $u=ia$, $y=\cos\theta$, $w=i\phi$, $S=1-y^2$ and $m=\pm1$. Put $Y=\sqrt S e^{mw}$ and $X_A=(mY/S,S\partial_yY)$. The round metric in these coordinates is $q=\operatorname{diag}(1/S,-S)$. A bar denotes the second real-field partner before amplitudes are complexified.

At weighted Cartesian power $k$, write the metric components as
$$
 h_{xx}=x^k H Y,\qquad h_{xA}=x^{k+1}(P_e D_A Y+P X_A),\qquad
 h_{AB}=x^{k+2}K_g q_{AB}Y.
$$
There are no tracefree angular tensor harmonics at degree one. With $p=k+\partial_{\log x}$ a displacement $(x^{k+1}vY,x^k(z D^A Y+s X^A))$ changes $(H,P_e,P,K_g)$ by
$$
 (2(p+1)v,\ v+pz,\ ps,\ 2(v-z)).
$$
The flat Ricci image depends only on $I=H-2P_e-pK_g$. In the order radial, mixed polar, mixed axial and angular metric coefficient, it is
$$
 (A,B,C,D)=((p+1)I,I/2,0,(p+3)I/2).
$$
The radial powers of these entries are $k-2,k-1,k-1,k$. The contracted flat Bianchi identity on the required Ricci data gives
$$
 A=2(p+1)B,\qquad p[D-(p+3)B]=0,\qquad (p+1)C=0.
$$
As in [the higher-degree inverse](../HIERARCHY.md), compatibility holds after higher powers and proper amplitudes have been solved. The scalar residual multiplies a background gradient and enters one grade later. On polynomials in $\log x$ the two exceptional numbers are the constant $f=D-(p+3)B$ at $k=0$, and the constant curl $-2C$ at $k=-1$. Outside those obstructions one may take $H=2B$ and the other three entries zero.

Reserve two ordinary growing dipoles $(c,\widetilde c)xY$ in $(\xi,\bar\xi)$. The leading background terms are $b/x\mp bu y/x^2$. Their cross terms with the new dipoles give $B=-b(c+\widetilde c)$ and $D=0$ at grade zero. At grade minus one the mixed covector contributed by the spin is
$$
 bu(c-\widetilde c)(Y D_A y-2yD_A Y).
$$
Taking its curl $\partial_y S_{xw}-\partial_w S_{xy}$ and the preceding force gives the changes
$$
 \boxed{\quad \delta f=3b(c+\widetilde c),\qquad
 \delta(-2C)=-3bum(c-\widetilde c).\quad}
$$
The determinant is $18b^2um\ne0$. Terms beyond those shown in the target and metric begin two further grades down relative to the monopole product. The code [balance.py](../series/balance.py) uses twice $f$ and the same curl. The sum of the ordinary dipoles is fixed first, followed by their difference.

The two obstructions themselves cannot carry logarithms. At a first radiative log, an $xY\log x$ term in the gravitational potential can still be required by the complete higher modes. The statement is absence of an **independent** logarithmic force or precession after those modes have been restored. The [running-dipole example](FRAME.md) checks this distinction directly.

## 2. Translation, tilt and the kernel

Restrict first to a homogeneous perturbation with zero extreme projections of both helicities. Eliminate the flat pure metric part at each descending power. The displayed gauge map is onto its gauge directions if polynomial logs are allowed temporarily, by integration at $p=0,-1$. The scalar roots are the ordinary solid harmonics and their decays. The [two helicity projections](../../bridge/PROJECTORS.md) remove all Maxwell roots and all gravitational roots of degree at least two. The two balance rows exclude a growing gravitational dipole. The remaining $x^{-2}$ dipoles are generated by a shift of center and a tilt,
$$
 T_m=Y\partial_x+x^{-1}D^A Y\,\partial_A,\qquad
 R_m=(mY)\partial_y-(\partial_y Y)\partial_w .
$$
For $Z=tT_m+\theta R_m$ their scalar variations start with
$$
 (\mathcal L_Z\xi,\mathcal L_Z\bar\xi)
    =-b(t+um\theta,t-um\theta)\,Y/x^2+O(x^{-3}).
$$
The two coefficients are independent. Subtract the full background displacement and descend. No further homogeneous scalar roots can be hidden. A highest log in a generator of a log-free perturbation would preserve both background Ernst scalars, forcing its radial and polar components to vanish. The azimuthal Killing equation then forces its last component to vanish since $m\ne0$. Time and Maxwell shifts follow by the nonzero-frequency angular primitive. Thus the radiative kernel is pure stationary gauge on the annulus, with the finite matching labels fixed separately.

For a block with log-free lower fields, the highest log solves the homogeneous equations. Remove any nonradiative part by a displacement times the same power of $\log x$, then repeat at lower log degree. Equivalently, to suppress the spurious $x^{-2}$ logs directly, keep the ordinary metric term
$$
 2\,d\log x\odot Z^\flat
$$
from $\mathcal L_{Z\log x}\gamma_0$, with the symmetric product normalized by one half. At the scalar resonance its contributions are $-3b(t\pm um\theta)$. Indeed the indicial derivative at $k=-2$ is $-3$, and the complete gauge solves the homogeneous equations. If $g,\bar g$ are the two incoming scalar residuals, choose
$$
 t=(g+\bar g)/(6b),\qquad \theta=(g-\bar g)/(6bum).
$$
The regular metric correction is at grades $-1,0$ respectively. It introduces no new higher obstruction. In particular a log-free scalar representative can have a transverse angular shift at grade zero.

## 3. The radiative argument

At quadratic order the signed reflection is unchanged. Products TT and DD cannot generate growth, and TD cannot generate decay. A TD growing resonance would need one more unit of angular rank than its grade supplies. The new ordinary frame pivots are of power one and cannot introduce a radiative growing resonance. They enter the scalar equations through lower background powers, and the neutral Maxwell sector is linearly independent. A DD pair starts below both balance levels and the two dipole-decay slots. The original angular bound excludes its decay log. The remaining TT decay test is the [polynomial-adjoint cancellation](../HIERARCHY.md) on future waves. It uses the local noncharacteristic quotient, regular spin sections and nonzero azimuth, all available at $|m|=1$.

Consequently a homogeneous change of a pair solution gives no new cubic radiative log. It is another quadratic interaction with the remaining incident leg, with the ordinary frame coefficients rebalanced at the new order. This includes an arbitrary free decay on that pair in the formal annulus. A log-free displacement acts on the remaining leg by an ordinary change of representative. At higher orders, independent lower decays generally matter.

For cubic growth, the term with one decay is excluded by reflection. In a term with two decays the ordinary rank bound excludes growth. If a TD pair needs the exceptional $x^1$ completion, its product with a remaining decay of rank $j$ starts at most at $x^{-j}$, still below growth. The DD pair needs no exceptional correction. Thus the cubic growth agrees for future and past incidence in a reflection-compatible power convention. For electric inputs and electric readout, time reversal with spin reversal and $F\mapsto-F$ swaps these two prescriptions. Azimuth reflection with spin reversal, together with reality of the equations, then makes the electric cubic growth real and even in the spin for real monic input coefficients. The argument concerns that frame and that cubic coefficient.

The remaining [affine reconstruction](../../transport/TRANSPORT.md) uses the ordinary extreme waves and requires $m\ne0$ to remove the meromorphic gauge increments. The net comparison has no generator log relative to the **power representative constructed above**. Repeating the [induction](../../induction/README.md) gives the first-log statement. An independently transported external frame needs the additional conversion below.

## 4. Power counting and checks

Reserve the gravitational $x^1$ slots even for a transverse product whose nominal upper degree is smaller. For an electric Maxwell growth $\ell,\ell$ and a pure Maxwell decay $\ell,1-\ell$, the product starts at $x^{-1}$. With $F=S^{\ell/2}e^{\ell w}$ and $G=yS^{(\ell-1)/2}e^{(1-\ell)w}$ its leading mixed Ricci source is $-2[\ell F D_A G-(\ell+1)G D_A F]$. The projected curl is
$$
 3\ell\int_{-1}^{1} S^{\ell-1}\,dy .
$$
At $\ell=3$ it is $48/5$, fixing $c=-\widetilde c=8/(5bu)$. This is a legitimate fixed-spin insertion, outside the polynomial-in-spin helper's input class.

For a positive-degree transverse pair of total degree $L_{\rm pair}$, descend through $k=-2$ before using it in a higher source. A sufficient pair depth is $L_{\rm pair}+2$ in addition to any deeper grades required for the final projection. Truncating every block at the final growth deficit alone can miss the rotation entirely.

From the repository root with Python 3.12 and python-flint 0.9.0 run

~~~sh
python -B flow/transverse/check.py
python -B flow/transverse/check.py --full
~~~

The first command checks the completed low pair, the cubic growth and an independent static solve. The full command adds a deliberately short descent and two running-dipole reconstructions. The [frame calculations](FRAME.md) give the exact outputs. The code reads the adjacent [coupled series equations](../series/electro.py) and uses one FLINT thread. The standard response calculator retains its high-weight selection.

In Wolfram Language run

~~~wolfram
Get["flow/transverse/pivots.wl"]
~~~

The expected output is **{56, 5, {8, 48/5, 384/35, 256/21, 1024/77}, True}**. The script computes the degree-one Ricci and Bianchi maps in coordinates for both azimuth signs, the two balance pivots, the displacement terms and five angular rotations. It also checks the displayed Maxwell torque projections and the sign of the rotation in the frame example.
