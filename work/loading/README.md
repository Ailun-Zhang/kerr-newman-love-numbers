# Loading fixed angular patterns at different rates

Consider a stationary, fixed-direction experiment. Vary the amplitudes of the solid fields as $v_i(\lambda)=\lambda^{p_i}v_i$ with $p_i>0$ and $0\le\lambda\le1$. The choice $\lambda=D_*/D$ and $p_i=\ell_i+1$ reproduces the radial scaling of selected Newtonian companion harmonics. Hold the comparison $M,J,Q$, axial direction and source dictionary fixed. The quantity integrated here is the [induced-moment one-form](../WORK.md) in the stated radial subtraction. A real source can exert [a secular torque](../TORQUE.md). This calculation isolates one polarized monomial. It does not include the other harmonics, dynamical matching, support work or spin evolution of a binary.

## What changes with the path?

Let $C_i$ denote the labeled third derivative of the decay response tested on leg $i$ with the full, signed physical pairing. The selected term in the pullback contains $p_i\lambda^{\sum p_j-1}$ for that slot. Integrating gives the fourth mixed derivative
$$
 W_p=\frac{\sum_i p_i C_i}{\sum_i p_i}.
$$
At fixed direction the derivative with respect to $\ln D$ instead multiplies the labeled amplitude product by $-\sum_i p_i C_i$. With equal rates the integral gives $C_{\rm ray}=\sum C_i/4$.

Take the mass inputs $(2,2),(2,2),(6,2)$ and a mass or electric test $(6,-6)$. Crossings exchange the **complete physical** fields, including the lower applied waves and their dual decays. Then $C_2=C_1$ and
$$
 W_D=\frac{6C_1+7C_3+7C_4}{20}=\frac{28 C_{\rm ray}-8 C_1}{20},
 \qquad
 W_D-C_{\rm ray}=\frac{C_3+C_4-2C_1}{10}.
$$
This last quantity compares two paths between the same endpoints. It measures a different circulation from $C_4-(2C_1+C_3)/3$. Both differences cancel any common scalar contact $C_i\mapsto C_i+c$. The value and zeros of $W_D$ itself use a specified subtraction. A common change of logarithm length also deserves separate treatment. For the **complex** connection $\partial_{\ln R} C_i=\beta_i$ and $\sum\beta_i=0$, so
$$
 \partial_{\ln R}W_D=\partial_{\ln R}(W_D-C_{\rm ray})=-2\beta_1/5.
$$
For the electric-type solid columns below this is purely imaginary. The in-phase coefficients are length independent. The imaginary parts of both path comparisons need their prescribed scale when this slope is nonzero.

## Exact charged coefficients

Put $q=Q/M$, $t=q^2$, $b=\sqrt{M^2-Q^2}$, $s=a/b$, $z=s^2$, $d=\sqrt{b^2-a^2}$ and $x=2\pi a/d$. For $|s|<1$ set
$$
 T=\tanh x,\quad \rho=\frac{\coth(3x)}{\coth x}=\frac{1+3T^2}{3+T^2},
 \qquad L=\frac{\pi s}{2}\coth x,\qquad
 N=M^{17}(1-t)^{13/2}\begin{cases}1&\text{mass test G},\\-q&\text{electric test V}.\end{cases}
$$
Use the continuous values $\rho=1/3,\ L=1/4$ at $s=0$. The minus in $-q$ includes the electromagnetic sign of the pairing. With real polynomials $P_i(z,t)$,
$$
 \beta_i=i s N P_i,\qquad
 (C_1,C_2,C_3,C_4)^\parallel
 =LN\,(-P_1,-P_1,-P_3,\rho P_4),\qquad
 P_3=-2P_1-P_4 .
$$
The crossed-to-forward ratios are therefore $-P_1/(\rho P_4)$ and $-P_3/(\rho P_4)$ away from zeros of the forward coefficient. The four quantities of interest are
$$
 \begin{aligned}
 C_{\rm ray}^\parallel/(LN)&=(1+\rho)P_4/4,\\
 [C_4-(2C_1+C_3)/3]^\parallel/(LN)&=(\rho-1/3)P_4,\\
 W_D^\parallel/(LN)&=[7(1+\rho)P_4+8P_1]/20,\\
 (W_D-C_{\rm ray})^\parallel/(LN)&=[(1+\rho)P_4+4P_1]/10 .
 \end{aligned}
$$

[loading.py](loading.py) stores $P_1=2^{25}(1+3z)\sum_{i,j}c_{ij}z^i t^j/n$ as two small integer tables with denominators $n$. The forward polynomial uses the [ordered calculation](../../flow/LOVE.md),
$$
 P_4=\frac{384\mu_{66}h_{62}}{n_4}
 (B z-A)\prod_{k=1}^5[1+(36/k^2-1)z].
$$
Here $\mu_{66}=1024/231,\ h_{62}=1024/1486485$. Use $(A_g,B_g,176891715)$ or $(A_e,B_e,10405395)$ in the notation of that calculation. The common dimension factor follows from $b^{17}$ and four incidence factors $M/b$. The test weights use the interaction signs $MU-QV$ and the STF calibration of [Zhang](https://arxiv.org/abs/2612.01349). The static limits and angular normalization of the octupoles below use the previous [neutral and charged reference values](../../flow/LOVE.md), including the gravity result of [Bucciotti et al.](https://arxiv.org/abs/2611.25059).

[reproduce.py](reproduce.py) calculates all four slots independently from the neighboring [crossing solver](../../flow/crossings.py). It uses all eight neutral seed words with an even number of Maxwell fields, then contracts each physical mass column with $(1,-q)$ and the electric test with $(-q,1)$ before restoring the common boost factor. This checks the two polynomial tables, the directly computed $P_3$, the two known $P_4$ and the signed sum. It uses no interpolation in spin or charge. The crossed decays here follow from the growth projection and the established logarithm law.

## Nonzero roots in $|\chi|=|a|/M$

| $q$ | Test | $C_1=C_2$ | $C_4$, ray and reduced circulation | $W_D$ | $C_3$ | $W_D-C_{\rm ray}$ |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | G | 0.06700985 | 0.10992782 | 0.13578630 | 0.38083068 | 0.38765044 |
| 3/5 | G | 0.08038285 | 0.12845410 | 0.14841601 | 0.32790768 | 0.33108755 |
| 3/5 | V | 0.08846707 | 0.14095606 | 0.16086532 | 0.33360314 | 0.33623076 |

On neutral Kerr at the ordered zero, $C_3^\parallel=-2 C_1^\parallel$ with $C_1^\parallel/M^{17}=0.0001021001365453\ldots$. Hence $W_D^\parallel/M^{17}=-0.0000408400546181\ldots$ there. The corresponding electric-test column vanishes identically at $q=0$.

### Existence, uniqueness and ordering

[certify.py](certify.py) proves the following polynomial signs by mapping each interval $[a,b]$ to $(a+bv)/(1+v)$ for $v\ge0$ and clearing the positive denominator. Strict coefficient signs include the interval endpoints. The same construction controls $0\le t\le1$ after removing explicit endpoint factors.

1. $P_4$ crosses zero at $z_4=A/B\in(0,1/10)$. $P_1$ has coefficient signs $+------$ in ascending powers of $z$ and $P_1(z_4)<0$. Hence its only positive root is smaller.
2. At every fixed $\rho\in[1/3,1]$, $7(1+\rho)P_4+8P_1$ has coefficient signs $--+++++$ and is positive at $1/10$. It is negative at $z_4$, so it has one positive root between those points by Descartes' rule. **The physical $\rho$ varies with $z$.** It increases strictly. At any zero above $z_4$, increasing $\rho$ raises the polynomial because $P_4>0$. For every larger $z$ the polynomial at the old fixed $\rho$ is already positive, so increasing $\rho$ cannot produce a second zero.
3. For $0<z\le1/10$, $P_3>0$ and $P_3-P_1>0$. The path-difference numerator $H=(1+\rho)P_4+4P_1=-2P_3-(1-\rho)P_4$ is negative there. Where $P_4<0$, use $H\le4(P_1-P_3)/3$. On $[1/10,11/50]$, $P_3/P_4$ decreases strictly and $H/P_4$ increases strictly. For $z\ge11/50$, $|x|>3$, so $1-\rho=2/[1+2\cosh(2x)]<1/100$. The certificate gives $-200P_3>P_4>0$ there. Thus $P_3$ and $H$ each have exactly one zero in the middle interval, with the $P_3$ zero first.
4. For $0<t<1$ each mass threshold precedes its electric counterpart. The direct roots satisfy $A_g/B_g<A_e/B_e$. Throughout $0<z\le11/50$ the determinant $P_{1G}P_{4V}-P_{1V}P_{4G}$ is positive. At a mass zero of $P_1$ this implies $P_{1V}>0$ because $P_{4G}<0$. At a mass zero of any of the other three linear combinations $kP_4+hP_1$ with $h>0$, it implies the corresponding electric combination is still negative because $P_{4G}>0$. For the third slot use $-P_3=P_4+2P_1$.

## Solid octupoles and the raw crossed factor

All four degree-three amplitudes have $p_i=4$, so the distance integral equals the ray whenever all four directions exist. On neutral Kerr the [Maxwell quartet](../MAXWELL31.md) has
$$
 C_1^\parallel=C_2^\parallel=C_3^\parallel
 =\frac{\coth x_1}{3\coth(3x_1)}C_4^\parallel,\qquad
 W_D^\parallel=C_{\rm ray}^\parallel
 =\frac{1+\tanh^2 x_1}{1+3\tanh^2 x_1}C_4^\parallel,\quad x_1=\pi a/d.
$$
Its zero is unchanged. For a mass octupole the known ordered factor $(1-3\chi^2/4)(1+248\chi^2/7)$ stays positive. The same crossed factor for a supported mass input, and its mixed charged version, follow from the [separate low-weight calculation](JOINT.md). It resolves the forced polar dipole and returns the readout to the physical mass center.

For the neutral electric octupole, let $B_{\rm dir}$ be the **raw monomial** coefficient of $v_{31}^3$ in the $33$ decay logarithm. Let $B_\times$ be the coefficient of $v_{31}^2 v_{3,-3}$ in the physical crossed combination $\beta^e_{3,-1}+(5a/3)\beta^{\rm mag}_{2,-1}-3a^2\beta^e_{1,-1}$. The signed sum reads
$$
 3(2!)\mu_{31}B_\times+(3!)\mu_{33}B_{\rm dir}=0,\qquad
 \boxed{B_\times=-15 B_{\rm dir}}
$$
because $\mu_{31}=16/75$ and $\mu_{33}=16/5$. [raw31.py](raw31.py) computes both fields and subtracts the complete future waves before testing this identity. At $M=1,\chi=3/5$ the following entries have been divided by $i$.

| Direct | Crossed 31 | Crossed magnetic 21 | Crossed 11 | Crossed sum |
| ---: | ---: | ---: | ---: | ---: |
| $13305805056/8553466796875$ | $32618166016/2332763671875$ | $5527611392/394775390625$ | $-33765533184/657958984375$ | $-39917415168/1710693359375$ |

## Equatorial normalization and reproduction

For a fixed equatorial point source of strength $m_c$, the positive signed coefficients in $P_\ell(\sin\theta\cos\phi)$ for $22,62,66$ are $(3/8,3465/1024,231/1024)$. The real selected mass term after combining the conjugate and dividing by $2!$ is
$$
 \frac{7203735}{67108864}\,W_D^\parallel\,\frac{m_c^4}{D^{20}}.
$$
For $31,33$ the angular coefficients are $(-15/16,5/16)$. The corresponding real term uses the factor $-5625/65536$ times the paired fourth derivative and the fourth power of the relevant source strength over $D^{16}$. These are contributions from the specified harmonics only. A single charged companion excites additional channels. The separate three-quadrupole scaling $D^{-9}$ concerns a quadratic response.

Run from the repository root with the existing Python dependencies. Each command is a separate process since the two field calculations use different radial depths.

~~~sh
python -B work/loading/loading.py --charge 3/5 --spin 1/8
python -B work/loading/certify.py
python -B work/loading/raw31.py
python -B work/loading/reproduce.py
~~~

The first command prints root locations, signed values and the imaginary scale slope. The second verifies all interval signs and the point-source factors with exact rationals. The third computes the direct and crossed Maxwell fields through radial grade 13. The last uses a single FLINT thread for 20 independent seed solves through grade 12, the largest deficit needed by the crossed growing test. The scripts require assertions to be enabled. For the independent mixed octupoles see [the joint test and center calibration](JOINT.md).
