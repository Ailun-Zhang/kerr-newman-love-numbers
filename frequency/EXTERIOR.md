# Exterior power diagnostics

These numbers specify one way to read the metric in the overlap region $1\ll r/M\ll 1/|M\omega|$. They are separate from the symplectic observable. A coefficient of $r^{-3}$ in a sourced metric can receive lower-order and gauge contributions. Use the [symplectic check](PROOF.md) for the result on variations of the force.

## Prescription

Use the same angular gauge, time, axes and unit harmonics as in the flux calculation. The axisymmetric static leg uses the branch in [the stationary matching calculation](../matching/). Its first-degree EF axial coefficients at $r^2$ and $1/r$ are $0,16X/15$, and its second-degree monopole coefficient at $1/r$ is $4X^2$. These choices impose the inertial buffer rotation and the fixed-spin, fixed-area background convention. An $m=1$ leg is instead driven with nonzero frequency. The lower poles are explicit.

For each unit internal mode take $G=-[r^2H^0] h_{tt,2}/2$, $b=[r^{-3}]h_{tt,2}$, with $H=\log(r/2)$ and $r$ in units of $M$. Subtract mixed incident amplitude using the homogeneous solution at the **output** frequency and azimuth. The normalized mixed tail is
$$
 T=\frac{b_{ij}-G_{ij} b_{i+j}/G_{i+j}}{G_i G_j}.
$$
All zeroth-degree tails here vanish, and $G_{ij}^{[0]}=0$. In the code's $\epsilon=i\tau$ convention the linear unit tail is $b_{i+j}^{[1]}=16(m_{i+j}X-4w_{i+j})/15$. With $T=\epsilon T_1+\epsilon^2 T_2$, define
$$
 \mathcal T^{\rm pow}_{ij}=\frac{Q^{\rm pow}_{ij}}{2g_i g_j}
 =i\tau\,T_1/N_{ij}-\tau^2\,T_2/N_{ij}.
$$
The scalar denotes the coefficient along the output STF tensor. The conversion factors are $N_{01}=N_{02}=8$, $N_{11}=6$, $N_{2,-1}=24$. These follow from $h_{tt}^{\rm tail}=3n^t Q n/r^3$, $Y_{20}=z^2-1/3$, and the internal amplitudes $-3g_0/2,-g_{\pm1},-g_{\pm2}/2$.

## Axial background

Let $q=M\omega$ be the probe frequency. The real grade-two coefficient in $\mathcal T^{\rm pow}_{0m}$ takes the form
$$
 A_m X^2+B_m Xq+K_m q^2+P_m,\qquad
 k=-\frac{32(1428H+2101)}{9261}.
$$

| $m$ | $A_m$ | $B_m$ | $K_m$ | $P_m$ |
|---|---|---|---|---|
| $1$ | $-4(463050H+941761)/2083725$ | $32(19215H+3221)/231525$ | $k/2$ | $3X^4/(2q^2)-6X^3/(7q)$ |
| $2$ | $8(740880H+1414451)/2083725$ | $-64(38430H+42751)/231525$ | $-k$ | $0$ |

At first order the imaginary coefficients multiplying $i\tau$ are
$$
 I_{01}=-\frac{8X^2}{15q}+\frac{424X}{245}-\frac{544q}{441},
 \qquad I_{02}=\frac{1088q}{441}-\frac{1952X}{735}.
$$
These expressions keep the probe frequency fixed in the inertial chart. Following an anchor-dependent change of the horizon rate is a different derivative.

## Independent angular combinations

With two $m=1$ probes of frequencies $p,q$, both nonzero, the real coefficient is
$$
\begin{split}
 \mathcal T^{\rm pow,[2]}_{11}={}& k(p^2+q^2)
 -\frac{32(1560H+2347)}{4725}\,pq
 +\frac{32(67830H+78031)}{231525}\,X(p+q)\\
 &-\frac{8(444528H+920765)}{1250235} X^2
 -\frac{8(60H+47)}{675}X^2(p/q+q/p)\\
 &-\frac{32}{21}X^3(1/p+1/q)-\frac{X^4}{pq}.
\end{split}
$$
The corresponding imaginary coefficient is
$$
 I_{11}=-1088(p+q)/441+1952 X/735
 -8X^2(1/p+1/q)/45 .
$$
It vanishes at $p=q=X/4$ only with the precession terms retained. For a static $m=2$ leg and a driven $m=-1$ leg, the real $Xq$ power coefficient is $64(3395H+6652)/77175$.

The analytic terms in the axial table give $B_2+4B_1=-15808/1575$. This combination uses raw metric powers. The skew of a conjugate response requires the lower fields and the normalization of both variations in the [radial current](PROOF.md). It cannot be obtained by substituting these powers alone.

[diagnostics.py](solver/diagnostics.py) checks the displayed transfers against direct metric solutions on eleven rays, including signed and synchronous frequencies. These additional checks are representative. The exact triangular identity certificate in [grid.json](grid.json) is for the symplectic current and the mixed incident amplitudes.
