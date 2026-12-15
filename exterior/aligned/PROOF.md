# The aligned logarithmic projection

## 1. Direct Kerr–Newman exterior

Let $M>0,\ M^2>a^2+Q^2,\ \chi=a/M,\ q=Q/M$. Use the [four-dimensional exterior conventions](../EQUATIONS.md) with signature $+---$, $y=\cos\theta,\ w=i\phi$. The potentials $U=(1-g_{tt})/2,\ V=-A_t$ have incident parts
$$
 (U,V)=\tfrac12(g,e)r^2(3y^2-1).
$$
The two legs have independent amplitudes, even when they have the same type. Work in a nonrotating buffer with fixed clock and no applied uniform magnetic field. The circular sector has Killing coordinates $t,w$, no mixed metric components between Killing and meridional coordinates, and a potential with only Killing components. Electric-type moments have even angular degree, and axial moments have odd degree.

Set $M=1,\ z=1/r,\ u=i a,\ S=1-y^2$ for the calculation. Strip one factor of $r$ per lower angular index and one inverse factor per upper angular index. The two linear fields scale as $r^2$, their cross term as $r^4$. A term at descent $n$ therefore has Cartesian power $k=2-n$ or $k=4-n$. Through $n=7$ the calculation takes place over $\mathbb Q[u,q,y,S^{-1},z]/(z^8)$. Spin and charge are not Taylor-truncated. The finite number of powers follows from the radial order.

At each $k$ the flat linear indicial matrix acts on the new coefficients. All previous coefficients enter its inhomogeneous source. Use Regge–Wheeler angular gauge, fixing the monopole sphere area by the radial coordinate. The solver works with the full latitude dependence. Before the last solve, write $s_t,s_e$ for the $P_2$ projections of the $r^{-5}$ residuals of the $tt$ Einstein equation and the upper-time Maxwell equation. For a residual $s(y)$ this projection is $\frac52\int_{-1}^1 P_2(y)s(y)\,dy$. At leading order the two operators are $\nabla^2/2$ on $g_{tt}$ and $-\nabla^2$ on $A_t$. Since
$$
 \nabla^2[r^{-3}\log(r/R)P_2]=-5r^{-5}P_2,
$$
the log coefficients of $g_{tt},A_t$ on $P_2$ would be $2s_t/5,-s_e/5$. The direct evaluation gives
$$
 \boxed{(s_t,s_e)=(0,0)\quad\text{for GG, GE and EE}.}
$$
Here G and E denote a gravitational and an electromagnetic quadrupole respectively. GE and EG coincide by polarization. As a nontrivial example, the $u^2 q^0$ part of the GG source for the $tt$ equation, with the free columns set to zero, is
$$
 -\frac{2696}{7}y^6+\frac{70624}{105}y^4-\frac{73848}{245}y^2+\frac{14864}{3675}
 =-\frac{20736}{1225}P_0+\frac{1362112}{40425}P_4-\frac{43136}{1617}P_6.
$$
The angular projection is essential. All fourteen component equations admit a pure-power solution through this order. This also tests the earlier mass, charge, angular momentum and magnetic dipole resonances.

### Homogeneous completions

A first difference between two allowed fields must solve the flat homogeneous equations at its highest power. For each scalar and scaled toroidal harmonic the radial eigenvalue is $k(k+1)-\ell(\ell+1)$. In the scalar sector, after the time potential is fixed, the remaining homogeneous spatial metric is locally pure gauge because its three-dimensional linearized Ricci tensor vanishes. The stated angular and monopole gauges remove it. Thus each order has two homogeneous columns, gravitational and electromagnetic, of degree $\ell=k$ for $k\ge0$ or $\ell=-k-1$ for $k<0$. The roots are simple. This rules out a freely adjustable logarithmic homogeneous solution. The two $k=0$ modes include time normalization and constant electric gauge. At $k=1$ the free data include a rigid rotation and a uniform magnetic field.

The full check in [verify.py](verify.py) verifies the indicial ranks through $\ell=11$, including independent logarithmic columns at $k=-2,-3$. It spans the 16 linear columns at $k=2,\ldots,-5$ and 16 homogeneous mixed columns at $k=4,\ldots,-3$. Of the 136 unordered products of linear columns, 60 start strictly below $k=-3$; each of the other 76 is solved separately. All satisfy the same zero-projection test. This covers also products of two varying lower moments, which can enter this channel. The complete component residual is checked as a polynomial in $y$, so the rank check does not rely on angular collocation.

Any analytic completion that fixes area, total angular momentum and charge selects particular homogeneous columns. In electrovacuum the angular momentum includes the electromagnetic term. No choice among those columns changes the obstruction. This local argument requires neither a horizon boundary condition nor a nonlinear charging transformation. It does not assert existence of a global spacetime for every set of external sources.

## 2. Independent component test

[blocks.py](blocks.py) takes only the coefficients of the two input fields, the solved cross term and its pre-resonance residual. It builds its own six-variable polynomial algebra with independent nilpotents $a_1,a_2$ representing source strengths times $r^2$, modulo $a_1^2,a_2^2,z^8$. For a coefficient with an explicit prefactor $r^h$ the Euler derivative acts as $h-z\partial_z+2a_1\partial_{a_1}+2a_2\partial_{a_2}$. No connection coefficients from the four-dimensional engine are used.

Write $ds^2=H_{ij}dx^i dx^j+G_{AB}dX^A dX^B$ with $x^i=(r,y)$, $X^A=(t,w)$, $H=\mathrm{diag}(H_0,H_1)$, and Maxwell one-form $V_A dX^A$. Set
$$
 L_i=\tfrac12 G^{-1}\partial_iG,\quad t_i=\mathrm{tr}L_i,\quad
 v_i=\partial_i\log\sqrt{|\det H|},\quad
 {\cal D}(Z)=\sum_i\left[\partial_i(H^{ii}Z_i)+(v_i+t_i)H^{ii}Z_i\right].
$$
The product-block connection has $\Gamma^A_{iB}=(L_i)^A{}_B$ and $\Gamma^i_{AB}=-H^{ij}\partial_jG_{AB}/2$. Consequently
$$
 R_{ij}={\cal K}H_{ij}-\nabla_jt_i-\mathrm{tr}(L_i L_j),\quad
 G^{-1}R_{\rm Killing}=-{\cal D}(L),\qquad
 {\cal K}=-\frac{\sum_i(\partial_i^2 H_{1-i}-v_i\partial_i H_{1-i})}{2H_0H_1}.
$$
The covariant derivative here uses the base metric $H$. With $D_{iA}=\partial_iV_A$, $N=\mathrm{tr}(H^{-1}DG^{-1}D^T)$, the equations in these conventions are
$$
 R_{\rm base}+2DG^{-1}D^T-HN=0,\quad
 R_{\rm Killing}+2D^TH^{-1}D-GN=0,\quad
 {\cal D}(G^{-1}\partial_i V)=0 .
$$
All other components vanish by the circular ansatz. Removing the mixed $n=7$ coefficient reproduces the entire inhomogeneous residual before projection in each of the three cases. Reinsertion sets all components to zero. No division by the spin or charge is involved.

## 3. Regular neutral branch

A second argument uses the explicit distorted Kerr vacuum metric in [Shoom, Phys. Rev. D 91, 064030 (2015), Eqs. (1)–(14), (17)–(19)](https://arxiv.org/pdf/1501.06579#page=2). This subsection uses signature $-+++$ and real $\phi$. Put $d=\sqrt{M^2-a^2}$, $x=(r-M)/d,\ \alpha=a/(M+d)$. Choose the Weyl moments $a_2=\lambda,\ a_0=-\lambda$ and all others zero. Then $u_0=\sum a_{2j}=0$. This is a local clock convention for the vacuum perturbation. No condition on matter at a remote asymptotic infinity is assumed.

To see the analytic structure define
$$
 X=x^2-1,\quad S=1-y^2,\quad R_0^2=x^2+y^2-1,\quad
 W_2=(3x^2y^2-R_0^2)/2,
$$
$$
 U_W=\lambda(W_2-1),\quad
 V_W=\lambda^2(W_2^2-R_0^2 x^2y^2)-2\lambda xS,\quad
 f=\alpha e^{2\lambda(x-y)(1+xy)},\quad h=-\alpha e^{2\lambda(x+y)(1-xy)} .
$$
Use $P=1+fh,\ Q_*=1-fh,\ T=f-h,\ W=f+h$ and
$$
\begin{split}
 A&=XP^2-ST^2,\qquad B=(xP+Q_*)^2+(yT+W)^2,\\
 C&=XP(T+yW)+ST(P+xQ_*),\qquad L=yTQ_*-xPW.
\end{split}
$$
Then $F=Ae^{2U_W}/B$, $\omega=4d\alpha/(1-\alpha^2)-2dCe^{-2U_W}/A$, and
$$
 ds^2=-F(dt-\omega d\phi)^2+
 \frac{d^2 B e^{2(V_W-U_W)}}{(1-\alpha^2)^2}
 \left(\frac{dx^2}{X}+\frac{dy^2}{S}\right)+\frac{d^2 XS}{F}d\phi^2.
$$
[weyl.py](weyl.py) verifies the two twist identities, the real and imaginary vacuum Ernst equations for $\mathcal E=e^{2U_W}(A+2iL)/B$, and the two conformal-factor equations for $e^{2k}=A e^{2V_W}/[(1-\alpha^2)^2(x^2-y^2)]$. These are polynomial checks after clearing denominators. The shorthand $Q_*$ here has no relation to an electric charge.

At $x=1$ the intrinsic distortion is $u_+=-\lambda S$. With ${\cal A}_0=(M+d)^2+a^2$ the area density in $y,\phi$ is ${\cal A}_0$, and $\Omega_H=a/{\cal A}_0,\ \kappa_H=d/{\cal A}_0,\ J_H=Ma$ in this clock and the original Weyl axes. These follow from [Shoom, Eqs. (27)–(38)](https://arxiv.org/pdf/1501.06579#page=4). The relation to a clock with nonzero $u_0$ follows from [Eqs. (53)–(56) and (60)–(61)](https://arxiv.org/pdf/1501.06579#page=6). At fixed area and $J_H$, Shoom's rod parameter satisfies $m e^{-u_0}=d$. The choice $u_0=0$ therefore allows fixed $d,\alpha$.

At first order the physical quadrupole is $\lambda=-d^2 g_0$. The leading changes are $g_0 r^2(3y^2-1)$ in $g_{tt}$ and $2a g_0r^2 S$ in $g_{t\phi}$. The latter is removed by $\phi_{\rm nr}=\phi+2a g_0t$. A constant change of Killing basis involves no radial logarithm. The horizon angular velocity in the original axes is distinct from the one relative to the nonrotating buffer.

Take the amplitude derivatives before expanding in inverse radius. At every fixed order in $\lambda$, the differentiated metric is rational in $x,y$. This is true in particular for the second derivative representing two distinct polarized quadrupoles. There is no radial logarithm. Passing to the angular gauge of the first calculation preserves the statement. At each radial degree the leading flat meridional gauge change generated by $\xi^r,\xi^y$ is
$$
 \delta(S g_{yy}-g_{\phi\phi}/S)=2r^2S\,\partial_y(\xi^y/S),\qquad
 \delta g_{ry}=\partial_y\xi^r+r^2\partial_r\xi^y/S.
$$
Axis regularity makes the first source divisible by $S$. Integrate first for $\xi^y/S$ and then for $\xi^r$ in latitude, using reflection symmetry to fix the angular constant and the monopole area gauge for the remaining radial function. Subleading background terms are known sources at later degrees. This construction uses radial differentiation and no radial antiderivative. Any extra mixed growing moment in the Weyl family can be adjusted with the log-free homogeneous solutions of Sec. 1. Thus the family supplies a horizon-regular neutral example with the required obstruction.

## 4. Which coefficients are constrained?

Write $T_0=3ss^T-I,\ T_2=(\hat x+i\hat y)(\hat x+i\hat y)^T$ with $s=\hat z$, and $I_{ij}=2\,\delta L/\delta E_{ij}$. At leading spin-squared order the two parity-even, derivative-free, gravitational electric cubics may be written
$$
 L_3=M^7\chi^2(C_F F_3+C_G G_3),\qquad
 F_3=\mathrm{tr}E^3-\tfrac12 E_{ss}\mathrm{tr}E^2,\quad
 G_3=\mathrm{tr}E^3+\tfrac32 E_{ss}\mathrm{tr}E^2.
$$
Indeed $E^3=E\,\mathrm{tr}E^2/2+\mathbf1\,\mathrm{tr}E^3/3$ for a trace-free symmetric $3\times3$ matrix. The operator projections in units of $M^7\chi^2$ are

| Input and output | $F_3$ | $G_3$ |
|---|---:|---:|
| $I_2/(g_0g_2)$ | $-16$ | $0$ |
| $I_0/(g_0\widetilde g_0)$, distinct aligned inputs | $0$ | $48$ |

For a single aligned field $E=t T_0$ one has $F_3=0,\ G_3=24t^3$, and $I_0=24M^7\chi^2 C_G t^2$. The factor of two between the single-amplitude coefficient and its polarized derivative matters.

Define **projected static slopes** by the table at fixed nonrotating axes, with $R$ an outward length. Combining the zero aligned residue with the [independent $02$ calculation](../EQUATIONS.md), the leading neutral spin-squared values are
$$
 \boxed{\frac{d C^{\rm proj}_F}{d\ln R}=-\frac{16}{45},\qquad
        \frac{d C^{\rm proj}_G}{d\ln R}=0.}
$$
The sign reverses for an inverse length. The aligned zero is exact in spin and charge for these incident sectors. At higher orders in spin extra contractions such as $E_{ss}\,s^TE^2s$ and $E_{ss}^3$ contribute to the same aligned projection. The two experiments alone do not assign separate higher-spin coefficients.

For an explicit nonzero control in the $+---$ component convention put $M=1$ and $Y_{22}=(1-y^2)e^{2i\phi}$. An induced potential $3I_{22}Y_{22}/(2r^3)$ contributes $-3I_{22}Y_{22}/r^3$ to $g_{tt}$. The table therefore gives a factor $48\chi^2$ from $C_F$ to the mixed metric coefficient. For pure gravitational $02$ input the same component solver in full mode gives the log coefficient $-256\chi^2(1-q^2+3\chi^2)(1+q^2/4)/15$. Its division by $48\chi^2$ has the stated neutral small-spin limit.

The local-frame derivative term $M^6\chi D\,\mathrm{tr}[(R_sE)D_\tau E]$, $R_vE=[v\times,E]$, contributes differently when the time direction is changed. On a stationary trajectory with $\boldsymbol\Omega=aE s$, $\mathrm{tr}[(R_sE)(R_{Es}E)]=-2F_3$. At fixed total angular momentum the kinetic contribution to spin must also be included when eliminating the angular velocity. With [the linear result](../../horizon/README.md) $dD/d\ln R=-8/45$ at leading neutral spin, the stationary combination $C_F-2D$ has zero projected slope. In the fully aligned static experiment $R_sE=R_{Es}E=0$. There is no such descendant or rotational torque in that channel.

Interpreting a projected number as a Wilson coefficient requires fixing the worldline variables, the order reduction, the lower interactions and the profile used for the resonant distributions. In a common convention assigning the two residual gravitational static slopes entirely to the displayed two-operator basis, the table specifies their running. It does not determine an independent finite constant. In particular a zero aligned running does not require a zero finite $C_G$. The [matching analysis](../../matching/) treats the choice of finite subtraction.
