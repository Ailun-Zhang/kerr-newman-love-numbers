# Solid inputs, separated growth and the independent decay

## Conventions

Use $G=c=M=1,\ u=ia,\ z=\cos\theta,\ D=1-z^2,\ y=i\phi_{\rm in}$. The weak potentials are $V=-A_v$ for Maxwell theory and $U=-\delta\log N$ for gravity. In the metric reconstruction the sign of the incident and measured gravitational potential can be reversed together, since there are three inputs and one output. The real fields are polarized before selecting a fixed azimuth. No Taylor factorial multiplies the reported coefficient of the input product.

Let $H_{\ell m}(z)$ be the monic multiple of the $m$-th derivative of $P_\ell(z)$ for $m>0$. The separated scalar harmonics are $D^{m/2}e^{my}H_{\ell m}$. To fix an external moment, take the mass-independent terms in the linear fields at fixed spin length and use
$$
 X_+=(r+u)\sqrt D\,e^y,\qquad Z=rz,\qquad R^2=r^2-u^2D.
$$
If $H_{\ell m}=\sum h_j z^j$, the solid harmonic is
$$
 T_{\ell m}=X_+^m\sum_j h_j Z^j R^{\ell-m-j}.
$$
Here $Z$ is Cartesian height and $R$ is the Euclidean radius of the flat part of the ingoing oblate chart. Specifying a pure $T_{\ell m}$ fixes lower applied harmonics in a separated basis. Omitting them changes the incident field.

## Maxwell input and output

Three copies of $T_{31}=X_+(Z^2-R^2/5)$ are applied in $V$. Use $\Phi$ with $d\Phi=i_K(F+i*F)$, ${\rm Re}\Phi=-A_v$, $K=\partial_v$, and $i\,{\rm Im}\Phi$ as the odd potential. The real and imaginary projections act before complexifying the azimuthal amplitudes. The linear Maxwell solutions have the following applied parts.

| Wave | $V$ | $i\,{\rm Im}\Phi$ |
|---|---|---|
| $E_{31}$ | $T_{31}-(4/75)u^2 X_+$ | $-(8/15)uX_+ Z$ |
| $B_{21}$ | $uX_+/2$ | $-X_+Z$ |
| $E_{11}$ | $X_+$ | $0$ |

Here $B$ is the positive-helicity field minus the negative-helicity field. The incident combination is
$$
 E_{31}-\frac{8}{15}u B_{21}+\frac{8}{25}u^2 E_{11}.
$$
This leaves no independently applied dipole or magnetic moment.

At cubic order the running applied field is measured in descending degree. Denote the unremoved log tensor by $F_{\log}$ and its densitized dual by the corresponding coefficient of $\sqrt{-g}F^{\mu\nu}$ in the real angular convention. The code reads the electric mode from $F_{vy}/m$, and the odd one from the negative of the $rz$ density divided by $m$. At each nonzero degree, it subtracts the **complete retarded solution** with the measured leading coefficient. This removes the subleading powers as well. All tensor components of the difference vanish until the first independent decay.

For output bookkeeping only, normalize every odd reference to a positive leading odd potential. The measured separated coefficients are
$$
 \begin{aligned}
 A_6&=176u/14625,& A_5&=-3312u^2/17875,\\
 A_4&=4096u/219375-128512u^3/804375,&
 A_3&=32(288-100u^2-4553u^4)/3378375 .
 \end{aligned}
$$
The electric $T_{33}$ component of the same growing field is
$$
 A^{\rm solid}_{33}=A_3-\tfrac14u A_4-\tfrac8{135}u^2 A_5+
            \tfrac4{121}u^3 A_6
 =\frac{1024}{375375}+\frac{2432}{433125}\chi^2+
   \frac{5536}{675675}\chi^4 .
$$
It is strictly positive. By contrast, $A_3$ changes sign at the positive root of $288+100\chi^2-4553\chi^4=0$. The independent $r^{-4}\log(r/\mu)$ decay follows the separated branch. At $m=3$ there is no lower multipole that can mix into this leading decay.

## Gravitational input and output

Use two copies of $T_{22}$ and one $T_{62}$. Denote even and odd gravitational Hertz combinations by $G$ and $B$, with $B$ the difference of the helicities as in the [low-mode construction](../low_modes/BASIS.md). Odd refers here to a gravitational twist, not to a Maxwell field. The triangular conversion gives the pure input
$$
 G_{62}+\frac{32}{33}u B_{52}+\frac{1456}{1815}u^2G_{42}
           +\frac{224}{495}u^3 B_{32}+\frac{368}{2079}u^4 G_{22}.
$$
The other two incident $G_{22}$ waves already have the intended solid normalization. In [gravity.json](data/gravity.json), **input_basis** records the coefficient of each lower solid field after stripping the power $u^{\ell-j}$ from a shift $\ell\to j$. The input combination cancels every lower applied coefficient.

The measured gravitational output has separated coefficients
$$
 A_8=-48544/20349,\qquad A_7=-370912u/176715,\qquad
 A_6=-53888/8423415-8513408u^2/16081065.
$$
Here $A_7$ multiplies the unrescaled odd Hertz combination. It contributes $-2u A_7/7$ to the electric solid $T_{66}$. The $86$ mode has no direct $T_{66}$ component. Hence
$$
 A_6=A_0\left(1-\frac{731621}{8841}\chi^2\right),\qquad
 A^{\rm solid}_{66}=A_6-\frac27 u A_7
     =A_0\left(1+\frac{9251}{842}\chi^2\right),\quad
 A_0=-\frac{53888}{8423415}.
$$
The first coefficient changes sign and the second remains negative. Direct metric subtraction leaves the leading independent decay at $r^{-7}\log(r/\mu)$. The two cases use the same charge-free theory but different applied fields. Neither calculation requires a nonlinear charging map.

## Source checks

Both source calculations use the [radial Green pairing](../cubic/DERIVATION.md) with the actual degree $\ell$ and azimuth $m$. The upper indicial power is $\ell-s$ and the lower is $-\ell-s-1$, with $s=1$ for Maxwell theory and $s=2$ for gravity. For total applied degree $L$, the source starts at $r^{L-s}$. The required radial deficit is $L+\ell+1$, equal to 13 in the $33$ calculation and 17 in the $66$ calculation. The metric and field routines retain the spin variable exactly in these grades. Higher powers cannot enter either indicial row by triangularity. The full Maxwell-source test additionally reaches deficit 19 to include the other allowed daughters through $\ell=9$.

Write $\rho(f)=[r^{-1}]f$. With the monic polynomial adjoint $P$, the source identity is
$$
 \beta=-2K_{\ell m}\alpha-\rho(P S)/(2\ell+1).
$$
The polynomial residue vanishes in each selected channel. The second adjoint fixes the measured growth. The code compares the results to a separate direct recurrence in powers and logs, and to the four-dimensional tensor subtraction. For electromagnetic incidence the quadratic metric is sourced by the Maxwell stress and all cubic terms from its action on the incident field are included. The independent gravitational metric calculation retains both intermediate pairs.

Free pair data are tested separately. For a remaining tide of degree $t$, homogeneous pair degree $J$ and target $\ell$, only $J\le t+\ell$ can contribute via decay. Growth is allowed through $J\le L-t$ at fixed applied order. The azimuthal lower bounds are two for the Maxwell problem and four for gravity. The 10 Maxwell and 20 gravitational checks exhaust these choices for the target response. The pair equations contain no time-translation, spin or force dipoles in the sectors used here. These statements concern one complex amplitude coefficient at fixed subextremal spin, without assuming a globally stationary real dissipating field.

## Response and finite convention

Set $d_\chi=\sqrt{1-\chi^2}$, $p=im\chi/d_\chi$. In the sectoral modes $\ell=m$ define
$$
 h_{ms}=\frac{(-1)^s4^m(m+s)!(m-s)!}{(2m+1)!(2m)!},\qquad
 D_m(\chi)=\prod_{j=1}^{m-1}\left[1+\left(\frac{m^2}{j^2}-1\right)\chi^2\right].
$$
With $A_m$ the measured **separated** coefficient,
$$
 \boxed{\beta=2im\chi\,h_{ms}D_m(\chi)A_m .}
$$
In this basis $h_{31}=-16/525$ and $h_{62}=1024/1486485$. The [static inputs](data/static.json) give $k_0=-16384/197071875$ and $-55181312/12521280046275$, respectively. The associated dimensional powers are $M^{13}$ and $M^{17}$. The sign at fixed positive $\chi$ is controlled by $h_{ms} A_m$.

For the finite comparison, continue the radial degree to $\nu$ at fixed $m,a,M$, use unit leading radial powers, and remove the freely chosen applied solution, the assigned Laurent particular, the derivative of the applied Frobenius solution including its collided tail, and the iteration of the existing decaying solution with its coefficient held fixed. In unit mass the regular connection is
$$
 K_\nu^{(s)}=(2d_\chi)^{2\nu+1}
 \frac{\Gamma(-2\nu-1)\Gamma(\nu+s+1)\Gamma(\nu+1+p)}
 {\Gamma(2\nu+1)\Gamma(s-\nu)\Gamma(p-\nu)} .
$$
The real part of $A_m\partial_\nu K_\nu^{(s)}|_{\nu=m}$ is the resonant contribution
$$
 k_{\rm conn}^{\rm even}=
 \pi m\chi\coth(\pi m\chi/d_\chi)\,h_{ms}D_m(\chi) A_m .
$$
It approaches $k_0$ and shares the nontrivial zero of $\beta$. This specifies one connection term. Ordinary Laurent pieces can reach the nominal decay power as well. The Maxwell data record such terms at $r^{-5}$ in the spin-one master variable under **ordinary**, including a nonzero even term at order $u^4$. No zero of the complete finite interaction follows without a prescription for all such pieces.
