# Incident data, frame and readout

## Which moment is held fixed?

Set $M=1,\ u=ia,\ z=\cos\theta,\ D=1-z^2,\ y=i\phi_{\rm in}$, and use ingoing Kerr coordinates $(v,r,z,y)$. Mass units can be restored by $r\mapsto r/M,\ u\mapsto i a/M$. Write $Y_{\ell m}=D^{m/2}e^{my}H_{\ell m}(z)$ for the monic multiple of the ordinary $m$-th derivative of $P_\ell$, with the angular factor included. In particular
$$
 Y_{21}=z\sqrt D\,e^y,\quad Y_{22}=D e^{2y},\quad
 Y_{31}=(z^2-1/5)\sqrt D\,e^y,\quad
 Y_{53}=(z^2-1/9)D^{3/2}e^{3y}.
$$
The leading gravitational potential in the code is $\delta\log N$. Its weak Newtonian counterpart is $U=-\delta\log N$. A simultaneous sign reversal of three applied fields and one output leaves the cubic map invariant. Take the coefficient of $\epsilon^2\eta$ for $\epsilon Y_{2m_p}+\eta Y_{31}$ with the respective radial factors. No extra factorial enters.

The first-order solutions are the two helicities reconstructed from the horizon-regular polynomial Hertz mode in the outgoing radiation gauge, expressed in an ingoing chart. At $m=1$, do not set the axial dipole of the linear wave to zero. The higher fields have $|m|\ge2$ and can use the Regge–Wheeler angular conditions. The calculations are stationary at fixed $|a|<1$. They isolate the complex Fourier coefficient before any conjugate modes are added.

## The separated and solid incident fields

In the flat part of the applied expansion use
$$
 X_+=(r+u)\sqrt D\,e^y,\qquad Z=rz,\qquad R^2=r^2-u^2D,
 \qquad T_{31}=X_+(Z^2-R^2/5).
$$
Separate terms of zero mass degree at fixed spin length. They give the applied solid harmonics. The second column below is the gravitational twist potential in the normalization $i\,\operatorname{Im}\xi$, $\xi=(1-\mathcal E)/(1+\mathcal E)$, continued from real fields. In particular the symbol for the imaginary part acts before the Fourier coefficients are complexified.

| Incident solution | $\delta\log N$ | $i\,\operatorname{Im}\xi$ |
|---|---|---|
| electric $21$ | $X_+ Z$ | $u X_+$ |
| electric $22$ | $X_+^2$ | $0$ |
| electric $31$ | $T_{31}+4u^2X_+/15$ | $16uX_+ Z/15$ |
| odd $21$, difference of the two Hertz helicities | $-uX_+$ | $-X_+Z$ |

The code derives each entry from the metric and the twist equation. For example, with $h_{vr}=0$, the flat twist coefficient is
$$
 \frac{D}{2m(r^2-u^2z^2)}
 \left[(r^2-u^2)(-\partial_z h_{vv}+\partial_r h_{vz})
               +u(m h_{vz}-\partial_z h_{vy})\right].
$$
Define a purely electric octupole by adding $(16/15)u$ times the odd $21$ wave. The magnetic-type gravitational quadrupole cancels and the resulting potential is
$$
 \delta\log N=T_{31}-\frac45u^2 X_+ .
$$
The remaining linear term enforces force balance. To see its sign, write $E_{ss}=\partial_Z^2(-T_{31})=-8 X_+/5$ along the spin axis. The energy of the intrinsic Kerr quadrupole in this field is $H_Q=a^2 E_{ss}/2$ per unit mass. The compensating Newtonian dipole $U_{\rm dip}=4u^2 X_+/5$ obeys $\nabla(U_{\rm dip}-H_Q)=0$. A frame attached to the hole must account for the corresponding acceleration. The experiment cannot be described as an unaccelerated fixed center with that term discarded.

**Precession.** For the $21$ quadrupole the twist $uX_+$ is precisely a rotation of the applied axes. In the convention $E_{ij}=\partial_i\partial_j U$ the spin-following angular velocity is $a E\cdot\hat s$. It is nonzero for $21$ and zero for $22$. The $33$ result therefore holds for data stationary in that spin-following frame. Imposing the same probe as a static inertial tide would require a frequency and frame conversion. The $55$ experiment avoids this first-order rotation. These coefficient experiments imply no globally steady state for an arbitrary real tide with its conjugate and its torque.

## The apparent quadratic logarithms

Use the axial covector $X_A=(mY/D,D\partial_zY)$ in $z,y$ coordinates. Applying the algebraic angular gauge transformation at order $uY_{21}$ leaves the $\ell=1$ coefficients of $h_{vA},h_{rA}$
$$
 U_1=r^2-2r+\frac4{5r},\qquad V_1=-\frac{r^2}5+\frac{2r}5+\frac25 .
$$
The axial rotation that would remove $V_1$ solves $r^2\lambda'=-V_1$, hence
$$
 \lambda=r/5-(2/5)\log r+2/(5r)+\mathrm{const}.
$$
Its logarithmic part acts on the electric linear waves through an angular Lie derivative. In $h_{vv}$ this contributes $4(r-2)^2/5$ to the $21\times21$ logarithm and $8(r-1)(r-2)^2/5$ to the $21\times31$ logarithm at first order in $u$. These are exactly the apparent extra logs in this dipole-fixed gauge. They disappear when the actual incident fields and the reference are kept in a common log-free frame. The checks use both the derivative of the azimuthal phase and the derivative of the polar factor.

## Two independent radial tests

Use the [Green identity](../cubic/DERIVATION.md) with $\ell=3,4,5,\ldots$, $p=mu$, $j=2$, and $2\ell+1$ replacing $13$. For the spin-two source $S$, the monic adjoint polynomial $P$ has degree $\ell+2$ and its decaying partner $P_d$ starts at power $1-\ell$. The two projections determine
$$
 \alpha_T=\frac{[r^{-1}]P_dS}{2\ell+1},\qquad
 \beta_T=-2K_{\ell m}\alpha_T-\frac{[r^{-1}]PS}{2\ell+1}.
$$
Here
$$
 K_{\ell m}=-m u\,h_{\ell2}\prod_{j=1}^{\ell}\left[1+\left(1-m^2/j^2\right)u^2\right],
 \qquad h_{\ell2}=\frac{2^{2\ell}(\ell+2)!(\ell-2)!(\ell!)^2}{(2\ell+1)!(2\ell)!}.
$$
Both residues vanish at quadratic order. The homogeneous pair freedoms are tested with both possible radial branches, including the axial waves allowed by parity. At cubic order $[r^{-1}]PS=0$ throughout the tested range. The growth coefficients, in the separated curvature normalization, are
$$
 \alpha_{T,33}=\frac{56}{495}+\frac{14}{165}u^2,\qquad
 \alpha_{T,53}=0,\qquad
 \alpha_{T,55}=-\frac{3136}{1287}.
$$
There is no other growing log. The values agree for the separated incident fields and the corrected solid octupole. The sectoral scalar normalization is $4/[\ell(\ell-1)]$ times the curvature coefficient on either branch. At zero spin the scalar values $\alpha_{33}=112/1485,\ \alpha_{55}=-3136/6435$ and $k^{(0)}_{33}=128/22275,\ k^{(0)}_{55}=-14336/9555975$ agree with the [earlier static kernel](https://github.com/Ailun-Zhang/cubic-love-numbers/tree/main/away_from_extremality/route_a). Use $M^{11}$ and $M^{13}$, respectively, to restore the length powers of the two static decay coefficients.

The curvature source starts at $r^{7-2}$ and its response diagonal is $r^{-\ell-3}$, giving $7+\ell+1$ deficits from the highest power. The retained 15 deficits cover through $\ell=7$. The polynomial Hertz data and the triangular angular and radial recurrences cost at least one radial power per power of $a$. This is checked on the incident coefficients. For a freely normalized pair degree $J$ and a remaining tide of degree $t$, a decay starts at weighted metric power $t-J-1$, so only $J\le t+5$ can reach a target of degree at most five. A growing addition has $J\le7-t$ at the fixed applied degree. The insertion checks use those ranges. No fit in $a$ is involved.

## Why the solid $53$ readout is different

A separate metric computation obtains the applied log directly from $-h_{vv}/2$ and subtracts the entire linear retarded wave with this measured coefficient in the same angular gauge. The full residual log tensor vanishes at every earlier power, and its leading $33$ and $55$ decays give the ratios in the [guide](README.md).

For $m=3$, continue two powers past the $33$ response. The coefficient of $r^{-6}Y_{53}$ in the remaining spheroidal-coordinate potential is $7u^2\beta_{33}$. A unit Cartesian solid $33$ decay contributes by itself
$$
 \frac{X_+^3}{R^7}
 =r^{-4}Y_{33}
 \left[1+\frac{3u}{r}+
 \frac{u^2}{r^2}\left(3+\frac72 D\right)+O(r^{-3})\right].
$$
Its coefficient along $Y_{53}$ is $-7u^2/2$. Removing that contribution leaves $(21/2)u^2\beta_{33}$ as the solid $53$ readout in this specified basis. It is lower-multipole mixing. It does not supply a separate $53$ source resonance or a new invariant local coefficient. The displayed relation uses unit mass. With dimensionful $a$ the mixing factor is $-21a^2/2$.
