# A spin-induced cubic response to a real quadrupole

## Result

Use a mass quadrupole even under reflection in the equatorial plane, at fixed amplitude in the carried axes. Let $\mathbf s$ be the unit spin direction and $E_{ij}=\partial_i\partial_j U$ the trace-free external tidal tensor at the centre. Write $g=G_{20}$ and $B=G_{22}$ in the monic convention,
$$
 U=g(Z^2-r^2/3)+B(X+iY)^2+\bar B(X-iY)^2 .
$$
Here $r^2=X^2+Y^2+Z^2$ in the applied solid. Set $E_{ss}=s^i E_{ij}s^j$ and $\mathcal Q=2\,\operatorname{tr}(E^2)+E_{ss}^2$. The 22 log in phase with $B$ and the part of its independent decay in quadrature are
$$
 \boxed{\displaystyle
 \alpha_{22}^{\parallel}=-\frac89 M^4\chi^2 B\,\mathcal Q,\qquad
 \beta_{*,22}^{\rm odd}=-\frac{256 i}{135}M^9\chi^3(1+3\chi^2)B\,\mathcal Q .}
$$
For complex $B$ the first projection means $B\operatorname{Re}(\alpha_{22}/B)$. For the second, divide $\beta_{*,22}$ by $B$ before taking its odd part and restore the factor $B$ afterwards. Equivalently use $iB\operatorname{Im}(\beta_{*,22}/B)$ in this fixed-amplitude convention with a real quadrupole. Both extend continuously to zero at $B=0$. The asterisk denotes the [spin subtraction](CALCULATION.md). This is a response in the overlap region with a prescribed angular pattern. The two logs share the real tensor factor, which is strictly positive for a nonzero real quadrupole. Their nonvanishing for $\chi B\ne0$ is a spin effect. Schwarzschild has no corresponding static three-quadrupole resonance, consistent with [Zhang, Eq. (7) and the surrounding discussion](https://arxiv.org/html/2612.01349v1).

The Newtonian angular weights of a companion in the equatorial plane give $g=-3e/4$, $B=3e/8$ at reference azimuth zero and $e=m_c/D^3$. The tensor then has eigenvalues $(2,-1,-1)e$ with the spin in an eigendirection of eigenvalue $-e$. Thus $\mathcal Q=13e^2$, and
$$
 \frac{\alpha_{22}^{\parallel}}{M^4 e^3}=-\frac{13}{3}\chi^2,\qquad
 \frac{\beta_{*,22}^{\rm odd}}{M^9 e^3}
    =-\frac{416i}{45}\chi^3(1+3\chi^2).
$$
A fourth quadrupolar factor in the interaction gives $D^{-12}$, nominally 11PN relative to the Newtonian interaction. This power count alone predicts neither the size nor the sign of a phase correction. An orbit supplies finite forcing frequencies, radiation and evolution in addition to the held-pattern calculation.

## How the two products enter

Measure the cubic coefficient at azimuth two. From $0,\pm2$ the only triples with this sum are $(0,0,2)$ and $(2,-2,2)$. In mass units the first contributes $(512u^2/81)g^2B$ to the in-phase growth, with $u=i\chi$. The second contributes $(512u^2/9)|B|^2 B$. The Hessian of the applied solid is
$$
 E=\begin{pmatrix}
 -2g/3+4\operatorname{Re}B&-4\operatorname{Im}B&0\\
 -4\operatorname{Im}B&-2g/3-4\operatorname{Re}B&0\\
 0&0&4g/3
 \end{pmatrix},
 \qquad \mathcal Q=64(g^2/9+|B|^2).
$$
These identities give the tensor expression above, with $K_{22}=-16iM^5\chi(1+3\chi^2)/15$ and $\beta_{*,22}^{\rm odd}=-2K_{22}\alpha_{22}^{\parallel}$.

For the first product the two aligned variations are obtained from the [distorted Kerr metric](../physical/shoom.py), using the normalization of the carried axes with the same area and angular momentum. The two variations are separately labeled. The coefficient of an ordinary squared input divides the final field by $2!$. The first-order frame shift is $4ag/3$. The three applied modes can be stationary in this chart even though the nonaxisymmetric mode would require a frequency adjustment in nonrotating axes.

For the second product there is no independent third probe. Label the two copies of the identical $22$ mode separately, with $2,-2,2$ as the three signed weights. There are two conjugate pairs, with masks $3$ and $6$. Each supplies the same two pivot equations and hence the same change $\delta u=|B|^2 A[t+2\ln(r/R)]$ in mass units, with $A=-512u(1-3u^2)/45$. Each acts on the remaining $22$ wave once. In the labeled third derivative the corresponding commutator occurs twice. Dividing by $2!$ leaves exactly one spin derivative of the incident $22$ wave per $|B|^2 B$. This factor is important even though the applied and measured waves have the same angular indices.

After removing the parameter variation and the whole running future wave, read the remaining log at $r^{-3}$. No lower radiative degree can contribute to that power at $m=2$. With the default axisymmetric free columns set to zero, the conjugate product has
$$
 \alpha_{22}=\frac{512u^2}{9}-\frac{1024u^3}{945},\qquad
 \beta_{*,22}=K_{22}\left[-\frac{1024u^2}{9}
             +\frac{128u(45360+132277u^2)}{99225}\right].
$$
All ten metric equations are verified through grade nine. A separate quotient calculation gives the same real growth and uses a different azimuthal phase convention. It finds zero separated logs at every higher degree. The [independent Riemann calculation](timed.py) includes both copies of the spin derivative before the factorial is removed. It checks arbitrary logarithmic time slicing, a radial azimuth shift and the complete residual at ordinary, time-linear and logarithmic powers.

The aligned and conjugate products have no forced transverse dipole. The conjugate pair has no polar acceleration by parity. Its $m=0$ axial component carries the change of spin. The other pair has $m=4$ and admits degree four at the two available roots. The tests vary both radial branches, all ten ordinary axisymmetric coefficients from $k=4$ to $-5$ and the residual radial relabeling of azimuth. For real perturbations these leave the two displayed projections unchanged. The opposite azimuth is also solved explicitly.

## A common comparison frame

The same $|G_{22}|^2$ changes the response of several sectoral probes. For $l=m=2,3$ and the additional test $l=m=4$, write $A_m=\operatorname{Re}\alpha_m$. In the common coordinate gauge of the four-dimensional solve the results satisfy
$$
 \alpha_m-A_m=-\frac{512 m u^3}{945},\qquad
 \frac{\beta_{*,m}+2K_m A_m}{m K_m}
       =\frac{64u(45360+132277u^2)}{99225}.
$$
A radial angle $w_{\rm old}=w_{\rm new}+\lambda |B|^2\ln(r/R)$ adds $m\lambda$ to the growing coefficient. A rigid rotation with ordinary axisymmetric coefficient $h_{tw}=v\,r^2(1-y^2)|B|^2$ adds $-4mvK_m$ to the independent decay. Thus in mass units a single choice
$$
 \lambda=\frac{512u^3}{945},\qquad
 v=\frac{16u(45360+132277u^2)}{99225}
$$
removes both remaining terms for the two principal probes. The third probe verifies the common offsets independently. These choices specify a shared frame for the calculation. No uniqueness of a globally calibrated angular velocity or extension to arbitrary degree is assumed. The two projected results in the first box require neither adjustment.

## Which amplitude is fixed?

The derivative $\partial_u H_{22}$ keeps the applied $B$ fixed. If the same angular pattern also has a fractional amplitude rate $\nu=\partial_t\ln|B|$ of order two in the applied fields, the third-order change is $\nu\,t\, B H_{22}$ in the original clock. Retaining the time derivatives in the equations gives
$$
 \Delta\alpha_{22}^{\parallel}=0,\qquad
 \Delta\beta_{*,22}^{\rm odd}=4M\nu K_{22} B.
$$
For a changed time slicing the prescribed envelope must be compared at the same physical time. For example $T=t+\kappa\ln(r/R)$ supplies an additional prescribed term $-\nu\kappa\ln(r/R)B H_{22}$ on that slice. Treating it as a new intrinsic growing log would compare two different drives.

For a short interval with $|\nu t|\ll1$ a prescribed rate $\nu=-(4/9)\chi^2 M^3\mathcal Q$ would cancel the indicated odd decay without cancelling the in-phase growth. For the equatorial Newtonian angular weights this is $-(52/9)\chi^2 M^3 e^2$. This is a controlled variation of the source, only to the order kept in the calculation. The variation of the spin-loss rate induced by an order-two fractional change in $B$ starts at fourth order in the fields. A phase rate alone shifts the even response. The full check substitutes both parts of this rate into the metric equations, with the common phase and rotation settings above. It finds zero residual decay and unchanged in-phase growth. No mechanism forcing an actual companion to track either rate is assumed.
