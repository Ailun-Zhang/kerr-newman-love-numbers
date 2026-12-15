# A direct metric test of low azimuths on Kerr

Run from the repository root with assertions enabled.

~~~sh
python -B flow/physical/verify_low.py
python -B flow/physical/verify_low.py --full
python -B flow/physical/verify_low.py --static
python -B flow/physical/verify_low.py --tilted
python -B flow/physical/verify_low.py --variations
~~~

The first command tests translations, tilts and the dual readout. The second also solves the four primary configurations. The third sets the spin to zero **before** any inversion. The last two commands are optional. They check six additional configurations and repeat the primary solves with changed lower data, respectively. For one field use **--case direct**, **--case equator**, **--case quadrupole** or **--case octupole**. The optional **--verbose** flag prints the radial powers, the free columns left at each power and the dipole pivots. These runs use one FLINT thread each.

## Metric equations

Use $M=1$, $Q=0$, $u=i a/M$, $z=M/r$ in Boyer–Lindquist coordinates $(t,r,y=\cos\theta,w=i\phi)$. The internal signature of [geom.py](geom.py) is $+---$, so the applied mass potential is $-\delta g_{tt}/2$. A degree $d$ block carries $r^d e^{mw}$ and one extra radial power per covariant angular index. The algebra factors out $(1-y^2)^{m/2}$ with **signed** $m$. The regular harmonic in [kerr_waves.py](kerr_waves.py) includes the missing $(1-y^2)^{-m}$ when $m<0$.

[kerr_waves.py](kerr_waves.py) reconstructs the two chiral vacuum metric fields in the supplement. Each tensor solves all ten linearized Ricci components. A mass octupole of weight $m=\pm1,\pm2$ is the sum of the two chiral octupoles and $2(9-m^2)u/15$ times the difference of the two chiral quadrupoles. This removes the lower applied magnetic moment. The supporting acceleration in the $|m|=1$ field remains. For an axial 20 leg the radial Hertz polynomial is $\Delta^2$. Its horizon area, horizon angular momentum and time normalization are fixed as in the horizon calibration of the supplement. The monic $20$ amplitude $G_{20}$ corresponds to $g_0=2G_{20}/3$ there, hence $\delta\Omega_*=4aG_{20}/3$. All other fields are stationary in these carried axes. A single incident $m=0$ is allowed here. A pair or triple with vanishing total azimuth is excluded.

[kerr_metric.py](kerr_metric.py) expands the four-dimensional inverse metric, connection and Ricci tensor by labelled products. The method uses no field equations for stationary orbit potentials. A Regge–Wheeler angular gauge supplies the ordinary coefficient columns on each forced block. At each radiative root the additional column is a *whole* unit metric wave times $\ln r$, future-regular at $k=\ell$ and decaying at $k=-\ell-1$. Its ordinary Ricci column is the derivative of the linear operator with respect to the radial power. A centered first difference is exact because the operator is at most quadratic in that power. Each log column is independent modulo ordinary columns. Both the log and ordinary Ricci residuals are checked at every step through relative degree 11. The linear transfer law enters only the final comparison.

At $|m|=1$ we determine two ordinary coefficients by compatibility with the next rows. For an odd degree sum they are the polar $tt$ dipole at $k=1$ and angular trace at $k=-1$. The compatibility conditions are at $k=0,-2$. The first fixes the force, the second the power representative without a logarithmic shift of origin. For an even degree sum the two axial coefficients are $tA$ at $k=1$ and $rA$ at $k=0$, with compatibility conditions two powers later. They fix precession and tilt. The code projects onto the cokernel of the entire next indicial matrix and requires every row to agree. If the spin was set to zero before solving, the axial rotation and angular shift are fixed to zero. The optional tilted cases illustrate the difference between that procedure and the limit of spinning axes.

The unconstrained ordinary homogeneous coefficients of the pairs are a choice of particular solution in the annulus. Their products with the last incident leg obey the quadratic no-log argument under the stated balance conditions. The solver does not assign physical finite moments to those particular solutions. **--variations** first changes the degree-one decay column at $k=-2$ and then reverses all input azimuths while retaining the changed column and adding $2/7$ of a homogeneous future wave and $-3/11$ of a homogeneous decay on each pair. The wave of degree $\max(2,|m|)$ uses that pair's parity. A freely added decay tests the local annulus freedom. It need not extend regularly to the horizon. All logarithmic coefficients are compared, including those of the higher waves.

## Which coefficient is tested?

The output of [verify_low.py](verify_low.py) uses monomial coefficients, dividing by $2!$ for a repeated quadrupole. Denote $x=\chi^2$ and use $G_{\ell m}$ for each mass tide. Spins are subextremal.

| Test | Inputs | Measured mode | Separated growth $\alpha$ at the measured degree |
|---|---|---|---|
| direct | $G_{22}^2G_{3,-1}$ | $33$ | $128(14-443x)/4455$ |
| equator | $G_{20}G_{22}G_{31}$ | $33$ | $-128(44x+7)/1485$ |
| octupole | $G_{22}^2G_{3,-3}$ | $31$ | $896(51x+2)/297$ |
| quadrupole | $G_{22}G_{3,-1}G_{3,-3}$ | $2,-2$ | $-256(31557x^2-5557x-252)/467775$ |

For an equatorial point source at fixed azimuth, the angular weights of the first two monomials have ratio $1:-2$. Their combined growth in units of the first weight is $128(56-179x)/4455$. This identity is a test of the selected terms. The program omits the other terms involving a zero-azimuth pair.

For the decay measurement the driver removes every complete running future wave and reads the remaining $tt$ component. For $33$ and $2,-2$ the first allowed degree has no lower radiative term. The $31$ measurement requires one. A unit magnetic $21$ decay contributes at the next power
$$
 -2u y H_{21} + \frac{2u}{3}(1-y^2)H_{21}'=-\frac{10u}{3}H_{31}.
$$
The same coefficient follows from the signed dual of the $16u/15$ magnetic completion, since $\mu_{21}/\mu_{31}=25/8$. Hence the centered solid $31$ coefficient is
$$
 \beta_{31}-\frac{10u}{3}\beta_{21,B}
 =\frac{512u}{280665}(4+3u^2)(126-21185u^2+92976u^4).
$$
Only the full combination is the test against a physical mass octupole. The two pieces have common azimuth, so the even radial-connection factor applies after this sum.

## An explicit origin change

[kerr_center.py](kerr_center.py) uses a translation $T_m$ in the flat oblate coordinates $X_\pm=\sqrt{r^2-u^2}\sqrt S\,e^{\pm w},\ Z=ry$, for $m=\pm1$ and $S=1-y^2$. Suppressing the common azimuthal exponential, its components are
$$
 T_m^r=\frac{r\sqrt{r^2-u^2}}{\Sigma}H_{1m},\quad
 T_m^y=-\frac{y\sqrt{r^2-u^2}}{\Sigma}H_{1m},\quad
 T_m^w=-\frac{m H_{1m}}{S\sqrt{r^2-u^2}},\qquad
 \Sigma=r^2-u^2 y^2.
$$
Using the active Lie derivative of the Kerr metric, the raw coefficients of $r^{-2}Y_{1m}$ and $r^{-4}Y_{3m}$ in the mass potential shift by $-t$ and $-6u^2t$ for displacement $tT_m$. The centered readout is $r_3-6u^2r_1$. The two signs of $m$ give the same check. For the tilted $21$ test, the transverse rotation $R_m=mH_{1m}\partial_y-H'_{1m}\partial_w$ with its exponential shifts the raw spin dipole of $h_{tA}$ by $-2mu$ and the mass quadrupole by $2mu^2$. Restoring the spin axis cancels this change.

A change of center on a *pair* also acts on the remaining incident field. Let $Z=r^\lambda T_m$. The pair changes by $\mathcal L_Zg_0$, and the triple by $\mathcal L_Zh_{\rm remaining}$. The check inserts both terms into all components of the metric equation at four distinct values of $\lambda$. After factoring out $r^\lambda$ the equations are polynomials of degree at most three in $\lambda$ because the field equations contain two metric derivatives and a Lie derivative uses one more. The vanishing residual therefore holds also for the derivative at zero, corresponding to $T_m\ln r$. Changing only the background leaves a nonzero cubic Ricci residual in every tested case.

The raw logarithms illustrate why this matters. Acting on an applied $22$ wave the translation does not reach the $33$ growth. Acting on a unit decaying $22$ wave it adds $-5Y_{33}$ or $+5Y_{31}$ at power $-4$. Acting on the applied $3,-3$ and $3,-1$ waves, the corresponding translations add $6Y_{2,-2}$ and $-2Y_{2,-2}/5$ at power $2$. The calculation restores the entire lower solution before reading the independent decay. It assumes a common center and orientation, and tests the logarithmic response in this prescribed experiment.
