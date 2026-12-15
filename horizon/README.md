# Horizon kinematics, frequency response and the radial connection

These independent Wolfram Language calculations use no code generation, external file downloads or add-on packages. Start a fresh Wolfram kernel in the repository root.

~~~wolfram
Get["horizon/run.wl"]
~~~

The first association reports eight booleans. The second reports 23 pure-branch cancellations and 200 two-sided degree differences in the Gamma functions. The finite numerical checks use positive real lengths, the Gauss branch continued from the regular solution and pure imaginary $p=ima/d$. The numerical tolerance is $10^{-58}$. Exact tests include both signs of the angular eigenvalue and the ratio of the two spin channels. To read individual expressions load each file by itself.

| File | Calculation |
|---|---|
| [knlog.wl](knlog.wl) | Angular expectation, radial resonance, Kerr quadrupole recurrence and gravitational logarithm |
| [frequency.wl](frequency.wl) | Independent derivative of the charged radial equation and conversion to the linear radiative variables |
| [connection.wl](connection.wl) | Analytic continuation in degree, connection derivative, collision of the radial powers and first spin corrections |
| [response.wl](response.wl) | Finite *resonant* quadrupole term in the degree convention and its length dependence |
| [spin_dressing.wl](spin_dressing.wl) | A fixed-total-spin Routhian identity for arbitrary trace-free symmetric tidal tensors |
| [horizon.wl](horizon.wl) | The area, horizon generator, surface gravity, shape and the angular momentum density of the aligned Kerr quadrupole |
| [charged_horizon.wl](charged_horizon.wl) | Neutral Maxwell equations, axial flux primitive, charge transformation and fixed horizon charges |
| [magnetic_clock.wl](magnetic_clock.wl) | Magnetized Kerr–Newman calibration at fixed area, angular momentum and charge |

For the arbitrary multipole extension see [the horizon and frame calculations](../axis/README.md). For the exact spinning extremal limit see [the radial continuation](extreme/README.md). The finite response in [the point-source calculation](../matching/MATCHING.md) has a different subtraction.

## The frequency derivative

Use $x=r-M$, $b^2=M^2-Q^2$, $d^2=b^2-a^2>0$, $p=iam$ in this subsection, and $v=i\omega$ for the phase $e^{-i\omega t+im\phi}$. For $Q\ne0$, start from [Hintz, Eqs. (7)–(16)](https://arxiv.org/abs/2609.33661). Set $L=\ell(\ell+1)$, $t=3M/(2Q)$, $A=(M^2+Q^2)/b^2$, $B=2MQ/b^2$, and let $\epsilon=\pm1$ label the radial system. The signed angular eigenvalue has $\lambda^2=t^2+L-2$ at zero frequency. Its square has derivative
$$
 \partial_{a\omega}\lambda^2=m\Lambda,\qquad
 \Lambda=-2A-\frac{9+A}{2L}
 -\frac{(3+3A)t/(2L)+B(1-2/L)}{\lambda}.
$$
To obtain it, restrict to the positive imaginary eigenspace of the angular symmetry of the first-order system. In Pauli notation the operator is $i\sigma_3\partial_\theta-W\sigma_2+Y\sigma_1$, where $W=3\cot\theta/2+\epsilon(m/\sin\theta-Aa\omega\sin\theta)$ and $Y=t+\epsilon Ba\omega\cos\theta$. At zero frequency the anticommutator with $\sigma_1$ gives weights $(1+\eta t/\lambda)/2$ on spin $\epsilon(3+\eta)/2$, $\eta=\pm1$. The anticommutator with $\sin\theta\,\sigma_2$ gives $\langle\sigma_2\sin\theta\rangle=\epsilon m(2/L-1)/\lambda$. The squared operator has cross term $-\sigma_1 W'-\sigma_2Y'$. Taking its derivative in this signed eigenbranch and using the spin-harmonic expectation $\langle\cos\theta\rangle_s=-sm/L$ yields the result.

The zero-frequency monic polynomial has degree $n=\ell+(1+3\epsilon)/2$ and is $U=x^n+(pn/\ell)x^{n-1}+\cdots$. The first derivative of the radial equation gives the polynomial source
$$
 S=[2(r^2+a^2+2Q^2\Delta/b^2)+\epsilon B\Delta/(t+\epsilon\lambda)]U'
 -[6\epsilon M(Mx+b^2)/b^2+p\Lambda]U.
$$
Pull out the highest power using the monic degree-$(n+1)$ solution. The coefficient of $x^n$ that remains is $2M(2\ell+1)$, because the coefficient of p reduces to zero modulo $\lambda^2-t^2-L+2$. This is true in both systems. The growing ingoing log is $2Mi\omega U$. The derivative of the common radial phase supplies $-2Mi\omega\ln r$ and cancels the growth in the inertial representation. The independent decay log is $-4Mi\omega K$. This is a near-zone frequency derivative at fixed subextremality. The Kerr limit is taken on the physical variables after the conversion, as the auxiliary charged basis is singular at $Q=0$. For Kerr compare [Charalambous, Dubovsky and Ivanov, Eq. (6.16)](https://arxiv.org/html/2102.08917v1#S6.E16).

## Leading quadrupolar normalization

For a static axisymmetric gravitational tide $g_0$ with no electric or magnetic drive, the stationary separated axes rotate at $\delta\Omega_*=2a g_0$ relative to nonrotating buffer axes. The probe frequency in these axes is $\omega-2\delta\Omega_*$. The coefficient of the real mass quadrupole is defined by $I_{22}=-16M^7\chi^2 C_{02} g_0 g_2$. In the outward length convention,
$$
 \frac{d C_{02}}{d\ln R}=-\frac{16}{45}(1-q^2+3\chi^2)(1+q^2/4).
$$
In the neutral slow-rotation limit the linear kinetic operator $D M^6\chi\,{\rm tr}[(R_s E)D_\tau E]$ has slope $-8/45$. Here $R_sE$ is the infinitesimal rotation $[s\times,E]$ about a unit axis s. In fixed total-spin variables the precession contribution to the targeted cubic invariant is $-2D$. The identity $ {\rm tr}[(R_s E)(R_{Es}E)]=-2[{\rm tr}(E^3)-(s\cdot E s){\rm tr}(E^2)/2]$ follows by expansion for an arbitrary real symmetric trace-free E.

For comparison, in neutral Kerr keep just the degree derivative term from the radial source. With $h=2a/d$ and $\ell=m=j=2$ its in-phase projection gives
$$
 C_{02}^{\rm conn}=\frac8{45}(1+3\chi^2)
 \left[2\ln(2d/R)+2(\gamma_{\rm E}+\operatorname{Re}\psi(1+ih))
 -H_4-2H_5+\frac2{1+h^2}+\frac4{4+h^2}\right].
$$
Its limit at $R=2M$ as $\chi\to0$ is $-146/225$ and its length derivative agrees with the full logarithm. This calculation singles out the resonant radial source in the frequency problem. The nonresonant source, definitions of applied fields, other dynamical operators and time-dependent spin must be matched before assigning a complete local conservative Wilson coefficient. The code does not use this finite number to normalize any of the static cubic examples.
