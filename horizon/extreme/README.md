# From a tidal logarithm to the two horizons

A single amplitude controls two distinct statements. In the matching region it determines the response logarithm and the finite resonant part of the Love coefficient. On a rapidly rotating hole it determines a high-derivative tail of the horizon fields. This note treats a single output harmonic of a stationary polarized tide. The quantity that appears below is a projection of the field regular at the future event horizon.

The [two-horizon identity](TRANSFER.md) extracts an inner amplitude from the full regular solution and relates it directly to both the exterior logarithm and the finite resonant Love number.

## Run

Use Python 3.12 with mpmath installed. From the repository root run

~~~sh
python -B horizon/extreme/confluence.py
~~~

The tests compare both signs of $ma$ and both spin sectors. The calculation uses 83 decimal digits, raised to 144 digits for the continuation to the inner horizon. It tests 40 polynomial limits, 100 differentiated horizon coefficients, 10 inner amplitudes, 10 two-sided integral evaluations, 5 confluences and 5 far decompositions. The error threshold is $10^{-44}$. In Wolfram Language run

~~~wolfram
Get["horizon/extreme/confluence.wl"]
Get["horizon/extreme/stokes.wl"]
~~~

The first script checks the Laplace identity, 192 recurrence identities, 128 extremal coefficients and 20 polynomial solutions. The second checks 36 logarithmic coefficients, 13 independent large-radius residues, 18 complex contour residues and 30 order-lowering identities. For the connection to the full stationary fields see [the reconstruction lemma](../../transport/extreme/README.md).

## One radial equation

Let $x=r-M$, $b^2=M^2-Q^2$, $d^2=b^2-a^2\ge0$, $\Delta=x^2-d^2$, $p=iam\ne0$, with $a,m$ real. After neutralization the seed radius is $x+b$. Set $j=1,2$ in the convention where the spin weight is $-j$, $N=\ell-j$, and use the ingoing, horizon-regular projection. The monic regular polynomial of the linear equation is $U_\ell$ and the monic independent decay is $D_\ell\sim x^{-\ell-j-1}$. After subtraction of the ordinary forced part, the resonant contribution $F$ obeys
$$
 \mathcal L_{\ell j}F=(2\ell+1)\alpha U_\ell,\quad
 \mathcal L_{\ell j}=\Delta\partial_x^2+2[(j+1)x+p]\partial_x-(\ell-j)(\ell+j+1).
$$
The removed part is a polynomial plus an angular projection of a strictly proper rational field with poles confined to $x=-b\pm ia\cos\theta$. It is analytic in a neighborhood of each real horizon for $a\ne0$ and on a collar of their extremal limit. This is the substantive nonlinear input. The homogeneous horizon condition and the separated ODE alone would not guarantee it.

The identity $\partial_x^N\mathcal L_{\ell j}=\mathcal L_{\ell\ell}\partial_x^N$ gives, with $Y=\partial_x^{N+1}F$,
$$
  \Delta Y'+[2(\ell+1)x+2p]Y=P,\qquad P=(2\ell+1)N!\,\alpha.
$$
This derivative annihilates any freely added $U_\ell$. The homogeneous solution is proportional to $\Delta^{-\ell-1}\exp(-2p I)$, where $I'=1/\Delta$ and $I(\infty)=0$ in the exterior. In particular
$$
 D_\ell^{(N+1)}=c_D\Delta^{-\ell-1}e^{-2p I},\qquad
 c_D=(-1)^{N+1}\frac{(2\ell+1)!}{(\ell+j)!}.
$$
These constants follow from the leading radial powers. They use the normalization of a derivative of a potential, not a unit flux.

## Matching and the inner branch for d positive

For $d>0$, $I=(2d)^{-1}\ln[(x-d)/(x+d)]$. The future-regular solution of the first-order equation has
$$
 Y=P\Delta^{-\ell-1}e^{-2p I}\int_d^x(t-d)^{\ell+p/d}(t+d)^{\ell-p/d}\,dt .
$$
A logarithm in this primitive is fixed by its $t^{-1}$ coefficient. Expansion in $t+d$ gives
$$
 [t^{-1}]\,(t-d)^{\ell+p/d}(t+d)^{\ell-p/d}=
 -\frac{2^{2\ell+1}}{(2\ell+1)!}\prod_{k=-\ell}^{\ell}(p+kd).
$$
Hence the coefficient of the log in $Y$ is exactly $\beta D_\ell^{(N+1)}$ with $\beta=-2K_{\ell m}^{(j)}\alpha$ in the potential normalization. This derivation never varies an angular harmonic. The same integral from root to root fixes the inner-horizon continuation.

More explicitly, the monic regular field at noninteger radial degree $\nu$ is
$$
 U_\nu=\frac{(2d)^{\nu-j}\Gamma(\nu+j+1)\Gamma(\nu+1+p/d)}
 {\Gamma(2\nu+1)\Gamma(j+1+p/d)}\,
 {}_2F_1\left(j-\nu,\nu+j+1;j+1+p/d;\frac{d-x}{2d}\right).
$$
For $F=\alpha\partial_\nu U_\nu|_\ell$ the nonpolynomial branch at $w=(x+d)/(2d)\downarrow0$, approached from between the horizons in the ingoing chart, begins with
$$
 F_{\rm refl}=
 \alpha\,(-1)^{N+1}\frac{N!(2d)^N}{(2\ell)!}
 \Gamma(\ell+1+p/d)\Gamma(j-p/d)\,
 w^{-j+p/d}[1+O(w)] .
$$
Apply the Gauss connection formula at 1. The reflection amplitude vanishes for $U_\ell$ itself because $1/\Gamma(j-\nu)$ vanishes there. Differentiation replaces this simple zero by $(-1)^{N+1}N!$. Compare the linear static transmission result in [Sbierski, Sec. 6.2.3](https://arxiv.org/html/2201.12295#S6.SS2.SSS3). This is a statement about the indicated ingoing field and the finite-advanced-time branch. Frames adapted to different Cauchy-horizon branches use different boosts. No conclusion about a scalar curvature divergence, a compact-data evolution, or strong cosmic censorship follows from this single stationary coefficient.

## A spinning extremal hole

For $d=0$ take $b=|a|>0$. A direct solution, with the logarithm branch fixed by continuity from positive x, is
$$
 U_\nu(x)=\frac{1}{\Gamma(2\nu+1)}
 \int_0^\infty e^{-t}t^{\nu+j}(2p+xt)^{\nu-j}\,dt .
$$
This is a Laplace representation of the regular Tricomi branch, also used in linear extremal calculations such as [Bhatt, Chakraborty and Bose](https://arxiv.org/abs/2412.15117). The result follows directly by integrating the identity
$$
 \mathcal L_{\nu j}\{e^{-t}t^{\nu+j}(2p+xt)^{\nu-j}\}
 =-2p(\nu-j)\partial_t\{e^{-t}t^{\nu+j+1}(2p+xt)^{\nu-j-1}\}.
$$
It is monic at positive infinity. Its regularity can be seen without an asymptotic hypergeometric prescription. Take $\mathrm{Im}\,x$ of the same sign as $\mathrm{Im}\,p$. Then $|2p+xt|\ge 2|p|$ throughout the half-disk, for $t\ge0$. Near integral degree all radial derivatives and one degree derivative converge uniformly up to the two real rays and $x=0$. A real field includes conjugate modes, continued in the opposite half-disk before taking real components. The other independent radial branch contains $e^{2p/x}$ and fails future regularity.

For $F=\alpha\,\partial_\nu U_\nu|_\ell$ a particularly short exact formula is
$$
 Y=\frac{P}{2p}\int_0^\infty e^{-t}
                \left(1+\frac{xt}{2p}\right)^{-2\ell-2}dt .
$$
Both this expression and its derivatives are finite on either side of the degenerate horizon. With $Y^{(k)}$ denoting the derivative, not the Taylor coefficient, one obtains
$$
 |Y^{(k)}(x)|\le \frac{|P|\,k!\,(2\ell+2)_k}{(2|p|)^{k+1}},\quad
 Y^{(k)}(0)=\frac{P\,(-1)^k k!\,(2\ell+2)_k}{(2p)^{k+1}} .
$$
The bound is attained at zero. For $\alpha\ne0$ the Taylor series has zero radius, and this function has exact Gevrey order two. The analytic remainder has at most exponential Taylor coefficients and cannot cancel the factorial growth. This is a stationary, nonlinear realization of the forced extremal mechanism studied by [Gajic and Warnick](https://arxiv.org/abs/1910.08481). It is a statement at the perturbative order considered. It does not state that an unrestricted real nonlinear spacetime exists.

For comparison, the Taylor derivatives about $x=d$ satisfy the exact recurrence
$$
 \frac{Y^{(k+1)}(d)}{Y^{(k)}(d)}
 =-\frac{(k+1)(k+2\ell+2)}{2[p+(k+\ell+2)d]} .
$$
The ratio of successive Taylor *coefficients* becomes bounded at fixed $d>0$ and is unbounded at $d=0$. In the spinless extremal Reissner–Nordström problem $p=0$ and the displayed Laplace representation does not apply. The forcing then admits an Euler resonance and a logarithm at the horizon. See [Zhang](https://arxiv.org/abs/2612.01349) for the physical charged channels and their normalizations.

## A normalization check via the Borel transform

For $\widehat Y(\zeta)=\sum_{k\ge0}Y^{(k)}(0)\zeta^k/(k!)^2$ the singular part is
$$
 \widehat Y_{\rm sing}(\zeta)=\frac{P}{2p}(1+\zeta/(2p))^{-2\ell-2}.
$$
An analytic addition to the horizon field contributes an entire function. The contour integral of $x^{-1}\exp(-\zeta/x)\widehat Y$ around the pole $-2p$, with positive orientation, equals
$$
  2\pi i\,\beta\,D_\ell^{(N+1)}(x),\qquad
 D_\ell^{(N+1)}(x)=c_D x^{-2\ell-2}e^{2p/x}.
$$
This is the same $\beta$ as at large radius, now computed from the asymptotic Taylor series at the horizon. The pole is off the real Laplace contour. This identity supplies a consistency check and introduces no prescription ambiguity for the real exterior solution.
