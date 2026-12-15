# Charging, amplitudes and clocks

## Fields and signs

The four-dimensional metric convention here is $(-+++)$, with $g_{tt}=-1+2U+\cdots$ and $A_t=-V$. The ingoing radiation and seed scripts use $+---$, so that $U=-\delta g_{vv}/2$. The same $V$ is used in both signatures. The physical electric sources are $U=\tfrac12 g_{ij}X^iX^j,\ V=\tfrac12 e_{ij}X^iX^j$. The leading point coupling is $MU-QV$. Use $g_{ij}=g_0 T_{0ij}$, $e_{ij}=e_0 T_{0ij}$, $T_0=\mathrm{diag}(-1,-1,2)$, and $A_\phi\sim B_0 r^2\sin^2\theta/2$ for an aligned uniform magnetic field.

For $M^2>a^2+Q^2,\ M>0$, put
$$
 b=\sqrt{M^2-Q^2},\qquad d=\sqrt{b^2-a^2},\qquad
 c=M/b,\quad \sigma=Q/b,\qquad
 {\cal B}=\begin{pmatrix}c&\sigma\\\sigma&c\end{pmatrix}.
$$
The neutral seed mass is $b$, its spin length is $a$, and $r_s=r-M+b$ gives the same horizon polynomial $\Delta$ in either background.

For a stationary Killing field $K$, choose $k=K^\flat,\ f=-K^2$,
$$
 d\Phi=i_K(F+i*F),\quad
 d{\cal E}=i_K(dk+i*dk)-2\bar\Phi\,d\Phi,\quad
 \binom{\xi}{\zeta}=\frac{1}{1+{\cal E}}\binom{1-{\cal E}}{2\Phi}.
$$
The normalized charging map sends $(\xi,\zeta)^T$ to ${\cal B}(\xi,\zeta)^T$ while preserving $fg+k\otimes k$. With $D=(1+c+(1-c){\cal E}+2\sigma\Phi)/2,\ C=D\bar D$, the transformed scalars are
$$
 {\cal E}'=\frac{1-c+(1+c){\cal E}-2\sigma\Phi}{2D},\qquad
 \Phi'=\frac{\sigma(1-{\cal E})+2c\Phi}{2D}.
$$
Use an invariant one-form $\beta$ satisfying
$$
 \beta(K)=1-C,\qquad d\beta=2\operatorname{Re}(\bar D\,{\cal Z}),\qquad
 {\cal Z}=\tfrac{1-c}{2}(dk+i*dk)+[\sigma+(c-1)\bar\Phi]\,(F+i*F).
$$
Then $g'=Cg+k\otimes\beta+\beta\otimes k-(f/C)\beta\otimes\beta$. This expression avoids division by $f$. For a background with seed radius $r_s$, $C=(r^2+a^2\cos^2\theta)/(r_s^2+a^2\cos^2\theta)$ and $\beta=(1-C)(dv-a\sin^2\theta\,d\tilde\phi)$. [ingoing.py](ingoing.py) constructs both metrics and electromagnetic two-forms directly and checks the transformations at seven exact rational points, including an inclined ergosurface and future horizons.

## Branch normalization

Normalize each incident potential at $r^\ell$ and each induced potential at $r^{-\ell-1}$ in the same scalar harmonic. For $\ell\ge2$ define $p_\ell=(\ell-1)/(\ell+2)$. With $m$ the signed azimuthal number,
$$
 h_\ell=\frac{4^\ell(\ell+2)!(\ell-2)!(\ell!)^2}{(2\ell+1)!(2\ell)!},
 \quad
 K_{\rm abs}=-iam\,h_\ell\prod_{j=1}^\ell
 \left[d^2+\frac{a^2m^2}{j^2}\right]
 {\cal B}\begin{pmatrix}1&0\\0&-p_\ell\end{pmatrix}{\cal B}^{-1}.
$$
For the positive-spin radiative amplitudes in [Chakraborty et al.](https://arxiv.org/abs/2610.17179), the leading derivative matrix at a branch $r^k$, after removing the common angular normalization, is
$$
 D_k=\begin{pmatrix}\sqrt{(\ell-1)(\ell+2)}&0\\ k-1&3M/Q\end{pmatrix}.
$$
The radiative response is $D_{-\ell-1}K_{\rm abs}D_\ell^{-1}$, up to the choice of length used to nondimensionalize the amplitudes. [response.py](response.py) checks this conversion symbolically. Use the potential basis for the neutral limit. A mass or electric quadrupole $Q_{ij}$ produces $3Q_{ij}n^in^j/(2r^3)$, so its coefficient is one third of the potential coefficient with the common factor $1/2$ removed.

## Frame and magnetic field

In the asymptotic stationary frame the imaginary dipoles are $(-\Omega,B_0)$. The seed gravitational mode has $\Omega_s=2a g_{s0}$, $g_{s0}=c g_0-\sigma e_0$. The separated electric seed quadrupole has uniform field $-a e_{s0}$, where $e_{s0}=-\sigma g_0+c e_0$. One must choose the added magnetic dipole so the total seed field is $B_s=(B_0+\sigma\Omega_s)/c$. Boosting the imaginary dipoles gives
$$
 \Omega=2a(g_0-Qe_0/M)-(Q/M)B_0.
$$
A probe stationary in the nonrotating buffer axes has frequency $-m\Omega$ in this frame. With the linear frequency law and the stationary cancellation, the coefficient multiplying $\log(r/R)$ for a fixed applied branch is
$$
 K_{\log}=4i M m\,\Omega K_{\rm abs}.
$$
For unit leading sources, an extra common phase on growth and decay cancels in $B_{\log}-K_{\rm abs} A_{\log}$. Here $A_{\log},B_{\log}$ denote the two varying branch coefficients. For $|m|<\ell$, the separated mode can contain lower physical multipoles. The formula applies to a separated mode or to the linear response transformed with the complete source and output dictionary. For $|m|=\ell$, no lower multipole is possible.

Holding the horizon area, physical spin and charge fixed does not fix the clock. In the magnetized coordinates of [Gibbons, Mujtaba and Pope](https://arxiv.org/abs/1301.3927), the derivative per unit field at zero magnetic field is
$$
 \partial_{B_0}\Omega_H=-\frac{Q r_+^2}{M(r_+^2+a^2)},\qquad
 \partial_{B_0}\ln\kappa=\frac{aQ}{M}.
$$
Consequently $\kappa\,\partial_{B_0}(\Omega_H/\kappa)=-Q/M$ at fixed angular axes. The charge and spin conversions in [Astorino et al.](https://arxiv.org/abs/1602.08110) and the coordinate rotation in [Gibbons, Pang and Pope](https://arxiv.org/abs/1310.3286) give the same result. The symbolic check in [response.py](response.py) uses the outer-root equation with positive mass and excludes extremality. A global stationary real configuration with nonzero absorptive torque is outside this bilinear calculation.
