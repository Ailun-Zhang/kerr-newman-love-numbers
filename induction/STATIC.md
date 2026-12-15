# Polynomial induction at zero spin

This proves the [first-log statement](README.md) directly for a nonrotating seed. The two rotating radial poles coalesce at every latitude in this limit. A lower cancellation can hold only at zero spin, so continuation from a family with the same cancellations would be an extra hypothesis. Both gravitational polarizations and both Maxwell polarizations are allowed.

## Variables

Use signature $-+++$, seed mass $b=1$, $x=r-1$, $w=x^2-1$, $f_0=(x-1)/(x+1)$ and $u_0=\frac12\log f_0$, so $u_0'=1/w$. Write
$$
 g=-f(dt_{\rm K}+\omega)^2+f^{-1}\gamma,\qquad f=e^{2u},\qquad
 \tau=d\chi+2\operatorname{Im}(\bar\Phi\,d\Phi).
$$
Here $\Phi$ is the complex electromagnetic potential and $\chi$ is the twist potential. Real and imaginary components are taken before polarization. With target metric $du^2+f^{-2}\tau^2/4-f^{-1}|d\Phi|^2$ the [stationary equations](../flow/HIERARCHY.md) read
$$
 \begin{aligned}
 {\cal E}_{ij}&=R_{ij}-2u_i u_j-\tfrac12 f^{-2}\tau_i\tau_j
                 +2f^{-1}\operatorname{Re}(\bar\Phi_i\Phi_j)=0,\\
 {\cal U}_0&=\Delta_\gamma u+\tfrac12 f^{-2}|\tau|^2
                                -f^{-1}|d\Phi|^2=0,\\
 0&=\nabla\cdot(f^{-2}\tau),\\
 0&=\nabla\cdot(f^{-1}d\Phi)-i f^{-2}\tau\cdot d\Phi .
 \end{aligned}
$$
The last expression uses the twist equation. Use the round sphere metric $q$, derivative $D$, and gauge
$$
 \begin{aligned}
 \gamma&=N^2 dx^2+w t\,q_{AB}(dn^A+s^A dx)(dn^B+s^B dx),\\
 N^2&=1+w h,\qquad t=1+K,\qquad s^A=wV^A,\qquad D_AV^A=0,\\
 u&=u_0+wp,\qquad \Phi=(x-1)E,\qquad \chi=(x-1)^2 C .
 \end{aligned}
$$
At infinity these are definitions after eliminating the angular tracefree metric and polar shift. We will obtain polynomials in $x$ for $h,K,V,p,E,C$ through each log-free order. All inverse factors and exponentials of perturbations are expanded at the chosen finite amplitude order.

For a one-form $B$, set $B_n=(B_x-s^A B_A)/N$. The radial and angular flux densities divided by $\sqrt q$ are $wtB_n$ and $Nq^{AB}B_B-wt s^A B_n$. The factors in the potentials imply
$$
 \Phi_n=O(1),\quad \Phi_A=(x-1)D_A E,\qquad
 (x-1)\mid\tau_n,\quad (x-1)^2\mid\tau_A .
$$
Thus the Maxwell radial and angular fluxes have respective factors $(x+1)^2,x+1$. The densitized twist coupling in its equation also contains $x+1$. The two twist fluxes contain $(x+1)^3,(x+1)^2$. After differentiation divide the densitized equations by $x+1$ and $(x+1)^2$, respectively. The remaining sources are polynomial. At degree $\ell$, write $\lambda=\ell(\ell+1)$ and
$$
 {\cal D}_j=w\partial_x^2+2(j+1)x\partial_x+j(j+1)-\lambda .
$$
The linear operators on $E,C$ are $\mathcal D_1,\mathcal D_2$. Neither has a linear coupling to the metric on this seed.

## The nonlinear endpoint identity

Let $\sigma_{AB}=wtq_{AB}$ and write the second fundamental form of an angular slice as
$$
 B_{AB}=\frac{(\partial_x-\mathcal L_s)\sigma_{AB}}{2N},\qquad
 B^A{}_B=\Theta\delta^A{}_B+P^A{}_B,\qquad P^A{}_A=0 .
$$
The trace and tracefree terms obey
$$
 \Theta=\frac{x}{Nw}+\frac{(\partial_x-s^A D_A)\log t}{2N},\quad
 P^A{}_B=O(w),\quad
 (\Theta-x/w)|_{\pm1}=-xh/2+(\log t)'/2 .
$$
Here $O(w)$ denotes divisibility at both endpoints. The angular Ricci tensor is polynomial with tracefree part divisible by $w$. Indeed,
$$
 R_{AB}={}^{(\sigma)}R_{AB}
 -\frac{(\partial_x-\mathcal L_s)B_{AB}}N
 +2 B_{AC}P^C{}_B-\frac{{}^{(\sigma)}D_A{}^{(\sigma)}D_B N}{N}.
$$
The intrinsic two-dimensional Ricci tensor is conformal to $q_{AB}$. The extrinsic form is regular with tracefree part $O(w^2)$. Its normal derivative has tracefree part $O(w)$, including the shift term. The angular lapse Hessian and all angular matter products are $O(w)$.

For the mixed equation use $R_{nA}={}^{(\sigma)}D_B P^B{}_A-D_A\Theta$. At either endpoint the twist product vanishes, $w u_n\to1$ and the electromagnetic term is $(x+1)D_A|E|^2$. This yields
$$
 {\cal E}_{nA}\big|_{\pm1}
 =D_A\left[\frac{xh}2-\frac{(\log t)'}2-2p+(x+1)|E|^2\right]_{\pm1}.
$$
In particular the axial part vanishes there. For the normalized scalar residual $\mathcal U=Nw\mathcal U_0$ the radial flux before differentiation is $tZ/N$ with $Z=1+w(\partial_x-s^A D_A)(wp)$. At the endpoints $Z=1,\ Z'=4p$. The angular flux and twist norm vanish. The remaining terms give
$$
 {\cal U}|_{\pm1}=(\log t)'-xh+4p-(x+1)^2|E|^2,\qquad
 \boxed{\ (D_A{\cal U}+2{\cal E}_{nA})|_{\pm1}=0.\ }
$$
The final equality uses $(x+1)^2=2(x+1)$ at $x=\pm1$. These endpoint relations hold with the unknowns at the new order set to zero. They therefore constrain the inhomogeneous sources themselves.

## Solving the new order

Take a mode $Y$ with $|m|\ge2$, put $X_A=\epsilon_A{}^BD_BY$, and use $Y_{AB}=D_AD_BY+\lambda q_{AB}Y/2$. With the new fields set to zero, denote the mixed residual by $u_1 D_A Y+v_1 X_A$, the longitudinal residual by $U_1Y$, and the angular trace and polar tracefree coefficients by $T_1,F_1$ in the $Y,Y_{AB}$ basis. Thus
$$
 w\mid F_1,\qquad w\mid v_1,\qquad w\mid(U_1+2u_1).
$$
The last implication uses that the harmonic is nonconstant.

At the new order write $H=wh$ and $s_A=s_{\rm ax}X_A$, lowering the index with $q$. The polar tracefree and axial mixed equations give $H=2F_1$ and $s_{\rm ax}=-2v_1/(\lambda-2)$. Hence $h,V$ are polynomial. The remaining polar equations give
$$
 \begin{aligned}
 K'&=xh-4p+2u_1,\\
 (w(wp)')'-\lambda wp+K'-H'/2+U_1&=0,\\
 (\lambda-2)K&=wK''+4xK'-(2+\lambda/2)H-xH'-T_1 .
 \end{aligned}
$$
Eliminate $K'$ from the second equation to obtain
$$
 {\cal D}_2 p=h'/2-(U_1+2u_1)/w .
$$
The right side is polynomial. The last equation recovers $K$ from the mixed equation and its derivative.

To check the unused equations, compare with a formal solution of the full [indicial system](../flow/HIERARCHY.md) at infinity in the same angular gauge, allowing logarithms. The difference solves the selected homogeneous equations. In this difference $H=s_{\rm ax}=0$,
$$
 {\cal D}_2 p={\cal D}_2 C={\cal D}_1 E=0,\qquad
 K'=-4p,\qquad (\lambda-2)K=-4(4xp+w p').
$$
Differentiating the expression for $K$ reproduces $K'$ by $\mathcal D_2p=0$. The radial Einstein residual $-K''-2xK'/w-4(wp)'/w$ vanishes. The axial tracefree equation is zero and the seed has no linear stress from $C,E$. Thus every such homogeneous difference solves the full system. The same holds for the constructed particular.

The diagonal of $\mathcal D_j$ on $x^k$ is $(k+j-\ell)(k+j+\ell+1)$. Only $k=\ell-j$ is a nonnegative root. If the applied log vanishes, polynomial inversion succeeds, with one free regular homogeneous polynomial to match the applied amplitude. The linear polynomials are monic derivatives of Legendre polynomials. This starts and closes the induction.

These fields reconstruct regular future solutions. In $v=t_{\rm K}+\int dx/f_0$ the potentially singular radial metric term becomes $f_0^{-1}[(1+wh)e^{-2wp}-e^{2wp}]$, which is regular at $x=1$. Also $w/f=(x+1)^2e^{-2wp}$. The curvature $d\omega=-f^{-2}*_\gamma\tau$ is regular because $\tau_A$ and $w\tau_n$ vanish quadratically there. The Maxwell reconstruction uses the analogous single factors in $\Phi_A,w\Phi_n$. At nonzero azimuth the stationary primitives follow by contraction with $\partial_\phi/(im)$. The second homogeneous radial branch is singular at the future horizon.

At the first obstruction the regular degree derivative supplies a particular solution of each $\mathcal D_j$ equation. Its log multiplies the regular polynomial. Restoring $wp,(x-1)^2 C,(x-1)E$ gives the same leading conversion on both Frobenius powers. Thus $\beta=0$ and the [finite resonant contribution](../work/WORK.md), with dimensions restored, is $h_{\ell j} b^{2\ell+1}\alpha$ in the corresponding seed potential. No regularity condition on a physical interior at $x=-1$ has been assumed.

## Verification

Evaluate **Get["induction/static.wl"]** from the repository root in Wolfram Language. The expected result is **{10, 18, True}**. The first ten residuals test the coordinate Ricci variation for arbitrary radial functions, the three scalar reductions and the homogeneous $K$ relation. The second group is an independent nonlinear coordinate example. The script uses both electromagnetic components, a nonzero shift and twist, and a nonconstant angular metric. It differentiates before selecting the angular point, cancels rational factors, and tests both endpoints. These 18 scalar residuals and the finiteness of the angular Ricci tensor check the endpoint formulas on that example. The general result follows from the slice identities above.
