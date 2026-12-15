# A finite Love coefficient from one future-regular solution

Consider the stationary first logarithm of a gravitational or electromagnetic tide on a Kerr seed. Use $d=\sqrt{M^2-Q^2-a^2}>0$, $p=iam\ne0$, $z=p/d$, $\theta=\pi ma/d$, $\Delta=x^2-d^2$, and real $M,Q,a$. Here $x=r_{\rm KN}-M=r_{\rm seed}-\sqrt{M^2-Q^2}$. For each seed polarization $j=2,1$ and $\ell\ge j$ let $U$ be the monic future polynomial, $D$ the monic pure decay, and $F$ the **full** forced projection of spin weight $-j$ at the order under study. The linearized curvature or Maxwell projector acts on the metric or potential at that order. Lower-order terms are moved to the source. The larger problem determines the coefficient $\alpha$ of the applied logarithm.

The statement uses a real continuation at fixed ingoing time and angle. In each open real interval use
$$
 I_*(x)=\frac1{2d}\log\left|\frac{x-d}{x+d}\right|,\quad
 {\cal W}(x)=-\frac{\Delta^{j+1} e^{2pI_*}}{2\ell+1}
         (UF'-U'F).
$$
This fixes the sign also in the interior, where $\Delta$ is **negative**. In the exterior $\mathcal W[U]=0$ and $\mathcal W[D]=1$. The two readouts are
$$
 \beta=[x^0\log(x/R)]\,{\cal W}(x),\qquad
 H=\lim_{x\downarrow -d}{\cal W}(x).
$$
In the second limit $-d<x<d$. No independent decay or free tide needs to be fitted. For the log of a field $\alpha U+\beta D$, differentiating the logarithm produces only ordinary powers. For the inner limit a smooth term gives zero, whereas the reflected power $(x+d)^{-j+z}$ gives a constant. The power is in the specified rescaled ingoing projection, with a fixed choice of the inner branch.

The result, per real unit input kernel, is
$$
 \boxed{\displaystyle
       \beta=\frac{i}{\pi}\sinh\theta\,H,\qquad
       k_{\rm res}=\frac12\cosh\theta\,H .}
$$
The physical columns follow by the **same** output boost for $H,\beta,k_{\rm res}$, because $\theta$ does not depend on $j$. In charged variables the resulting $H$ is a combination of normalized inner amplitudes. Vanishing of one component need not mean absence of reflection in both seed fields. At zero charge, each reversal in the Kerr examples removes the reflected branch of that particular separated mode. Other harmonics can still carry it. For nonzero charge the continuation acts on the four-dimensional fields with the regular lift. The normalized Ernst coordinates themselves have a pole at the equator at $x=0$. The two seed readouts transformed by a constant matrix are a convenient charged basis. At the inner root the actual metric and Maxwell projections in a charged tetrad generally mix angular degrees.

## Proof

Write $\mathcal L=\Delta\partial_x^2+2[(j+1)x+p]\partial_x-(\ell-j)(\ell+j+1)$ and $\mathcal L F=\mathcal S$. The nonlinear input from the radial pole argument in the Supplemental Material is the splitting
$$
 \mathcal S=\mathcal L V+(2\ell+1)\alpha U.
$$
Here $V$ is a polynomial plus the angular projection of a proper rational function with poles at $x=-\sqrt{M^2-Q^2}\pm ia\cos\vartheta$. In particular it is regular on the real closed interval $[-d,d]$ for a spinning hole. The homogeneous future freedom is a multiple of $U$. Both this freedom and $V$ drop out of the two readouts, for different reasons. A Laurent series has no log at infinity. A smooth function makes no contribution at either root since the magnitude of the phase in the definition of $\mathcal W$ is one. The same statements apply to any lower-order gauge or field correction regular at the two roots and free of logs at infinity. The extreme projection is invariant under a pure current-order gauge of the Kerr seed. Singular changes of the interior frame are outside this comparison.

The Wronskian identity gives
$$
 {\cal W}'=-\frac{\Delta^j e^{2pI_*}U\mathcal S}{2\ell+1},\qquad
 H=\alpha\int_{-d}^d\Delta^j e^{2pI_*}U^2\,dx .
$$
The endpoint at $d$ vanishes by future regularity. The square is bilinear, with **no conjugation**. Put $n=\ell-j$. Then
$$
 U=\frac{(2d)^n n!(\ell+j)!}{(2\ell)!}P_n^{(j+z,j-z)}(x/d).
$$
The weight has endpoint real parts equal to $j$. The Jacobi norm by continuation of the Rodrigues integral gives
$$
 H=(-1)^j\alpha (2d)^{2\ell+1}\,
 \frac{n!(\ell+j)!}{(2\ell)!(2\ell+1)!}
 \Gamma(\ell+1+z)\Gamma(\ell+1-z)
 =2\alpha B_{\ell j}\frac{\theta}{\sinh\theta},
$$
where $B_{\ell j}=h_{\ell j}d^{2\ell+1}\prod_{k=1}^{\ell}(1-z^2/k^2)$ and $h_{\ell j}$ is defined in [the Love formula](../../flow/LOVE.md). This proves both identities by the independent radial tests $\beta=-2K_j\alpha$, $K_j=-zB_{\ell j}$, and the even generic-degree connection $k_{\rm res}=\alpha B_{\ell j}\theta\coth\theta$.

There is also a short contour proof for the logarithm. Remove the derivative $\mathcal W[V]'$ whose Laurent residue at infinity vanishes. For the remainder take the phase with unit exterior normalization, analytic off $[-d,d]$. Its limiting values on the upper and lower sides of the cut differ from the real-interval value by factors $e^{-\theta}$ and $e^\theta$. The positive contour runs from $d$ to $-d$ on the upper side and in reverse on the lower side. Its integral is therefore
$$
 2\pi i\,\beta=(e^{-\theta}-e^\theta)H .
$$
The sum of the two same-direction integrals divided by four gives $k_{\rm res}$. Only the proof uses the two complex paths. The solution is selected at the future event horizon alone.

## Meaning and boundaries

Both readouts contain one piece of information about the specified perturbation. The absolute-value prescription in $I_*$ fixes the interior phase. The real-interval problem does not choose a finite counterterm. In particular the inner one is independent of the assigned finite coefficient of a local operator. Its relation to a finite Love number uses the specific unit-power radial connection of [the work note](../../work/WORK.md). Finite local terms can change a total assigned moment while preserving the full field. The exterior log could also be shared by an object with exactly the same exterior and lower-response data. The identities do not establish a unique local Wilson coefficient, a detector measurement of an inner horizon, a flux probability, or a prediction for time-dependent Cauchy-horizon stability.

The related linear problems include [zero-frequency Kerr transmission](https://arxiv.org/html/2201.12295v2#S6.SS2.SSS3) and [exchange of two normalized linear horizon solutions](https://arxiv.org/html/2611.05054v1#Sx7). Here the reflected term belongs to one inhomogeneous nonlinear solution. At $ma=0$ or $d=0$ the basis changes. Use the continuous exterior formula or the [extremal calculation](README.md) instead of inserting these values into the inner definition.

## Independent tests

Run **python -B horizon/extreme/transfer.py**. The numerical tests use 106 to 216 decimal digits, with additional guard digits in the order derivative. They integrate a forced field between the two roots, differentiate a Gauss function near the inner horizon, evaluate an exterior contour around all the singularities and compute a finite difference of the generic-degree connection. A nontrivial rational particular solution and a free homogeneous term are included in the endpoint test. There are 21 relative comparisons with threshold $10^{-51}$. These tests check the radial mechanism independently of the nonlinear source calculation. The latter is checked in [flow](../../flow/README.md) and [four_dimensions](../../four_dimensions/README.md).

In Wolfram Language evaluate **Get["horizon/extreme/transfer.wl"]**. The expected result includes 85 exact checks for degrees $j$ to 9, the arbitrary-function Wronskian identity and three path-factor identities. The gamma products are compared after common factors have been removed.
