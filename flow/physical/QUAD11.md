# A real quadrupole on Kerr

This test reads the mixed cubic $22$ logarithm with a real, equatorially symmetric gravitational quadrupole held fixed in the carried axes. It includes the secular variation of spin from the $22$ and $2,-2$ pair. The response is local to the matching region. The label 11PN comes from counting four factors of a Newtonian mass quadrupole tide relative to the Newtonian interaction energy. Converting this logarithmic response into a binary phase requires an additional calculation.

## Reproduction

From the repository root run

~~~sh
python -B flow/physical/quad11.py
python -B flow/physical/quad11.py --full
~~~

The second command adds changes to the envelope, radial angle and angular velocity. Add **--verbose** to inspect every radial grade. The tensor normalization and the change of control variable below have separate exact tests in Wolfram Language.

~~~wolfram
Get["flow/physical/quad_tensor.wl"]
~~~

The returned association contains nine checks and "Pass" is true.

## The two monomials and their normalization

The real applied mass potential has quadrupole coefficients $G_{20}$, $G_{22}$ and $G_{2,-2}=\bar G_{22}$ in the monic basis. Two products reach azimuth two at third order. They are $G_{22}^2G_{2,-2}$ and $G_{20}^2G_{22}$. Let $A$ be the repeated input in either term and $B$ the other input.

[quad11.py](quad11.py) replaces the labelled convolution of the four-dimensional solver by ordinary multiplication modulo $(A^3,B^2)$. The coefficient of $A^2B$ has no factorial. In particular, the axial metric returned by [shoom.py](shoom.py) uses labelled second derivatives, so the term at $A^2$ needs a factor $1/2$. In the self-coupling experiment $AB$ changes the Kerr spin. Multiplying this variation by the $A$ field gives **one** copy of the spin derivative of the $22$ field. Two copies would fail the derivative of the linearized Einstein equation. The program tests both multiplicities against the ten Ricci components.

Take $M=1$ in the code, $u=i\chi$, $z=1/r$, $w=i\phi$. The [zero-azimuth tests](ZERO.md) determine the rate $-512u(1-3u^2)/45$ per unit $G_{22}G_{2,-2}$. The metric contains this rate times
$$
 AB\,\tau\,\partial_u g_{\rm Kerr}+A^2 B\,\tau\,\partial_u h_{22}^{\rm F},
 \qquad \tau=t+2\ln(r/R).
$$
The linear incident field $h_{22}^{\rm F}$ has unit mass amplitude. The physical charge is zero. In the polynomial algebra the otherwise unused charge coordinate stores $\tau$. The operation on a component $r^k f(z,\tau)$ is
$$
 r^{1-k}\partial_t(r^k f)=z^{-1}\partial_\tau f,\qquad
 r^{1-k}\partial_r(r^k f)=(k-z\partial_z+2\partial_\tau)f.
$$
These derivatives enter the full connection and Ricci tensor. Retaining one additional grade before the time derivative suffices because the dependence on $\tau$ is linear at the orders measured. The code checks all Ricci rows through relative grade nine. This reaches $r^{-3}$ for the physical quadrupole. It solves at both radial roots without imposing the linear transfer law. The prescribed spin variation is removed on the entire probe before the remaining independent decay is read.

## A positive ratio for fixed external amplitudes

The two real growth coefficients per monomial, in units of $M^4$, are $-512\chi^2/9$ for the self-coupling and $-512\chi^2/81$ for the aligned pair. The independent decay logarithm odd in spin in each case equals the real growth coefficient times $-2K_{22}$, where
$$
 K_{22}=-\frac{16i}{15} M^5\chi(1+3\chi^2).
$$
These statements use real unit amplitudes before summing the harmonics. For a complex $G_{22}$ take the real part of the growth in the phase of $G_{22}$.

For a trace-free tidal Hessian $E_{ij}=\partial_i\partial_j U$ with spin direction $\mathbf s=\hat{\mathbf z}$ as an eigenvector, put $E_{ss}=\mathbf s\cdot E\mathbf s$. In Cartesian axes
$$
 G_{20}=\frac34 E_{ss},\qquad
 G_{22}=\frac{E_{xx}-E_{yy}-2iE_{xy}}8,\qquad
 |G_{22}|^2+\frac{G_{20}^2}{9}=\frac{2\,{\rm tr}(E^2)+E_{ss}^2}{64}.
$$
This follows by taking the Hessian of the applied solid polynomials. Thus the odd part of the calibrated cubic decay logarithm is
$$
 \boxed{\displaystyle
 \beta^{(3),\rm odd}_{*,22}=
 \frac{16}{9}\chi^2 M^4\,[2\,{\rm tr}(E^2)+E_{ss}^2]\,K_{22}G_{22}.}
$$
Where the linear moment $K_{22}G_{22}$ is nonzero the ratio is strictly positive. The product formula continues to zero spin and to axisymmetric data. The selected spin direction is essential. A general inclined quadrupole would also excite $|m|=1$ modes.

For $U=\mathcal E(3X^2-|\mathbf X|^2)/2$ one has $G_{22}=3\mathcal E/8$, $G_{20}=-3\mathcal E/4$ and $\delta\Omega_*=-a\mathcal E$. The real growth and odd decay become
$$
 \Re\alpha_{22}^{(3)}=-\frac{13}{3}M^4\mathcal E^3\chi^2,\qquad
 \beta_{*,22}^{(3),\rm odd}=-\frac{416i}{45}M^9\mathcal E^3\chi^3(1+3\chi^2).
$$

## What changes this measurement?

A logarithmic azimuthal relabeling with coefficient $\lambda$ changes the growth by $2\lambda$ per monomial. A rigid rotation $\lambda_{\rm rot}=i\delta\Omega$ at the pair level changes the decay by $-8\lambda_{\rm rot}K_{22}$ in code units. For real rotations these changes are imaginary in growth and real in decay. Neither changes the displayed ratio.

By contrast, if the external amplitude acquires a prescribed slow drift at cubic order, the independent log acquires $4M K_{22}\dot G_{22}$. The program inserts a unit drift and accounts for the extra $2\ln(r/R)$ in $\tau$ when reading the growth. This gives a concrete limit on reinterpreting the fixed-field result. For example, hold $(1+3\chi^2)^{-65/108}\mathcal E$ fixed instead of $\mathcal E$. With the equatorial spin loss $\dot\chi=-(8/5)M^3\chi(1+3\chi^2)\mathcal E^2$, the physical amplitude then changes. Its additional logarithm exactly cancels the equatorial odd result. This constructed control prescribes a different source history. A change of units at unchanged physical tide leaves the original prediction intact.
