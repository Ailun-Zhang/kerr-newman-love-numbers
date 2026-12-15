# Which frame is stationary?

Consider the future-regular ingoing modes of a Kerr seed, followed by the stationary electric charging map. There is an intrinsic distinction between the stationary axes of these modes and prescribed nonrotating axes in the overlap. This calculation determines the rigid part exactly to first order in a finite external field. It allows every spin and charge with $M^2>a^2+Q^2$.

## Definition of the externally prescribed moments

Use signature $(-+++)$ and geometric units. Fix the mass center, the spin vector $\mathbf a$ and stationary time. In the large-radius Cartesian buffer, the leading homogeneous scalar potentials in the gravitational and electromagnetic channels are
$$
 \mathcal G=U-i\tau/2,\qquad \mathcal E_{\rm app}=V+i W,\qquad
 (\delta g_{tt},\delta A_t)=(2U,-V).
$$
Here $\nabla\times\delta\mathbf g_t=\nabla\tau$ and
$\delta F_{ij}=\epsilon_{ijk}\partial_k W$ at leading flat order. The fields are finite sums of regular solid harmonics. We use $\mathcal G$ for the prescribed modes of degree at least two, and $\mathcal E_{\rm app}$ for those of degree at least one. A uniform magnetic field has $W=\mathbf B\cdot\mathbf X$. The scalar constant is irrelevant for the calculation below. A coordinate acceleration and rotation contribute $-(\mathbf A+i\boldsymbol\Omega)\cdot\mathbf X$ to the full incident gravitational potential in the carried axes. For example a rigid rotation gives $\delta g_{ti}=(\boldsymbol\Omega\times\mathbf X)_i$ and hence $\tau=2\boldsymbol\Omega\cdot\mathbf X$.

The convention resolves power-law descendants by their full angular dependence. At power $\varrho^k$, select the harmonic of degree $k$ in asymptotically spherical Cartesian coordinates. Keep all lower applied harmonics produced by a separated mode when converting the basis. Restrict coordinate transformations to the same applied-source convention. Reading the coefficient of $r^k$ on a single ray in a curved solution would also count the descendants of higher harmonics. Even at zero spin a pure magnetic octupole can have terms proportional to $r$ on that ray. This is why the following axis evaluation is made on the *external solid harmonics*.

## A moment formula

Write $q=Q/M$ and take the spatial derivative before evaluating a polynomial at a complex argument. For the horizon-regular stationary family with its induced dipoles,
$$
 \boxed{\displaystyle
 \mathbf A+i\boldsymbol\Omega =
 \left.\boldsymbol\nabla(\mathcal G-q\mathcal E_{\rm app})\right|_{\mathbf X=i\mathbf a}.}
$$
Real and imaginary parts are separated on real fields before taking complex Fourier coefficients. This expression determines the kinematics of the chosen linear data. It agrees with evaluating the permanent multipoles of Kerr–Newman in a weak stationary field. In particular the real potential energy $-M\,{\rm Re}(\mathcal G-q\mathcal E_{\rm app})(i\mathbf a)$ has spin derivative $\boldsymbol\Omega$ at fixed M and Q. Neither a complex orbit nor a worldline inside the hole is involved.

For the equatorially symmetric axisymmetric family $\mathbf A=0$ and only the spin-axis component of $\boldsymbol\Omega$ survives. On the axis write $F(Z)=(\mathcal G-q\mathcal E_{\rm app})(0,0,Z)$. The [horizon result](HORIZON.md) then gives
$$
 \delta\Omega_*=\kappa_K\,\delta(\Omega_H^{\rm nr}/\kappa_H)
 ={\rm Im}\, F'(ia).
$$
For electric amplitudes $g_n,e_n$ on $\varrho^n P_n(\cos\theta)$ and imaginary amplitudes $i h_n,i B_n$ on the same harmonic at odd n, this is
$$
 \delta\Omega_* =
 \sum_{j\ge1} 2j(-1)^{j-1} a^{2j-1}(g_{2j}-q e_{2j})
 +\sum_{j\ge0}(2j+1)(-1)^j a^{2j}(h_{2j+1}-q B_{2j+1}),\qquad h_1=0 .
$$
The quadrupole symbols here have degree subscript 2. In the Letter their subscript 0 denotes azimuth, so the leading terms there are $2a(g_0-qe_0)-qB_0$. The magnetic octupole contributes $-3a^2(h_3-qB_3)$ and the electric hexadecapole $-4a^3(g_4-qe_4)$.

For nonaxisymmetric low azimuthal weights the boxed vector formula supplies a rotation or acceleration required by an incident solution. An independently imposed inertial experiment with transverse rotation generally has spin precession. The result does not promote a single horizon angular velocity to a nonaxisymmetric spacetime. A stationary source with a net force or torque must be supported or followed in a coaccelerating or precessing description.

## Proof

**1. Only the largest spin degree enters each lower applied harmonic.** First work on the neutral seed of mass $b=\sqrt{M^2-Q^2}$. Normalize a linear Hertz mode to unit growing potential of degree L. At radial deficit n the coefficients are polynomials homogeneous of degree n in b and a. This follows directly from the monic radial recurrence, the azimuthal change to ingoing coordinates, and the algebraic reconstruction. At most n copies of the spin vector occur. The covariant counting of the dyads, including the magnetic harmonics, is given in [the reflection calculation](../reflection/README.md). Differentiation or integration of a nonconstant angular harmonic in a rotation-equivariant basis supplies no new direction. To change rank L to $L-n$ requires at least n spin vectors. Every term containing an explicit b is therefore excluded *from this projection*. One may calculate the entire triangular dictionary of applied moments by taking the mass-independent coefficient at fixed a. This formal operation consists of evaluating a polynomial at b=0, without taking any physical black hole through extremality.

**2. A double zero and two transverse derivatives.** Set $u=ia$, $y=\cos\theta$, $S=1-y^2$. At this coefficient the spatial coordinates are ordinary oblate coordinates on flat space, with
$$
 X_\pm=X^1\pm iX^2=(r\pm u)\sqrt S\,e^{\pm i\tilde\phi},
 \qquad Z=X^3=r y,\qquad \varrho^2=r^2-u^2 S .
$$
At zero background mass the scalar perturbations are flat harmonic functions. Use the positive chiral graviton and the unbarred Ernst potential $\xi$. Its partner gives the conjugate relation. With $H=P_L^{|m|}(y)$ up to a constant, $\lambda=L(L+1)$, set
$$
 A=S H'+mH,\qquad G=2(y+m)A-\lambda S H,\qquad w=r+uy .
$$
For a monic radial Hertz polynomial U the unit chiral $\xi$ perturbation after removing $e^{im\tilde\phi}$ is
$$
 \frac{\lambda(\lambda-2)H U-2u(\lambda-2)A(U'-U/w)
        +u^2 G(U''-2U'/w)}
      {\lambda(\lambda-2)w^2}.
$$
This follows by contracting the dyads with the time generator and using the chiral Ernst gradient from [the explicit gauge check](../reflection/gauge.py). The primes on U are r derivatives. The harmonics and radial functions are normalized independently. In the axis formula the undetermined normalization of H cancels.

For spin magnitude $s=2,1$ the neutral mass-independent polynomials for $|m|\le1$ are
$$
 U_s=(r-u)^{s-m}(r+u)^{s+m}\Pi_{L-s}(r),\qquad
 \Pi_{L-s}\ \text{monic and proportional to }P_{L-s}^{(s-m,s+m)}(r/u) .
$$
The radial equation becomes the Jacobi equation after extracting the two factors. Use the polynomial limit at $u=0$. For $m=0$ both A and G vanish on the north axis. Thus the gravitational axis potential is proportional to $U_2/(r+u)^2=(r-u)^2\Pi_{L-2}$, which has zero derivative at $r=u$.

For $m=\pm1$, $A/H\to m-1$ and $G/H\to0$ at the north pole. Divide by $X_\pm$ and take the north-axis limit. Up to the normalization of the angular gradient, the two transverse derivatives are the polynomials
$$
 \frac{U_2}{(r+u)^3}\quad(m=1),\qquad
 \frac{U_2+(4u/\lambda)(U_2'-U_2/(r+u))}
      {(r+u)^2(r-u)}\quad(m=-1).
$$
The first is $(r-u)\Pi_{L-2}$. In the second, the possible pole at $-u$ cancels by
$4u\Pi'_{L-2}(-u)=-(\lambda-6)\Pi_{L-2}(-u)$ from the Jacobi equation. The remaining polynomial is divisible by $r-u$. These axis values determine the regular solid harmonic coefficients because each degree gives a different power on the axis or in its transverse derivative. Higher absolute weights have zero value and gradient there by axial weight. Therefore the full gravitational seed has vanishing external gradient at $i\mathbf a$. For the neutral Maxwell sector the analogous axis value has only a simple zero, $U_1/(r+u)=(r-u)\Pi_{L-1}$. It permits arbitrary electromagnetic dipoles. The leading diagonal entries of the two dictionaries are nonzero, so one can match any finite set of the higher applied data by downward substitution.

**3. Charge and physical axes.** The stationary boost on normalized Ernst potentials has inverse first row $(M,-Q)/b$. The applied harmonic dictionary transforms by the same row. After including the rigid gravitational dipoles, the vanishing seed gradient says that $\boldsymbol\nabla(\mathcal G-q\mathcal E_{\rm app})-(\mathbf A+i\boldsymbol\Omega)$ vanishes at $i\mathbf a$. This proves the formula. The global period and charge restrictions for the real aligned field are those of [the horizon argument](HORIZON.md).

## Checks

In Wolfram Language evaluate **Get["gradient.wl"]** from this folder. The script verifies the dyadic contraction, 87 radial equations, 180 polynomial and zero conditions for the axis derivatives, 16 Maxwell axis values and the normalization of an electric quadrupole and octupole. Its final entry is True. The [direct four-dimensional calculation](../exterior/README.md) also tests the predicted shifts with independently specified solid harmonics.
