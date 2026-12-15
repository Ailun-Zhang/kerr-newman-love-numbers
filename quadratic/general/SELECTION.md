# From a stationary three-mode identity to a physical selection rule

The [angular identity](PROOF.md) applies to the raw stationary on-shell modes. The additional conditions below identify when the absence of their resonance gives a statement about a physical applied tide. They matter in particular for nonaxisymmetric fields in a fixed spin frame.

## What the two tests measure

Take two incident fields of degrees $\ell_1,\ell_2$, and a test field of degree $\ell_3$ and opposite output azimuth. The large-radius coefficient $[r^{-1}]$ of their integrated vertex is the radial adjoint pairing. When the applied branch is log-free, this pairing with the horizon-regular polynomial test measures the forced decay logarithm, up to the nonzero indicial difference $2\ell_3+1$. The explicit primitives therefore rule out an additional stationary decay logarithm. They do not set a finite response to zero.

For the growth test in a common reflection basis, let $x=r-b$, where $b$ is the neutral seed mass. The simultaneous reflection $x\mapsto-x,\ \boldsymbol n\mapsto-\boldsymbol n$, accompanied by $(\xi,\zeta)\mapsto-(\xi,\zeta)$, preserves the stationary Kerr background. In the quotient equations a purely applied branch is odd under this operation, while a purely decaying branch is even. Two applied fields and the decaying test have even combined parity, excluding the $x^{-1}$ term. This argument requires a consistent gauge and normalization of the applied branch.

There is also a useful angular check on contaminants. A decay on leg 1, a growth on leg 2 and a decaying test would need inverse-radius grade
$$
 j=\ell_2-\ell_1-\ell_3-1
$$
to affect the growth residue. This follows from the powers $-\ell_1-1,\ell_2,-\ell_3-1$, two derivatives and the volume measure. If $j<0$ the product is already too small. Otherwise angular momentum addition requires rank at least $\ell_2-\ell_1-\ell_3=j+1$. A covariant homogeneous expansion with at most one extra spin vector per inverse-radius order supplies rank at most $j$. Hence this term is absent in that expansion. The argument with legs interchanged is identical. Two incoming decays are too small. A changed definition of the applied frame must be treated separately.

## Nonaxisymmetric inputs

In an axially symmetric background the complex mixed response obeys
$$
 m_{\rm out}=m_1+m_2,\qquad
 (-1)^{\ell_1+\ell_2+\ell_{\rm out}+b_1+b_2+b_{\rm out}}=1 ,
$$
where $b_i=0$ for electric parity and $b_i=1$ for magnetic parity. The second rule uses inversion symmetry and the axial character of spin. Neither rule imposes a spin-independent triangle bound on the complete rotating problem.

A sufficient condition for a clean stationary interpretation is
$$
 \lvert m_1\rvert,\ \lvert m_2\rvert,\ \lvert m_1+m_2\rvert\ \ge2 .
$$
No leg then carries a clock or charge monopole, a center-of-mass displacement, a uniform field, acceleration or spin tilt. Stationary reconstruction cannot introduce a hidden physical mode: a scalar primitive of a closed Fourier component is obtained by contraction with $\partial_\phi/(im)$, and a Cartesian vector or antisymmetric pair has spin weights only $0,\pm1$. None of the corresponding angular inversions divides by zero for these azimuths. The statement is about smoothly prescribed stationary data, with lower applied harmonics and permanent moments fixed in the same convention.

A simple example is $m=2$ with $m=4$. A real pair contains both signs and the mixed outputs have $\lvert m\rvert=2,6$. For two real legs in general, both $\lvert m_1+m_2\rvert$ and $\lvert m_1-m_2\rvert$ must satisfy the condition. In contrast, $2+2\to4$ is clean only as a complex polarization of the mixed term. Its conjugate product can have $m=0$.

The stationary Einstein–Maxwell boost is linear on the two complex Ernst potentials in a common quotient geometry. At second order the algebraic field conversion also contains products of lower fields. In a fixed log-free stationary basis those products cannot create a logarithm. The above protected projections therefore extend to the charged experiment. For nonsectoral harmonics a linear change of physical source basis may include lower degrees. The complete basis change must be applied to both source and readout. See the [frame and charge conventions](../charging/CONVENTIONS.md).

## Low azimuths

- **Azimuth zero.** An aligned anchor can induce an angular drift $\Omega$. A stationary inertial probe has frequency $-m\Omega$ in the rotating frame. This is the origin of the response $4iMm\,\Omega K_{\rm abs}$ in the [axisymmetric-anchor experiment](../README.md). A real absorbing conjugate pair instead requires angular momentum balance.
- **Absolute azimuth one.** An odd-parity perturbation can carry a polar acceleration or electric dipole. An even-parity perturbation can carry an axial tilt or uniform magnetic field. A transverse rigid rotation is not a Kerr isometry. Removing one can induce spin precession. Force balance, torque balance and an origin and spin prescription are needed before interpreting the stationary residue as an inertial measurement.
- **A balanced example.** In the electric quadrupole convention the transverse drift is $a(g-qe)\cdot\hat s-q\boldsymbol B$, with $q=Q/M$. The $m=\pm1$ choice $g_1=q e_1$, with the applied uniform field zero, has a pure Maxwell neutral seed and no first-order drift. A sectoral $m=\pm3$ probe has mixed outputs of absolute azimuth two and four. This provides a stationary test after subtracting any homogeneous change of spin orientation. It does not remove the need to examine self-products separately.

The dipole in the raw Maxwell identity is a regular radiative solution, independent of these conditions on the physical source. No claim about an unsupported binary, a permanent global equilibrium, or a finite worldline coefficient follows from the angular cancellation alone.
