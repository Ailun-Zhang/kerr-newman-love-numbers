# The three simultaneous cancellations

Prescribe a mass and an electric octupole with the same $(\ell,m)=(3,1)$ angular shape. The incident solid harmonic is $(X+iY)(Z^2-\varrho^2/5)$. Read the $(3,3)$ mass and electric moments of the cubic field. The program reports the growing logarithm, the independent decaying logarithm, the in-phase resonant Love coefficient and the normalized inner amplitude. They vanish together at each of the three pure-octupole solutions in the Supplement for any fixed $|Q|<M$. The statement takes a nonzero positive spin, and the fields are polarized before adding the complex conjugate.

## Use

Run from the root of the repository. The first command finds all three input ratios and spins at a given charge. The other commands evaluate the moments in the conventions of the Supplemental Material.

~~~sh
python flow/octupole/octupole.py --charge 1/5
python flow/octupole/octupole.py --charge 0 --spin 3/5
python flow/octupole/octupole.py --charge 1/3 --spin 1/2 --mass 4/5 --electric 1 --phase 0.2
~~~

The numerical code uses mpmath. The optional relative phase is in radians and multiplies the electric amplitude by a complex phase. The two Fourier amplitudes are coefficients of the positive harmonic. To use a cosine, split its amplitude equally between positive and negative harmonics. For a general complex input we first take the even part of the radial connection on each real kernel and then contract the inputs. Taking the real part of the final complex Fourier amplitude would discard its azimuthal phase.

When $g=0$ there are two cases with $q\ge0$ at which both columns vanish. At $q=0$ the mass column vanishes by charge parity and the electric zero has $\chi=0.51256889436638686\ldots$. The other point has
$$
 q=0.20849765533093978\ldots,\qquad
 \chi=0.63265490318664775\ldots,\qquad
 s=\frac{\chi}{\sqrt{1-q^2}}=0.64687127954721854\ldots .
$$
At this charged point the full two-component first log of the separated $(3,3)$ mode is absent. Other harmonics and ordinary finite terms may remain. A finite contact cannot produce a logarithm. The normalized inner amplitude is defined in [the seed projections](../../horizon/extreme/TRANSFER.md).

## Fields and normalization

Use $b=\sqrt{M^2-Q^2}$, $q=Q/M$ and $z=(a/b)^2$. With prescribed octupole amplitudes $g,e$, the two seed amplitudes are $A=(M g-Qe)/b$ and $B=(M e-Qg)/b$. The gravitational seed tide includes the acceleration dipole $4a^2 A/5$. To leave the physical electric dipole zero one must include an additional seed electric dipole $D=-4q a^2 A/5$. These are the dimensions for physical applied amplitudes. The function **forms** in [octupole.py](octupole.py) evaluates the quadratic $F$ and cubic $L$ of Sec. S6 in homogeneous form, with inputs $A,B$. The two seed growing coefficients are
$$
 \boldsymbol\alpha_{\rm seed}=\frac{32 b^6}{16891875}(A F,\,5L)^T .
$$
Both output components must be transformed to the physical basis using the [charge and propagation formulas](../LOVE.md). The mass and Maxwell response factors differ by $-2/5$ at degree three. For $B\ne0$ use $w=A/B$. The physical ratio is $(w+q)/(1+qw)$. The balanced branch is $w=0$, where the acceleration vanishes. Both other branches solve $F=L=0$.

All ratios obey $|g/e|<1$. A single slowly moved companion produces $e/g=Q_c/m_c$ at leading Newtonian order in that normalization, so a subextremal black hole cannot supply the required combination. Electric and mass fields can be controlled separately in the boundary-value problem. For the distinction between a direct zero and a crossed moment see [the center correction](../../work/loading/JOINT.md).

For checks of the small-spin and large-charge limits see [limits.py](limits.py). At fixed spin fraction and fixed applied weights, the two resonant moments vanish at least as fast as $(1-q^2)^{9/2}$ when $|q|$ approaches one. The leading direction is $(1,\mathrm{sgn}\,q)$ if the leading term is nonzero. The limit approaches the degenerate nonrotating geometry along a family of rotating solutions. A separate [modular calculation](../independent/README.md) tests the coupled fields and the change of origin.

## Verification

~~~sh
python -B flow/octupole/verify.py
python -B flow/octupole/verify.py --full
~~~

The first expands the exact source polynomials using the supplied field solutions, compares the two normalized independent decays with the other calculation, and proves the count. It then checks sample points with 75 decimal digits. The second also reconstructs the fields with the following separate calculations.

| Program | Quantity reconstructed | Comparison |
|---|---|---|
| [charged31.py](../physical/charged31.py) | Ten Einstein and four Maxwell equations, independently for $g^3,g^2e,ge^2,e^3$ | All eight residuals vanish identically as polynomials in $ia/M,Q/M$ |
| [seed.py](seed.py) | Ten independent seed triples of the three fields $A,B,D$, through their first decay | [ten.json](ten.json) gives growth and decay polynomials in $ia/b$ |
| [charged.py](charged.py) | Coupled equations on charged backgrounds at five signed charge values through radial grade 13 | [decays31.json](decays31.json) gives both decay polynomials at $b=1$ |

The four-dimensional check strips the factor $(1-y^2)^{m/2}$ from each mode. The [support calculation](../physical/support.py) fixes two degree-one coefficients by projecting the next radial source onto the left null space of the flat radial matrix. The first fixes the acceleration in the prescribed chart. The second removes a spurious log translation. In the scalar readout the rows acting on raw angular coefficients of degree three through six are $(1,u/2,16u^2/81,128u^3/1815)$ and $(1,u/4,4u^2/81,4u^3/363)$, with $u=ia/M$. These follow by expanding the homogeneous waves on oblate harmonics. The two rows differ from a conversion applied after Cartesian re-expansion.

For the exact count, [certify.py](certify.py) uses the Descartes proof in Sec. S6. The polynomial certificate works before the numerical evaluator is invoked. In a fresh Wolfram kernel, evaluate **Get["flow/octupole/certify.wl"]**. The file verifies the sign table and gives an alternative proof by excluding a common singular point of the two curves using their Jacobian. It also excludes nonreal common ratios by a polynomial remainder. The expected return has 16 true entries.
