# The first stationary logarithm at arbitrary finite order

For a stationary polarized tide on a subextremal Kerr–Newman black hole, the **first** logarithmic wave lies on the past-regular linear branch when all its lower fields are future-regular. This fixes its independent decay. There is also an all-order family in which the first logarithm never occurs.

## Statement and normalization

Give each incident field a distinct label. On a nonempty set of labels $J$ extract the coefficient of $\prod_{i\in J}\epsilon_i$, with $\epsilon_i^2=0$. Its azimuth is $m_J=\sum_{i\in J}m_i$. Work in a fixed stationary frame with $|m_J|\ge2$ on every block used below, including the output. Apply the statement before identifying repeated labels or adding conjugate modes. A real stationary dissipative equilibrium is not assumed.

Fix a finite upper degree for the independent growing data on each block. Higher-order imposed tides are allowed. Use the future prescription on **every proper block** of an output $I$. Suppose no proper block has a physical growing logarithm. Then no proper block has an independent decay logarithm either. At $I$ let $\alpha_I$ be the growing amplitude of the log and subtract the **complete** future linear solution with this growing amplitude. In the [normalized separated channels](../bridge/PROJECTORS.md) the remaining decay is
$$
 \boxed{\quad \beta_I=-2K\alpha_I,\qquad K=(K_R-K_A)/2 .\quad}
$$
Here $K_R,K_A$ are the future and past connections in a common basis. The [linear reflection formula](../reflection/README.md) fixes their difference. The first log is single. Its amplitude can depend on the choices made on proper blocks.

The [radial subtraction](../work/WORK.md) gives the corresponding finite resonant contribution in a neutral seed channel of spin magnitude $j$,
$$
 k_{\rm conn}(R)=\alpha_I\,
   \partial_\nu\!\left[R^{2(\ell-\nu)}{\cal R}_{\nu j}\right]_{\nu=\ell},
 \qquad \partial_{\log R}k_{\rm conn}=\beta_I .
$$
Only the radial Green solution is continued in degree. The angular harmonic and the lower data are held fixed. This specifies a contribution to a finite response in a given prescription. The theorem does not fix arbitrary finite local terms. To include charge, use $b=\sqrt{M^2-Q^2}$ for the seed mass, apply the stationary boost to the whole hierarchy and transform the complete source and [dual measurement](../bridge/FLUX.md). Products of lower power series do not generate a first log.

## Induction for nonzero spin

Take $0<|a|<b$ and use the neutral ingoing radius $r$, $y=\cos\theta$, $\rho_\pm=\pm iay$ and $\Sigma=r^2+a^2y^2$. The induction keeps, on each already solved block, a representative rational in $r$ with poles confined to $\rho_\pm$, smooth angular tensors, and a finite harmonic expansion at each infinity grade. The [ingoing linear fields](../quadratic/general/PROOF.md) supply the base. The [radial hierarchy](../flow/HIERARCHY.md) gives the local gauge, principal-part and angular arguments used in the following steps.

1. **The new source.** At a block $J$ the new unknown enters through the same isolated linearized equations at every amplitude order. The source is a finite sum of products on proper subsets. Inverses are expanded in the amplitudes, so only background denominators enter. In the regular ingoing frame the extreme sources have just the two possible radial poles. Near a generic point of either pole the normalized orbit equations are regular, with $\gamma^{-1}(d(r-\rho_\pm),d(r-\rho_\pm))=1$. Put the lower fields into analytic representatives in ascending block size. A gauge on one block can change only its strict supersets in addition to itself. Its products on those supersets remain meromorphic. Analytic normal evolution and the tangential constraints supply a local meromorphic particular at the new order after undoing the lower gauges.

2. **The two radial parts.** Sum the two principal parts of this local extreme field. Their coefficients are unique by the nonzero leading multiplier $-2b\rho_\pm n(n+1)$ for a pole of order $n$. They are smooth at the axes. At the equator a pole of their sum in $y$ would produce an unmatched second angular derivative. The stationary operator preserves polynomials and strictly proper functions of $r$. Hence the sum solves the full strictly proper part of the source. The polynomial radial diagonal on $r^k$ is $(k-\ell+j)(k+\ell+j+1)$, with just one nonnegative root. In each projection this gives
$$
 {\cal S}_{\ell j}={\cal L}_{\ell j}V+(2\ell+1)\alpha_{\ell j}U_{\ell j},
$$
where $V$ also contains the polynomial particular and $U_{\ell j}$ is the monic future polynomial. Against the polynomial adjoint the proper part is a Laurent derivative and the polynomial part has zero residue. The [radial Green identity](../cubic/DERIVATION.md) therefore puts the complete log on the advanced line. Equivalently the future particular is $V+\alpha_{\ell j}\partial_\nu U_{\nu j}|_\ell$ up to an ordinary future wave. This proves the two formulas above at the first obstruction.

3. **Lift a block with zero growth obstruction.** If all $\alpha_J$ vanish, the extreme fields can be chosen rational before projection. Compare them to the extremes of a formal full solution from the [indicial solve](../flow/HIERARCHY.md). The homogeneous discrepancies can be lifted on both branches by the two Hertz maps since $\partial_r^{2j}$ kills neither leading power. Only finitely many decays enter any fixed grade. Impose affine radial gauge on the *new coefficient alone*. The known lower products enter the sources even if the preceding representatives are in different gauges. The [coupled transport system](../transport/TRANSPORT.md) has a rational fundamental matrix and inverse. One rational quadrature gives rational fields plus rational coefficients times $\log(r-\rho_\pm)$. The formal integration constants fix the convergent outer germ, so the remaining field equations hold by continuation.

4. **Preserve the boundary condition.** The local increments around the poles are pure residual gauge, since lower blocks are single-valued. Subtract the full logarithmic gauge including derivatives of its logarithms. The equatorial correction in [the hierarchy](../flow/HIERARCHY.md) preserves the pole set. In detail, the gauge generators $W_\pm$ are rational, their sum is smooth at the equator and the individual latitude poles have finite order. The negative powers of $y$ in $\Sigma^N\sum_\pm W_\pm\log(r-\rho_\pm)$ have polynomial coefficients in $r$ for large enough $N$, as the $\log r$ coefficient is regular. Removing these powers from the generator after dividing by $\Sigma^N$ changes only rational terms. A factor $(1-y^2)^{n+|m_J|/2}$ times the requisite Taylor jet of its reciprocal makes that correction smooth on both axes. The resulting rational representative is regular at the future horizon. A highest remaining gauge log relative to a power gauge would have to be a background symmetry of nonzero azimuth. Finally restore the prescribed applied data by adding future polynomial Hertz waves. There is no regular unapplied homogeneous decay in these sectors. This restores the induction hypothesis.

This argument stops on a block that already contains a smaller physical logarithm. No convergence of the amplitude series is needed. The [independent nonrotating proof](STATIC.md) covers $a=0$ even when a lower cancellation holds only at that spin.

## The two highest angular degrees

Write $L_J=\sum_{i\in J}\ell_i$. Suppose the incident azimuths have the same sign and every free growing datum on $J$ has degree at most $L_J$. If
$$
 \boxed{\quad \sum_{i\in I}(\ell_i-|m_i|)\le 1,\quad}
$$
then every subset through $I$ has zero physical log and zero resonant connection. In particular an arbitrary number of same-sign sectoral modes is protected. One unit of excess is allowed across the entire polarized product.

To prove this, regard each independent root constant on a block as one input. Products are indexed by partitions into disjoint blocks. The [signed reflection](../reflection/README.md) is odd on a growing input T and even on a decay D. The indicial inverses with other free constants set to zero preserve these signs. A growing root requires an odd number of T inputs. A single T of rank $k$ with $q\ge1$ decays of ranks $j_s$ would need grade $n=k-\sum_s j_s-q-\ell$. The angular bound $k\le\ell+\sum_s j_s+n$ fails by $q$ units. Thus growth requires at least three T inputs.

For a pure T product of total degree $P$, grade zero is the flat Cartesian polynomial problem. At each order the scalar Laplacian is onto homogeneous polynomials by two integrations in one coordinate and iteration of the transverse Laplacian. The [flat metric constraints](../transport/extreme/EXTREME.md) admit polynomial data and the same finite normal recursion. Returning to the spherical gauge creates no logarithm. At grade one, use the shifted radius $x=r-b$. The orbit metric first changes at grade two and the normalized potential starts at $b/x$. The only possible first-grade term in this free-root basis is linear in $b$. For an odd number of T inputs the simultaneous sign change of $b$ and the normalized potentials makes the output scalar coefficient even in $b$. Hence neither $\ell=P$ nor $\ell=P-1$ carries a growing logarithm.

For the stated data $\ell\ge |m_J|\ge L_J-1$. A D input replaces at least two allowed growing powers by an exponent at most $-3$. Only those two pure T grades can therefore contribute. The induction excludes an independent decay as well.

A more flexible test is to require $e_B+e_C+e_D\le1$ for any three disjoint growing blocks, where $e_B=k_B-|m_B|$ at each assigned rank $k_B$. In any disjoint family of at least three growing blocks the total excess is then at most one by nonnegative integrality. This allows late additions that can enter only a quadratic interaction. The test uses the actual root constants in the fixed source dictionary.

## Scope tests

Use monic harmonics, $b=1$, and **distinct amplitude labels**. The notation $64$ means $(\ell,m)=(6,4)$. Lower data on a group of labels can be tested as a single input by taking the derivative with respect to their independent amplitude.

* **A log-free decay on a pair.** For four electric gravitational $22$ labels, add a unit free $D_{6,4}$ on labels 1 and 2 in the quotient root basis, setting its other free roots to zero. All proper blocks remain log-free by quadratic cancellation. Its change to the fourth-order log is the cubic obstruction on $T_{22},T_{22},D_{6,4}$. The additional decays of the two future $22$ waves drop out by reflection and rank. The growth change is zero, while
$$
 \delta B_{8,8}=\frac{194176}{4497129}
 +\frac{44463801152}{32896498635}a^2+\frac{43281152}{7677285}a^4.
$$
This is strictly positive for real spin. The added D violates the lower retarded prescription. At zero spin the crossed growth is $-136699904/41759055$ and the [monic norm](../bridge/FLUX.md) ratio is $\mu_{64}/\mu_{88}=65/4928$, giving the same constant term.

* **Two units of excess.** A future $64$ addition on one pair of four $22$ labels gives $A_{8,8}(22,22,64)=-48544/61047$. Two independent future $54$ additions on disjoint pairs of five $22$ labels give the bilinear coefficient $A_{10,10}(54,54,22)=111712/152145$. A proper block containing both pairs has only a quadratic interaction between them. Thus even a one-unit excess on each of two disjoint pairs can produce a first log.

## Reproduction

From the repository root with Python 3.12 and python-flint 0.9.0 run

~~~sh
python -B induction/check.py
~~~

The script uses one thread and imports the [coupled orbit equations](../flow/series/electro.py). It checks the two highest grades on 109 nonempty subsets of three mixed-polarization cases through order six. It then evaluates the three scope tests and the crossed normalization in exact arithmetic. The decay insertion needs six grades, from power $-3$ to $-9$. The two growth examples need only two. The spin variable in the computation is $ia$. These are finite tests of the proof and its boundaries.

In Wolfram Language, **Get["induction/static.wl"]** should return **{10, 18, True}**. See [the static derivation](STATIC.md) for the symbolic identities and the separate nonlinear coordinate test.
