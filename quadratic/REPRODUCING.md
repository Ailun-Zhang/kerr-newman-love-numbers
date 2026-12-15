# Reproducing the quadratic calculation

Commands in this guide start at the repository root. The code requires Python 3.12, python-flint 0.9.0 and SymPy 1.14.0. The [dependency list](requirements.txt) is limited to this directory. All computations use a single FLINT thread. Keep Python assertions enabled.

## Three arbitrary modes

The [general three-mode calculation](general/README.md) has no fixed axisymmetric leg. Its commands are independent of the paired data below.

~~~sh
python quadratic/general/check.py
python quadratic/general/check.py --full
~~~

Both verify 128 polynomial identities and 224 endpoint tests. The second also regenerates both vertex numerators from four-dimensional fields. See the [selection rules](general/SELECTION.md) for the physical scope.

## Quick verification of the paired calculation

~~~sh
python quadratic/check.py
~~~

The quick command uses the stored coefficients and performs four tests.

| Test | Independent check | Expected result |
|---|---|---|
| [Direct pole identity](residues/direct.py) | Recompute the original moving-pole residue and differentiate the tabulated primitive | 192 vanishing polynomial differences, 160 endpoint divisibilities |
| [Charge and frame](charging/response.py) | Symbolic basis conversion, anchor rotation, magnetic clock and seven ingoing metric tests | $K_{\log}^{gg}=8732/1215$ for the [example](README.md) |
| [Closed projections](projection/projections.py) | Integrate each angular source by partial fractions, differentiate the proposed field and check its Laurent coefficients | Seven GG, fourteen EE and twenty GE solutions |
| [Seed field equations](seed/residuals.py) | Reconstruct both polarizations and use first-kind Christoffel symbols in the covariant Riemann tensor | Twelve forced solutions and eight homogeneous completions |

To run only the compact proof, use

~~~sh
python quadratic/check.py --section direct
~~~

The independent angular integration by parts can also be checked without a fit. The three short supplementary scripts test the input equations, asymptotic frame and both transverse helicity differences in the crossed Maxwell vertex. They construct the tensors in memory.

~~~sh
python quadratic/check.py --section gravity
python quadratic/check.py --section maxwell
python -B quadratic/residues/onshell.py
python -B quadratic/residues/anchors.py
python -B quadratic/residues/crossed.py
~~~

The [input equations](residues/onshell.py) check all ten gravity components, traces, electromagnetic closure and all four Maxwell divergence components. The [anchor calculation](residues/anchors.py) extracts the two asymptotic dipoles for five signed quadrupoles. It verifies the magnetic subtraction and the absence of a net monopole.

The gravity calculation checks 64 polynomial identities for two incident polarizations and both reflected parities. The Maxwell calculation checks 128 identities and 576 endpoint conditions. The double-helicity test gives 32 additional identities and 16 endpoint conditions. These optional counts are separate from the primary 192 and 160.

## Full regeneration of the paired calculation

~~~sh
python quadratic/check.py --full
~~~

The program copies Python sources into a new temporary tree without the JSON tables. It constructs the densities, solves the polynomial systems, derives the compact primitive by restoring the boundary derivatives, and solves the seed and projected radial problems. It compares the decoded contents of all eleven regenerated JSON files to the supplied coefficients. The temporary tree is removed on successful completion or failure. To keep all outputs instead, specify a **new directory outside the package**.

~~~sh
python quadratic/check.py --full --output rebuilt-quadratic
~~~

For only one calculation combine the switches, for example

~~~sh
python quadratic/check.py --full --section projection
~~~

The sections are **gravity**, **maxwell**, **direct**, **charging**, **seed** and **projection**. Full regeneration of **direct** also builds both sets of densities and transferred primitives first. The charge check is analytic and needs no generated files. If any comparison or polynomial identity fails, the command exits with an error. The runs do not write to the supplied reference data. An example one-thread regeneration with Python 3.12 took approximately four minutes. Hardware and package builds affect this time.

## Which files enter the proof?

The [short derivation](residues/DIRECT.md) specifies the polynomial column, reflection and normalization factors. Its verifier uses only these four inputs.

- [Electric gravity density](residues/data/gravity/electric/density.json) and [magnetic gravity density](residues/data/gravity/magnetic/density.json)
- [Maxwell density](residues/data/maxwell/density.json)
- [Direct polynomial coefficients](residues/data/direct_coeffs.json)

The two gravity tables use rows $[i,j,g,A,B,k,\mathrm{terms}]$. Here $i,j$ count radial derivatives, $g$ indexes the two angular choices in lexicographic order, and the prefactor is $(r-uy)^A(r+uy)^B(1-y^2)^k$. The Maxwell rows are $[a,b,i,j,n,k,\mathrm{terms}]$, with angular indices $a,b$ and equal radial exponents $A=B=-n$. Raw polynomial exponent vectors are ordered $r,u,y,\lambda_1,\lambda_2,m$. The compact table uses $u,y,\lambda_1,\lambda_2,m$ and the 16-component order in the derivation.

The [gravity generator](residues/gravity_density.py) constructs both signed probes. The [gravity transfer](residues/gravity_poles.py), [transport matrix](residues/gravity_transport.py) and [certificate](residues/gravity_certificate.py) operate on angular derivatives of the pole coefficients. In each gravity data folder **even.json** and **odd.json** retain the two test parities. [Frobenius divisibility](residues/gravity_endpoints.py) checks the small-azimuth cases before specializing the angular degrees.

For Maxwell fields, [the density](residues/maxwell_density.py) and [the polynomial builder](residues/maxwell_build.py) generate [the transferred primitive](residues/data/maxwell/primitive.json). Its exponent order is $\lambda_1,\lambda_2,m,u,y$. [The verifier](residues/maxwell_certificate.py) uses the complete indeterminate polynomial ring, and [the endpoint calculation](residues/maxwell_endpoints.py) restores the boundary terms before testing both poles. The **direct** Maxwell key uses a gravitational anchor. The **raw** and **nob** keys use the separated and magnetic-field-corrected Maxwell anchors. The suffixes **Eb** and **Gb** select the helicity difference on the indicated transverse leg.

Interpolation constructs candidate coefficients. The proof substitutes the candidates into the differential identities over full polynomial rings. It does not rely on agreement at interpolation nodes.

## Full field equations and radial examples

For the [seed reconstruction](seed/reconstruct.py) use $v,r,y=\cos\theta,w=i\tilde\phi$, $u=ia$, seed mass one and signature $+---$. A lower angular index contributes one additional radial power. The [stored solutions](seed/data/solutions.json) use a Cartesian power $k$ from 4 down to $-3$. Each nonzero entry **ell.slot.n** is the angular degree, field slot and exponent of $u$. The slots are defined in the function **shape**. The permitted spin powers obey $0\le n\le 4-k$. The full reconstruction scripts never invert the curvature projection. Their independent check reads the stored tensor components and reevaluates the field equations. A chosen free homogeneous coefficient is not a physical matching condition.

The [projected data](projection/data/radial.json) cover the $\ell=2$ daughter. Each label lists the input species and signed azimuths, with gravity first for GE. GG and EE give gravitational output $j=2$, while GE gives Maxwell output $j=1$. The optional final field selects either the separated Maxwell solution or its uniform-field correction. At unit seed mass the scalar harmonic factors of the Maxwell inputs are $y^2-1/3,\ y\sqrt{1-y^2},\ 1-y^2$ for $|m|=0,1,2$. Multiply a zero-azimuth leg by $3/2$ and a degree-two sectoral leg by $1/2$ for the Hessian convention of the [response dictionary](charging/CONVENTIONS.md).

The two entries in **powers** are the pole orders in $(1-zy)^{-A}(1+zy)^{-B}$, with $z=ia/r$. Each source row contains $[h,k,v]$ for $v z^h y^k$. The array index $d$ gives the power of the seed mass $b$. Each solution row is a pair of coefficient lists, in ascending order, for $P_d,T_d$ in
$$
 f_j=\sum_d b^d r^{4-j-d}\frac{P_d(z)+T_d(z)\operatorname{atanh}z}{z^7(1-z^2)^4}.
$$
The apparent pole at $z=0$ cancels. The eight values in **tail** are the coefficients of $b^{7-n}(ia)^n$, $n=0,\ldots,7$, in the decaying power $r^{-j-3}$. In **GG.1.1** the $n=2$ entry is $-4/63$. It multiplies the monomial with identical inputs without an extra factor of two. These raw coefficients refer to the regular particular solution, with the additional applied homogeneous mode set to zero.

All comparisons use exact rational arithmetic. The formulas hold on the subextremal branch. The test concerns a response in the specified stationary and inertial frames. A real absorbing probe squared can require an angular momentum balance law.
