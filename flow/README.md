# Cubic response for prescribed solid harmonics

Use three solid electric tidal multipoles on a four-dimensional Einstein–Maxwell black hole. The calculator determines the logarithm of the applied wave from the nonlinear field equations. It then gives the log of the induced moment and the even part of the resonant connection. The latter is a finite Love coefficient with a specified radial subtraction. Read [the convention](../work/WORK.md) before comparing it with a local action.

## Examples

From the repository root with the dependencies installed, run

~~~sh
python flow/response.py 22G 22G 62G --ell 6 --charge 3/5 --spin 1/8
python flow/response.py 31V 31V 31V --ell 3 --spin 0.52
python flow/response.py 31G 31G 31G --ell 3 --spin 0 --exact
python flow/response.py 2,2,G 2,2,G 4,0,G --ell 6 --charge 0.3 --spin 0.4
~~~

Each input is degree, signed azimuth and applied species. The short form **62G** means $(\ell,m)=(6,2)$ in the mass potential. V is the electrostatic potential. For negative or multidigit indices use commas. All harmonics are monic. Inputs are complex Fourier components, before adding the conjugate. Only the requested amplitude monomial is returned, so identical inputs include the appropriate factorial division. The first example gives the two imaginary log amplitudes $-1.29670774953\,10^{-7}$ and $-4.42423113536\,10^{-7}$ in units of $M^{17}$.

The output is a **separated** multipole of the indicated degree and the sum of the three azimuths. If $\ell=|m|$ it also gives the first physical decay of that azimuth after subtracting the entire induced growing wave. In other cases use the [dual readout](../work/WORK.md) to convert a list of separated channels to a solid moment. The calculator displays both fields even if only one is applied.

The command accepts electric-parity observations in which each pair and the total have absolute azimuth at least two. An axial input must be even. Low-weight inputs carry the induced force or precession dipole of [the stationary frame](../axis/FRAME.md). Independent external magnetic fields are set to zero. The equatorial symmetry requirement concerns an axisymmetric input. A physically real tide and its conjugate can exchange angular momentum with the hole. The specified polarization is taken before following secular changes. These are near-zone responses, with no binary or detector model assumed.

## Reproduce

~~~sh
python -B flow/verify.py
python -B flow/verify.py --full
~~~

The quick command recomputes nine electric experiments, the boost of the principal examples and the full coupled four-dimensional exterior source for the two gravitationally driven reversals, with symbolic spin and signed charge. The full command also tests all 50 distinct signed quartets in [cases.json](data/cases.json) and solves a complete charged problem and a neutral one through 18 radial grades. The longer run uses one thread. It never rewrites the input files. In Wolfram Language run **Get["flow/indicial.wl"]** for the angular Ricci operator and **Get["flow/zeros.wl"]** for both exact zero curves. In the latter, False is the answer to the existence of a sign-order reversal of the two thresholds on $0\le q^2<1$.

### Two separate computations

- [series/](series) solves for the orbit metric and the two normalized Ernst potentials in a spherical angular gauge. Each amplitude is a formal variable whose square is zero. Products sum over all subsets. First-order fields in [hertz.py](series/hertz.py) retain both helicities. [solids.py](series/solids.py) removes all unwanted independent lower applied harmonics, retaining the induced dipole of the gravitational field. [electro.py](series/electro.py) solves all coupled field equations. [project.py](series/project.py) and [the curvature map](../bridge/PROJECTORS.md) convert the logarithmic fields to separated amplitudes. [family.py](series/family.py) uses the inverse charge map on every applied leg and the direct map on every output. A physical charge-free dipole requirement acts on the complete first-order solution.
- [physical/direct.py](physical/direct.py) instead solves all ten Einstein and four Maxwell equations in the charged metric in Boyer–Lindquist coordinates. It retains every power of $ia/M$ and $Q/M$ at the required grades. Only the final conversion of the three induced harmonics to the separated basis uses the linear dictionary. The two signed polynomial residuals vanish identically. [coupled_verify.py](series/coupled_verify.py) provides an additional test. It supplies the horizon-regular first-order waves to the **charged** orbit equations at $Q/M=3/5$ and 0, solves the pair and triple equations and measures all independent running amplitudes. Each reference wave and its lower radial descendants are removed along with their coordinate transformations before evaluating the remaining $r^{-7}$ field. This last check uses the directly calculated logarithmic tensor, without a prediction for its decay in the solve.
- [Independent four-dimensional solutions](../four_dimensions/README.md) give the entire neutral electromagnetic and gravitational response through the first free decay, including controls for homogeneous intermediate waves. In particular a Cartesian growing logarithm need not have the zero of a measured decay. The [lower-azimuth benchmarks](../low_modes/README.md) check the acceleration, precession and lower-harmonic contributions separately.

The short command and the full crossing tests use the same ring of rational coefficients. Within the solver **E,B** mean the gravitational electric sum and formal helicity difference, **V,W** the Maxwell sum and difference. A difference is an imaginary magnetic unit, so the bilinear contraction carries an extra minus sign relative to a real magnetic field. The public command uses G and V to avoid an electric/gravity ambiguity.

See [the radial hierarchy](HIERARCHY.md) and [explicit Love coefficients](LOVE.md).

## Specialized tests

For a coherent mixture of the mass and electric octupole use [the octupole calculation](octupole/README.md) and [its calculator](octupole/octupole.py). It allows a complex relative amplitude. For a forced azimuth of absolute value one, see [transverse dipoles](transverse/README.md) and [the thirteen decay checks](decay_tests.py). The main command deliberately keeps the simple frame condition above. A low intermediate azimuth can require two extra radial grades and a choice of how to compare spin directions.
