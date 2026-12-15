# A finite-frequency Kerr check

This directory computes a variation of the gravitational radial symplectic flux in a prescribed source chart. It also gives an explicit change of boundary variables that shifts the reported coefficient while preserving the flux on the same physical perturbations.

**What the calculation fixes.** Take three electric quadrupole modes with azimuthal numbers $1,1,-2$ and signed dimensionless frequencies $p,q,-p-q$. To quadratic order in $(\chi,M\omega)$, write $d_i=M\omega_i-m_i\chi/4$. In the nonrotating BL–RW source convention defined in [PROOF.md](PROOF.md), the real coefficient of the angularly averaged Einstein–Hilbert current, with the physical source and action factors included, is

$$
\Omega^{[2]}_{A;B,R}=-\frac{512}{27}\,d_A(d_B-d_R).
$$

Here the three source amplitudes have been divided out. The coefficient vanishes when the anchor is synchronous. A local canonical change of variables with dimensionless parameter $75/16$ makes the reported quadratic coefficient vanish at all detunings in this projection. For the same exterior perturbations the change of the tangent basis restores the original flux exactly.

**Scope.** This is a slow-spin, slow-frequency, retarded vacuum calculation. Both $m=1$ frequencies must be nonzero. The $m=1$ precession poles are retained. No unique finite conservative $C$ follows from this measurement. A local conservative potential has zero antisymmetrized second variation. See [EXTERIOR.md](EXTERIOR.md) for the separate, noncanonical metric power data, including the $01$ and $02$ responses.

## Reproduce

Run from this directory with Python 3.12. The first command uses the standard library.

```text
python -B check.py
```

The fast check reads [grid.json](grid.json), verifies the exact rational identities and tests the pullback under four choices of the source chart. It does not solve the field equations. The following commands use the versions in [requirements.txt](requirements.txt).

```text
python -m pip install -r requirements.txt
python -B regenerate.py
python -B regenerate.py --all --exterior
```

The default regeneration checks four linear currents and three extra nonlinear rays. On those three rays it also re-evaluates the flux in a separate far-region BL chart. The last command repeats all 28 polynomial-certificate rays, six further signed-frequency checks and eleven exterior power checks. Each nonlinear solve tests all ten Ricci components at every retained grade. The scripts use a single FLINT thread and compare against the supplied data without overwriting them. Run with assertions enabled.

The optional Wolfram Language check `Get["checks.wl"]` covers the STF contractions, the canonical generator, the velocity signs and the pullback algebra. It returns an association of Boolean values. This check is independent of the Python rational arithmetic.

## Files

| File | Role |
|---|---|
| [solver/ef.py](solver/ef.py) | Fourier harmonics, derivative ring and Schwarzschild seed |
| [solver/radial.py](solver/radial.py) | Horizon-regular radial basis and rational row reduction |
| [solver/driven.py](solver/driven.py) | Two independent frequencies and the third-degree linear torque constraint |
| [solver/bl.py](solver/bl.py) | Phase conversion, angular gauge and independent BL field-equation checks |
| [solver/flux.py](solver/flux.py) | Densitized current and incident-amplitude normalization |
| [solver/diagnostics.py](solver/diagnostics.py) | Optional exterior response diagnostics |

The solver includes the needed parts of the stationary metric machinery used in [the matching calculation](../matching/). It has no runtime dependency on other directories in this repository.
