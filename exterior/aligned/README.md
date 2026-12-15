# Two aligned quadrupoles

For stationary axisymmetric quadrupolar electric tides, the $0\times0\to0$ mass and electric quadrupole coefficients of $r^{-3}\log(r/R)$ **both vanish**. Here 0 is the azimuthal number. This holds through the indicated radial order at arbitrary subextremal Kerr–Newman spin and charge, for gravitational, mixed and electromagnetic incident pairs. The proof concerns the local exterior of a reflection-symmetric, circular solution. It does not fix the finite decaying coefficients.

The [proof](PROOF.md) includes a separate analytic construction on the neutral horizon-regular branch. The charged result uses the field equations and leaves the homogeneous moments free.

## Run

Use Python with `python-flint==0.9.0`. From the parent `exterior` directory run

```text
python -B aligned/verify.py
python -B aligned/verify.py --full
```

The first command verifies the exact neutral Ernst identities, solves the three charged input cases as polynomials in spin and charge, and checks both the final source and the completed metric with a second circular reduction. The second adds a full span test of the allowed homogeneous data and a nonzero gravitational $02$ control with both logarithmic potentials. Both commands perform exact rational arithmetic, with no precomputed solutions, temporary files or network access. Keep assertions enabled.

- [verify.py](verify.py) uses only [the four-dimensional component engine](../solver/bl.py) and [the indicial solver](../solver/stationary.py) from the parent calculation.
- [blocks.py](blocks.py) evaluates the circular Einstein–Maxwell system independently by a two-dimensional matrix reduction.
- [weyl.py](weyl.py) verifies the distorted vacuum solution algebraically at arbitrary distortion amplitude.
- The optional Wolfram Language command `Get["checks.wl"]` from this directory checks the STF derivatives, frame identity, one neutral source coefficient, the horizon constants and the angular gauge. Its output is an association of exact Boolean checks.

The measured logarithmic projections constrain the static response at fixed applied harmonics. Translating them into Wilson coefficients also requires a fixed operator basis, prescription for lower-order contributions and common subtraction profile. See [the interpretation](PROOF.md#4-which-coefficients-are-constrained).
