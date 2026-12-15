# Linear Kerr projectors and the separated flux

The [projection formulas](PROJECTORS.md) express both signs of the stationary spin-one and spin-two radiative fields directly in terms of orbit-space perturbations. The [pairing calculation](FLUX.md) identifies the corresponding conserved radial symplectic form with the separated Wronskians. It gives two routes, a cutoff and adjoint argument and an explicit local current identity.

## Verification

From the repository root run

~~~sh
python bridge/check.py
~~~

Use Python 3.12, python-flint 0.9.0 and SymPy 1.14.0. Assertions must be enabled. The calculation reconstructs the gravity perturbation and the quotient metric, evaluates all four chiral projection choices, checks 16 gravitational current identities and 24 endpoint conditions, and verifies the Maxwell current and radial weights. Its final line is **All quotient and flux checks passed.**

The gravitational current uses the null-frame tensor definitions in [quadratic/general](../quadratic/general/null_frame.py). Keep the repository layout intact. [The angular polynomial](data/angular_flux.json) is a certificate. Its entries are checked by direct substitution over the full polynomial ring. No parameters are fitted during verification and the supplied files are left unchanged.

For a separate check in the Wolfram Language, from the repository root evaluate

~~~wolfram
Get[FileNameJoin[{Directory[], "bridge", "checks.wl"}]]
~~~

The result includes three successful Boolean checks and lists 13, 41 and 5 vanishing scalar residuals. These scripts test the local Lorentz algebra, orbit Hessian and null projections, the Maxwell angular identity and the Wronskian conversion. They do not require the Python libraries.

## Scope

The formulas apply to the radiative linear sector of the **neutral** stationary Kerr seed, first on an annulus with a timelike reduction. The complete stationary pairing then transports to charged variables by a constant isometry. Nonradiative completions, zero-mode fluxes and changes of the physical reference frame require their own boundary conditions. The calculation supplies a basis and normalization for the nonlinear problem and makes no finite matching prescription.
