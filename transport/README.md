# Affine radial transport on Kerr

This folder is self-contained. The proof and the two checks use the stationary linearized Einstein and Maxwell equations on neutral Kerr, with prescribed sources and both helicities of the affine extreme curvature and field.

## Main result

[TRANSPORT.md](TRANSPORT.md) gives a rational fundamental matrix for the entire homogeneous radial subsystem, including the angular derivatives that couple its equations. Its inverse has the same allowed finite poles at the roots of the Kerr screen factor. With rational inputs the solution requires one rational quadrature. At each distinct root there can be a single logarithm with a rational coefficient. No product or higher power of logarithms occurs.

- Sections 1 through 3 derive the optical, mixed Ricci and Maxwell equations.
- Section 4 gives the coupled rational solutions, a regular-singularity proof and the residue formula.
- Sections 5 and 6 classify the residual gauge and explain the possible pure gauge logarithm at infinity.
- Section 7 describes the checks.

The Weyl and Maxwell data must be given in the affine normalization, or converted from the stripped tetrad as described in the proof. The radial subsystem alone leaves the other field equations and the physical interpretation of finite-pole residues open.

## Run the checks

From this directory, use Python 3.10 or later with SymPy installed.

    python check.py

The final line should report seven successful exact coordinate tests over the Gaussian rationals. The script builds the explicit homogeneous solution from independent angular data. It computes the coordinate Riemann tensor, the vector potential curl, its covariant divergence and the residual gauge variation directly. SymPy supplies only exact scalar arithmetic. The tests include both horizons, a stationary-limit surface, the equator, Schwarzschild, the off-equatorial point at zero radius and a complex radial point.

In a Wolfram Language installation, run

    wolframscript -file run.wl

Alternatively, evaluate Get["run.wl"] in a Wolfram kernel from this directory. The expected summary is {20, 12, True}. The first twenty exact symbolic identities in verify.wl cover the diagonal pairs, mixed metric and scalar equations, their explicit primitives, the Maxwell current and a residual gauge identity. The twelve in coupled.wl start from coordinate Christoffels with arbitrary screen perturbations, then check the simplifications needed for the rational coupled solution. Both files also run individually using Get.

The checks use no external data, network services, notebooks or private source code.
