# Quadratic Kerr–Newman tides

This directory contains the stationary three-field calculation, the map between gravitational and electromagnetic responses, and two checks on the reconstruction in ingoing Kerr coordinates. The calculations use geometric units and the phase $e^{-i\omega t+im\phi}$.

For three arbitrary azimuths see the [factored primitives](general/README.md). The [paired residue proof](residues/DIRECT.md) treats an axisymmetric quadrupole anchor independently. It expresses each relevant moving-pole residue of the stationary cubic density as an angular derivative. The primitive is regular after the two poles are combined, and the integrated angular endpoints vanish. The computation uses independent angular eigenvalues on the two probe legs.

## Run the checks

From the repository root, with Python 3.12, python-flint 0.9.0 and SymPy 1.14.0 available, run

~~~sh
python quadratic/check.py
~~~

The first stage reads only the three raw tensor densities and the [compact coefficient table](residues/data/direct_coeffs.json). It verifies **192 polynomial identities and 160 endpoint divisibilities** without fitting any parameter. The remaining stages check the frame, the closed radial solutions and the full field equations of the seed cases.

To derive all data in the paired calculation again in a temporary directory and compare the results, run

~~~sh
python quadratic/check.py --full
~~~

The three-mode extension has its own checks, `python quadratic/general/check.py` and `python quadratic/general/check.py --full`. None of these commands rewrites the supplied data. Use [REPRODUCING.md](REPRODUCING.md) for the individual tests, data formats and a command that keeps the regenerated files.

## Find a result

| Calculation | Entry point | Stored data |
|---|---|---|
| Three arbitrary signed azimuths | [Factorized proof](general/PROOF.md) | [Two vertex numerators](general/data/vertices.json) |
| Direct residue identity | [Direct verifier](residues/direct.py) | [Twelve coefficient columns of length 16](residues/data/direct_coeffs.json) |
| Gravity, electric and magnetic probes | [Gravity calculation](residues/gravity.py) | [Electric](residues/data/gravity/electric) and [magnetic](residues/data/gravity/magnetic) |
| Maxwell stress and metric-induced current | [Maxwell calculation](residues/maxwell.py) | [Density and primitive](residues/data/maxwell) |
| Charging and frame conversion | [Response formulas](charging/response.py) | [Conventions](charging/CONVENTIONS.md) |
| Complete metric and Maxwell reconstruction | [Seed checks](seed/seed.py) | [Radial and angular coefficients](seed/data/solutions.json) |
| All-spin projected fields | [Closed radial equations](projection/projections.py) | [41 radial solutions and sources](projection/data/radial.json) |

## Use the response matrix

The following returns a frame rotation, the static absorptive susceptibility and the inertial coefficient of the radial logarithm. The two matrix indices are ordered gravity, Maxwell. The aligned gravitational quadrupole has unit amplitude in this example.

~~~python
from sympy import Rational
from quadratic.charging.response import paired_response

omega, absorption, log_coeff = paired_response(
    ell=2, m=2, mass=1, spin=Rational(1, 2), charge=Rational(1, 3), g0=1
)
print(log_coeff)
~~~

The expected answer is
$$
 K_{\log}=\frac{1}{1215}
 \begin{pmatrix}8732&-3540\\3540&-3068\end{pmatrix}.
$$

Here spin is $a=J/M$. The example uses a unit source as a coefficient convention. Physical tidal perturbations are infinitesimal. For nonsectoral probes, fixing individual physical moments may require a change of basis including lower multipoles. The [frame dictionary](charging/CONVENTIONS.md) states which amplitudes are kept fixed.

The stored radial tails are coefficients of horizon-regular particular solutions. Their values depend on the field and source prescription. Identifying a finite worldline coupling requires further matching.
