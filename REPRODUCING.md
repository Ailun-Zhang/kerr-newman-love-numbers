# Reproducing the calculations

The repository root contains [the orientation and quick start](README.md). The raw data are exact calculated coefficients, with no detector data or stochastic noise. Every command below starts at the root. Use Python 3.12, an activated environment and [requirements.txt](requirements.txt). The programs check identities with Python assertions. Do not use **-O** or **PYTHONOPTIMIZE**.

The bilingual [interactive version of Figs. 1–3](docs/index.html) is a standalone file. The optional [browser checks](explorer_checks/README.md) are separate from the Python and Wolfram calculations.

## Choose the extent of the calculation

~~~sh
python -I make_manifest.py --check
python -B verify.py --list
python -B verify.py
python -B verify.py --list --full
python -B verify.py --full
python -I make_manifest.py --check
~~~

The **--list** option only prints commands. The standard run uses the supplied tables, solves smaller systems, checks the exact polynomial root count and tests the limiting cases. The full run also solves for the tabulated fields again. Allow several hours on one CPU core for a complete regeneration. Wall times depend on the FLINT build, computer load and the speed of temporary storage. Each stage runs a fresh Python process, since individual recurrences may truncate the polynomial ring at different powers. A nonzero subprocess status stops the driver at the failing command.

The following groups can be run separately. Repeat **--group** to select several. The main figures use **orientation** and **metric**. To run all plots with the full test suite in a single command use **python -B reproduce.py --full**.

~~~sh
python -B verify.py --group orientation --group metric --full
python -B verify.py --group catalog --group real --group dynamics --full
python -B verify.py --group octupole --group fields --full
python -B verify.py --group map --group charge --full
python -B verify.py --group loading --group transverse --full
python -B verify.py --group proof --group quadratic --full
python -B verify.py --group frame --group matching --full
~~~

| Group | Standard checks | Full run also includes |
|---|---|---|
| [orientation](flow/orientation/README.md) | The two real matrices, signs, exceptional roots, five rational trace forms, input scan, 36 metric samples | All 27 seed channel decays and ten direct charged descents |
| [metric](flow/physical/MIXED.md) | Direct charged coefficients and center tests | Full Einstein–Maxwell growth solve, dipole controls, vacuum decay, static, axial, torque and amplitude controls |
| [catalog](flow/low_mass/README.md) | Signed low-degree table, order comparisons, three degree-six products | Regenerate all 43 entries, compare to static tensors and repeat the 244 channel to step 17 |
| [real](flow/secular/README.md) | Real mass quadrupole and octupole after calibration for spin loss, winding with an extra harmonic | Additional probe, clock, azimuth, origin and amplitude comparisons |
| [dynamics](frequency2/README.md) | Geometric ring, two spin weights at second frequency order, direct metric, conic and clock tests | Same set |
| [octupole](flow/octupole/README.md) | Ten input monomials in the neutral basis, five charged tests, exact root count | The eight symbolic four-dimensional differences, nonlinear equations to the first independent decay for ten seed and five coupled fields |
| [fields](four_dimensions/README.md) | The two Kerr examples and [low-azimuth controls](low_modes/README.md) in the full metric and Maxwell variables | Ingoing linear input, lower homogeneous additions and direct solutions rebuilt in temporary storage |
| [map](flow/README.md) | Nine solid-mode projections, charge dependence and independent four-dimensional upper powers | Fifty distinct signed quartets, two 18-grade fields, crossed mass and electric outputs |
| [charge](cubic/README.md) | Two projections of 82 sources, eight charged solutions, the fixed charge zeros, exact plotted fractions | Complete charged solution tables, homogeneous additions and sources with two species |
| [loading](work/loading/README.md) | Polynomial root ordering, radial loading powers, raw crossed Maxwell normalization | Twelve [centered exchanges](work/loading/JOINT.md) with controls and twenty independent input contractions |
| [transverse](flow/transverse/README.md) | Rotation and dipole calibration | Extra depth controls and thirteen [direct decay measurements](flow/decay_tests.py) for supported low azimuths |
| [proof](induction/README.md) | Projections, reflection, reconstruction, induction, reciprocity, the inner branch and confluence | Same set in both runs |
| [quadratic](quadratic/REPRODUCING.md) | Arbitrary three-mode vertex, gravity and Maxwell residues and the lower response | Reconstruction of the stored coefficients, primary field equations and two-helicity checks |
| [frame](axis/README.md) | Applied multipole gradient, axis data, mixed and fully aligned exterior equations | Extra applied modes, variations of homogeneous data, rotation and charge controls and independent circular reduction |
| [matching](matching/README.md) | Ring fields, contact profiles, [finite-frequency signed flux](frequency/README.md) | Recomputed radial functions, full curvature and gauge tests, 37 mixed frequency cases, four linear pairings and eleven exterior tests |

The **octupole** group also tests both charge limits and the effect of an omitted incident dipole using [limits.py](flow/octupole/limits.py). The full version includes [a separate finite-field solver](flow/independent/README.md) for the central equations, direct and crossed calibrations.

## Read a result without rerunning the entire calculation

| Quantity | Program or calculation note | Expected result |
|---|---|---|
| Kerr mass $(2,2)^2(6,2)\to(6,6)$ and Maxwell $(3,1)^3\to(3,3)$ | [Kerr field check](four_dimensions/verify.py), [conventions](four_dimensions/BASIS.md) | Positive spin zeros $0.109927819609086$, $0.512568894366387$ |
| Pure electric simultaneous cancellation | [Mixed octupoles](flow/octupole/octupole.py), [certificate](flow/octupole/certify.py) | $q=0.208497655330940,\ \chi=0.632654903186648$ |
| Other Kerr octupole branches | [Zero count](flow/octupole/README.md) | $g/e=\pm0.182508030500839$ at $s=0.619987723385583$ |
| Two charged mass-driven thresholds at $q=3/5$ | [Closed forms](flow/LOVE.md), [coupled fields](flow/data/decays.json) | $\chi=0.128454101150292,\ 0.140956059004263$ |
| Maxwell-driven $(2,2)^2(4,2)\to(6,6)$ | [Upper channel](cubic/DERIVATION.md) | Charge zeros $0.317333460880,\ 0.377660445341$ independent of the allowed nonzero spin |
| Coefficient at fixed curvature radius | [Curvature calculation](matching/RING.md) | $-5224\chi^2/135$ at the compensated order |
| Length slopes for the neutral, leading spin-squared, static-force projections | [Mixed](exterior/EQUATIONS.md) and [aligned](exterior/aligned/PROOF.md) | $-16/45,0$ |
| Same fields in two finite prescriptions at $R=2M$ | [Point-source extension](matching/MATCHING.md) | Action $-1661411/2083725$, differentiated source $-50651/83349$ |

Signs use $e^{-i\omega t+im\phi}$ and the mass and electric potentials of the Letter. Some component codes use the opposite metric signature and $u=ia/M$. Others use $b=\sqrt{M^2-Q^2}=1$ and $u=ia/b$. Check the file header before combining numbers. The field labeled **E** in the orbit solver is the even gravitational combination. The calculator uses **G** to avoid confusion. The potential labeled **W** in that solver is the chiral difference and includes the factor of $i$. Coefficients of positive Fourier monomials differ from labeled derivatives by the repeated-leg factorials.

## Wolfram Language

The Python tests do not require a Wolfram license. To run the separate symbolic checks use an available Wolfram Language kernel, tested with 15.0, in the repository root.

~~~wolfram
Get["verify.wl"]
~~~

The driver reads 33 check groups. A successful run ends with **{"PASS", 33}**. Some subtests also print intermediate counts. To see the actual formulas use the individual entries below.

| Entry points | Checks |
|---|---|
| [Orientation](flow/orientation/certify.wl), [finite branches](flow/orientation/branches.wl), [rank](flow/physical/metric_rank.wl) | Threshold, five polynomial minima, sign of the bifurcation coefficient, independent four-dimensional calculation |
| [Secular terms](flow/secular/certify.wl), [shape](flow/secular/shape.wl), [spin](flow/physical/komar.wl), [quadrupole](flow/physical/quad_tensor.wl) | Torque subtraction, net and local retreat, held patterns |
| [Mode table](flow/low_mass/certify.wl), [sources](sources/sources.wl), [ring](frequency2/checks.wl), [orbit](binary/projectors.wl), [clock](binary/clock.wl) | Static comparisons, applied moments, frequency and fixed-action checks |
| [axis/check.wl](axis/check.wl), [gradient.wl](axis/gradient.wl) | Komar and charge densities, pole values, spin displacement, harmonic identities |
| [indicial.wl](flow/indicial.wl), [zeros.wl](flow/zeros.wl), [certify.wl](flow/octupole/certify.wl), [pivots.wl](flow/transverse/pivots.wl) | Flat inverse, threshold ordering, second root-count proof, forced dipoles |
| [bridge](bridge/checks.wl), [reflection](reflection/reflection.wl), [induction](induction/static.wl) | Null curvature, signs of both chiralities and the independent zero-spin polynomial induction |
| [transport](transport/run.wl), [degenerate horizon](transport/extreme/run.wl) | Full radial reconstruction and the remaining constraint system |
| [horizon/run.wl](horizon/run.wl) | Eight groups including 200 gamma-function checks, angular eigenvalues and the spin dressing |
| [transfer](horizon/extreme/transfer.wl), [confluence](horizon/extreme/confluence.wl), [Stokes residues](horizon/extreme/stokes.wl) | Wronskian, polynomial norms, order derivative and limiting singularities |
| [work](work/verify.wl), [center](work/loading/center.wl) | Signed tests, horizon torque, absorption and the translation of the origin |
| [aligned](exterior/aligned/checks.wl), [frequency](frequency/checks.wl), [profile](matching/solver/profile.wl), [action profile](matching/solver/action_profile.wl) | Invariant basis, static control, kinetic calibration and finite local contacts |

The **False** in the second entry of [zeros.wl](flow/zeros.wl) is required. It rules out the reverse order of the two mass-driven thresholds.

## Figures

~~~sh
python -B reproduce.py --figures-only
python -I make_manifest.py --check
~~~

The [figure guide](figures/README.md) gives the mapping from files to panels and data. Appearance can vary slightly with local font and graphics library versions. The figure scripts require neither a GUI nor a LaTeX installation.

The additional specialist programs are in the individual directories. Examples include **python -B flow/physical/verify_low.py --full --variations** and **python -B flow/physical/verify_low.py --tilted**. They add alternate lower homogeneous solutions and inclined configurations.

## Provenance

The static reference numbers follow [Bucciotti](https://arxiv.org/abs/2611.25059), [Zhang](https://arxiv.org/abs/2612.01349) and [Parra-Martinez and Podo](https://arxiv.org/abs/2612.04246). The charged response is compared with [Chakraborty, Katagiri, Pani and Shi](https://arxiv.org/abs/2610.17179). Where the numerical normalization uses the earlier [Reissner–Nordström code](https://github.com/Ailun-Zhang/cubic-love-numbers), the exact evaluation is included. The standard and full commands do not fetch a remote checkout. The optional **--prior** switches in [cubic](cubic/README.md), [four_dimensions](four_dimensions/README.md) and [low_modes](low_modes/README.md) rerun the static part using a local copy supplied by the reader.

The manifest covers all distributed files except itself. Keep line endings unchanged. Virtual environments, cache directories and **generated/** are ignored, so all documented root-level commands leave the manifest valid.


## Ordinary moments on specified spheres

Follow [the field protocol](ordinary_moments/README.md) using the dependencies in that directory in a separate environment. From the ordinary_moments directory, run the following commands with a previously unused output directory outside the distribution.

~~~sh
python -B reproduce.py --output ../../kn-field-records
python -B check_fields.py ../../kn-field-records
~~~

The extra calculation checks 14 mixed monomials at degree five and 126 ordinary entries through fourth order in spin. One of the nine input settings changes the dipole on purpose. It must disagree with the compensated prediction. See the [reference comparison](ordinary_moments/VALIDATION.md) for the exact inputs, outputs and scope of this check.
