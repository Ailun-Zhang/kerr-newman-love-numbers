# Conservative orbital comparisons and near-zone drives

This directory contains analytic comparisons with leading Kepler motion and a local drive test. The results have different experimental assumptions.

* [ORBITS.md](ORBITS.md) derives the exact degeneracy of local 8PN orbital insertions at one mass ratio and gives a spin average that isolates a scalar combination when the other interactions are fixed.
* [CIRCULAR.md](CIRCULAR.md) describes the difference between the compensated and orbital patterns, including the 1.5PN spin correction to the lower spin-linear insertion.
* [RING_DRIVES.md](RING_DRIVES.md) gives a common-frequency subtraction of the geometric log between two **controlled** near-zone drives and its relation to circular tidal data.

The local couplings are variations in a fixed action. The geometric drive comparison uses the radial functions from [matching](../matching/README.md). These calculations neither specify a unique finite local subtraction nor supply a full two-body waveform.

## Reproduction

With Python, SymPy and mpmath as used by the repository, run from this directory

~~~text
python -B conics.py
python -B ring_check.py
~~~

The first test reconstructs the Cartesian fields independently. It uses direct quadrature along six conics, including scattering, and three trace-projection checks. It requires normalized residuals below \(10^{-52}\) at 70 working digits. The second recomputes the ring sensitivities from the exact radial functions. If used outside the repository, supply the file matching/data/ring_fields.json as its first argument.

In Wolfram Language from the same directory

~~~wl
Get["projectors.wl"]
Get["clock.wl"]
~~~

The expected returns are {"PASS", 15} and {"PASS", 23}. The algebra assumes real, positive masses and separation, a fixed unit spin direction in the leading 8PN variations, and a subextremal primary. The two spin-dependent checks are through the stated spin order. No expansion at the Schwarzschild light ring is used.

The conic tests also apply to the leading Newtonian term of a scattering trajectory with nonzero angular momentum. Relativistic and radiative corrections and observations of specific systems are outside this comparison.

