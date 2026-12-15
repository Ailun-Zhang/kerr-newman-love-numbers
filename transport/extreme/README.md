# Rotating extremal horizon

[EXTREME.md](EXTREME.md) gives the reconstruction argument and the gauge-invariant obstruction to analytic perturbative coefficients. It uses the affine transport formulas in [the preceding note](../TRANSPORT.md). The main application assumes the stated analytic exterior behavior. With an existing compatible exterior solution, start at Lemmas 1 and 5.

Use a Wolfram Language kernel in this directory to evaluate Get["run.wl"]. The expected result is {13, 7, True}. The first file checks the degree derivative, flat radiative polarizations, inverse charging and normalizations. The second checks propagation of the remaining field equations. Each script also runs separately with Get.

Run python check_range.py with Python 3. It needs no external packages. Exact solid-harmonic differentiation and matrix ranks check the constraint range calculation of Lemma 2 for 1,716 pairs of powers and angular weights. All six exceptional pairs have azimuthal weight zero or one in absolute value.
