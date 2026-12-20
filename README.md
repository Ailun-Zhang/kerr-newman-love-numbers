# Cubic Love Numbers of Kerr–Newman Black Holes

**Alan Zhang** · [Preprint](https://doi.org/10.5281/zenodo.25248655) · [Code and data v0.3.0](https://github.com/Ailun-Zhang/kerr-newman-love-numbers/releases/tag/v0.3.0)

**[Open the interactive figures](https://ailun-zhang.github.io/kerr-newman-love-numbers/)**  ·  [中文版](https://ailun-zhang.github.io/kerr-newman-love-numbers/?lang=zh)  ·  [Charged example](https://ailun-zhang.github.io/kerr-newman-love-numbers/?view=charge&q=0.2&rho2=0.5&s=critical&alpha=null)

Fix an equatorial quadrupole and compare stationary orientations of a mass octupole with $|m|=1$ around the spin axis of a Kerr black hole. A marked peak of the cubic response linear in the octupole advances by 120 degrees below $\chi=\sqrt{56/179}$ and retreats by 120 degrees above it. On a charged black hole an aligned mixture of mass and electric octupoles loses its linear effect on both resonant moments at a unique spin. A new pair of opposite nonzero inputs cancels both cubic resonances just above that spin.

This package gives the applied fields, independent decay logarithms, finite resonant connections, exact cancellations and reproducibility checks. It includes the complete angular experiment and separate calculations with other choices of tidal harmonics.

## Explore the figures

Start with a [high-spin scan](https://ailun-zhang.github.io/kerr-newman-love-numbers/?chi=0.9&r=weak&psi=0), then choose **Scan once**. Change the spin to 0.20 and compare the marked peak. For a [finite-amplitude zero](https://ailun-zhang.github.io/kerr-newman-love-numbers/?chi=0.9&r=real&psi=0&terms=1), step by 15 degrees to restore the response. In the charged example compare **Mass only** with **Cancel both**. Each angle is a separate stationary setting.

The normalized display tracks a peak even when the signal is small. Choose **Keep relative amplitudes** to compare strengths over a scan. At a spin 0.01 on either side of the threshold the smallest amplitude is about 0.8% of the largest in the weak-octupole limit.

The links open GitHub Pages. **Share view** gives a link to the current experiment. **Download offline HTML** saves the entire explorer. For an archived copy, open **docs/index.html** directly in a browser. No installation, server or internet connection is needed. See [the controls, conventions and checks](explorer_checks/README.md).

## From a stationary response to a measurement

Open the [pulse prediction](https://ailun-zhang.github.io/kerr-newman-love-numbers/?chi=critical&r=weak&psi=0#pulse) to see how an independently calibrated quadrupole predicts the sign of the aligned octupole. This comparison uses the mixed cubic moment at zero charge. It is independent of the finite octupole amplitude chosen in the winding diagram.

The [ordinary moments](ordinary_moments/README.md) directory reconstructs the finite in-phase moment from raw growing logarithms on specified spheres. It also contains an independent field calculation through fourth order in spin. For a first exact example run

~~~sh
python -B ordinary_moments/raw.py --exact
python -B ordinary_moments/check_examples.py
~~~

The same mass growth coefficient in the 33 channel can produce a different ordinary moment if the current input at 43 changes. The two example vectors isolate that effect. The finite-moment calculation uses the centering and lower-field conventions of the revised Letter.

## Related papers

| Study | Preprint | Code |
|---|---|---|
| A Radiative Null Test for Cubic Love Numbers of Kerr Black Holes | [Zenodo](https://doi.org/10.5281/zenodo.25456386) | [GitHub](https://github.com/Ailun-Zhang/kerr-love-number-pulses) |
| Probing Cubic Love Numbers through Black Hole Absorption | [Zenodo](https://doi.org/10.5281/zenodo.25456419) | [GitHub](https://github.com/Ailun-Zhang/kerr-love-number-inspirals) |

## Quick start

Use Python 3.12 with assertions enabled. From the repository root run

~~~sh
python -I make_manifest.py --check
python -m venv .venv
~~~

Activate with **source .venv/bin/activate** on a POSIX shell. On Windows PowerShell use **.venv\Scripts\Activate.ps1**, or replace **python** by **.venv\Scripts\python.exe** in the following commands.

~~~sh
python -m pip install -r requirements.txt
python -B flow/orientation/full.py --spin 3/5 --radius 1/4
python -B flow/orientation/orientation.py --charge 1/5 --ratio2 1/2
python -B flow/orientation/verify.py
python -I make_manifest.py --check
~~~

The first example gives the real and imaginary cancellation radii and the winding of a vacuum Kerr response. In the second the critical spin fraction is $s_*=0.58103334457$ and the dimensionless spin is $\chi_*=0.56929408710$. See [how to calculate the response](flow/orientation/README.md) and [the independent four-dimensional check](flow/physical/MIXED.md).

## Rebuild the paper figures and run the checks

~~~sh
python -B reproduce.py --figures-only
python -B reproduce.py --full
~~~

The first command tests the plotted parameters and regenerates the vector PDFs and PNGs under **generated/**. The second regenerates the scientific tables, runs all 58 Python checks and plots the figures. The full run is computationally intensive. Use [the verification guide](REPRODUCING.md) to select groups or a shorter run. No network is needed after installing the dependencies.

## Calculate another response

~~~sh
python -B flow/octupole/octupole.py --charge 1/5
python -B work/ordering/order.py --spin 1/3
python -B flow/response.py 22G 22G 62G --ell 6 --charge 3/5 --spin 1/8
python -B flow/response.py 31V 31V 31V --ell 3 --spin 0.52 --exact
python -B work/loading/loading.py --charge 3/5 --spin 1/8
~~~

Each **G** is a mass tide, each **V** an electric tide. The two integers are $(\ell,m)$. For multidigit degrees and signed azimuths use commas, for example **6,-2,G**. See [the input conventions](flow/README.md) before choosing new modes. The last example varies the amplitude law while keeping the angular pattern fixed.

## Where to look

| Result | Code and derivation |
|---|---|
| Full threefold response, critical spin and nonzero roots | [Orientation and exact counts](flow/orientation/README.md), [applied sources](sources/README.md) |
| Pure Kerr with arbitrary test leg | [Exchange differences](work/ordering/README.md), [full metric](flow/physical/LOW.md) |
| Stationary mass harmonics at low degree | [43-case table](flow/low_mass/README.md), [CSV](flow/low_mass/low_mass.csv) |
| Sensitivity to an extra octupole harmonic | [Winding and local speed](flow/secular/SHAPE.md), [exact test](flow/secular/shape.py) |
| Fixed patterns with a torque | [Spin calibration](flow/secular/README.md), [quadrupole](flow/physical/QUAD11.md), [zero azimuth](flow/physical/ZERO.md) |
| Curvature ring and the binary limit | [Second frequency term](frequency2/README.md), [orbital and clock tests](binary/README.md) |
| Two additional Kerr sign changes | [Four-dimensional calculations](four_dimensions/README.md), [explicit Love coefficients](flow/LOVE.md) |
| Three pure-octupole cancellations | [Octupoles](flow/octupole/README.md), [center correction and crossed tests](work/loading/JOINT.md) |
| First-log theorem | [Linear projections and flux](bridge/README.md), [reflection](reflection/README.md), [reconstruction](transport/README.md), [induction](induction/README.md) |
| Charged response and fixed charge zeros | [Complete hierarchy](flow/HIERARCHY.md), [upper channels](cubic/README.md) |
| Which low moments are required | [Incident waves](low_modes/README.md), [forced transverse dipoles](flow/transverse/README.md) |
| Work and reciprocity | [Signed pairing](work/README.md), [changing the loading path](work/loading/README.md) |
| What the horizon measures | [Reflection and the exterior log](horizon/extreme/TRANSFER.md), [spinning extremality](horizon/extreme/README.md) |
| Stationary quadratic tides | [General sources](quadratic/README.md), [supporting frame](axis/README.md), [frequency derivative](horizon/README.md) |
| Projected 8PN coefficients | [Mixed exterior](exterior/README.md), [aligned control](exterior/aligned/README.md), [finite matching](matching/README.md), [finite-frequency check](frequency/README.md) |
| Plots and exact source points | [Figure guide](figures/README.md) |

## Scope and precision

The independent decay logarithm is read after removing the entire linear response to the running applied wave. The finite in-phase coefficient is its resonant contribution in the unit-power radial convention. A finite local term can change an assigned ordinary moment. The stationary test excludes forced zero-azimuth products. A separate local calculation includes the first secular change of spin driven by a real conjugate pair. A binary waveform needs additional matching.

Calculations use rational polynomial arithmetic in the angular, spin and charge variables where indicated. The special-function checks use arbitrary precision. Numerical thresholds are given in the corresponding notes. Displayed decimals are rounded. The full checks write generated data to temporary directories. With the documented commands, the figure scripts write only to **generated/**.

For a complete rebuild, individual tests, expected results and provenance see [REPRODUCING.md](REPRODUCING.md). To run the symbolic checks from the repository root in a fresh Wolfram Language kernel use

~~~wolfram
Get["verify.wl"]
~~~

The expected result is **{"PASS", 33}**.

## Citation and license

Please cite the preprint and the version of this package you used. The [Zenodo record](https://doi.org/10.5281/zenodo.25248655) archives the paper, its LaTeX source and the v0.3.0 code snapshot together. [CITATION.cff](CITATION.cff) points to the preprint as the preferred citation. The software and its documentation are released under the [MIT license](LICENSE). The article, original data and scientific figures are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Prior releases retain their original terms.

~~~bibtex
@misc{ZhangKerrNewmanLetter,
  author = {Zhang, Alan},
  title = {Cubic Love Numbers of {Kerr-Newman} Black Holes},
  year = {2026},
  publisher = {Zenodo},
  doi = {10.5281/zenodo.25248655}
}

@software{ZhangKerrNewmanLove,
  author  = {Zhang, Alan},
  title   = {Cubic Love Numbers of Kerr-Newman Black Holes: Code and Data},
  year    = {2026},
  version = {0.3.0},
  url = {https://github.com/Ailun-Zhang/kerr-newman-love-numbers/releases/tag/v0.3.0}
}
~~~
